// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/DynamicRupture/Output/Builders/ReceiverBasedOutputBuilder.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Iterator.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Typedefs.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/DataCollector.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/Transformation.h"
#include "Core/Parallel/Helper.h"
#include "DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Setup.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Solver.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <yateto.h>

namespace seissol::dr::output {
void ReceiverBasedOutputBuilder::setMeshReader(const seissol::geometry::MeshReader* reader) {
  meshReader_ = reader;
  localRank_ = Mpi::mpi.rank();
}

void ReceiverBasedOutputBuilder::setLtsData(LTS::Storage& userWpStorage,
                                            LTS::Backmap& userWpBackmap,
                                            DynamicRupture::Storage& userDrStorage) {
  wpStorage_ = &userWpStorage;
  wpBackmap_ = &userWpBackmap;
  drStorage_ = &userDrStorage;
}

void ReceiverBasedOutputBuilder::setVariableList(const std::vector<std::size_t>& variables) {
  this->variables_ = variables;
}

void ReceiverBasedOutputBuilder::setFaceToLtsMap(
    ::seissol::initializer::StorageBackmap<1>* faceToLtsMap) {
  this->faceToLtsMap_ = faceToLtsMap;
}

namespace {
struct GhostElement {
  std::pair<std::size_t, int> data;
  std::size_t index{};
};

void setDirections(FaultDirections& directions,
                   const double* normal,
                   const double* tangent1,
                   const double* tangent2) {
  std::copy_n(normal, Cell::Dim, directions.faceNormal.begin());
  std::copy_n(tangent1, Cell::Dim, directions.tangent1.begin());
  std::copy_n(tangent2, Cell::Dim, directions.tangent2.begin());
  misc::computeStrikeAndDipVectors(directions.faceNormal, directions.strike, directions.dip);
}

void setRotations(OutputFrame& frame) {
  using namespace seissol::transformations;
  using RotationMatrixViewT = yateto::DenseTensorView<2, real, unsigned>;

  const auto& faultDirections = frame.faultDirections;
  const auto& faceNormal = faultDirections.faceNormal;
  const auto& strike = faultDirections.strike;
  const auto& dip = faultDirections.dip;
  const auto& tangent1 = faultDirections.tangent1;
  const auto& tangent2 = faultDirections.tangent2;

  {
    auto* memorySpace = frame.stressGlbToDipStrikeAligned.data();
    RotationMatrixViewT rotationMatrixView(memorySpace, {6, 6});
    inverseSymmetricTensor2RotationMatrix(faceNormal, strike, dip, rotationMatrixView, 0, 0);
  }
  {
    auto* memorySpace = frame.stressFaceAlignedToGlb.data();
    RotationMatrixViewT rotationMatrixView(memorySpace, {6, 6});
    symmetricTensor2RotationMatrix(faceNormal, tangent1, tangent2, rotationMatrixView, 0, 0);
  }
  {
    // the face-aligned-to-global direction is not part of the output; it is only needed to
    // obtain its inverse
    std::array<real, seissol::tensor::T::size()> faceAlignedToGlbData{};
    auto faceAlignedToGlb = init::T::view::create(faceAlignedToGlbData.data());
    auto glbToFaceAligned = init::Tinv::view::create(frame.glbToFaceAlignedData.data());

    seissol::model::getFaceRotationMatrix(
        faceNormal, tangent1, tangent2, faceAlignedToGlb, glbToFaceAligned);
  }
}

/// turns the six components of a stress in the frame `from` into the ones in the frame `to`
std::array<real, 36> stressBetweenFrames(const geometry::FaultFrame& from,
                                         const geometry::FaultFrame& to) {
  using RotationMatrixViewT = yateto::DenseTensorView<2, real, unsigned>;
  const auto coordinate = [](const geometry::CellTransform::VectorEigenT& vector) {
    return CoordinateT{vector(0), vector(1), vector(2)};
  };
  std::array<real, 36> toGlobal{};
  std::array<real, 36> fromGlobal{};
  RotationMatrixViewT toGlobalView(toGlobal.data(), {6, 6});
  RotationMatrixViewT fromGlobalView(fromGlobal.data(), {6, 6});
  seissol::transformations::symmetricTensor2RotationMatrix(coordinate(from.normal),
                                                           coordinate(from.tangent1),
                                                           coordinate(from.tangent2),
                                                           toGlobalView,
                                                           0,
                                                           0);
  seissol::transformations::inverseSymmetricTensor2RotationMatrix(coordinate(to.normal),
                                                                  coordinate(to.tangent1),
                                                                  coordinate(to.tangent2),
                                                                  fromGlobalView,
                                                                  0,
                                                                  0);
  std::array<real, 36> composed{};
  for (std::size_t column = 0; column < 6; ++column) {
    for (std::size_t row = 0; row < 6; ++row) {
      real entry = 0;
      for (std::size_t k = 0; k < 6; ++k) {
        entry += fromGlobalView(row, k) * toGlobalView(k, column);
      }
      composed[row + 6 * column] = entry;
    }
  }
  return composed;
}

/// the map from the coordinates of the reference face to the ones along the two tangents, inverted
Eigen::Matrix<real, 2, 2> jacobian2d(const geometry::FaceTransform::JacobianT& faceJacobian,
                                     const double* tangent1,
                                     const double* tangent2) {
  CoordinateT xab{};
  CoordinateT xac{};
  CoordinateT t1{};
  CoordinateT t2{};
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    xab[d] = faceJacobian(d, 0);
    xac[d] = faceJacobian(d, 1);
    t1[d] = tangent1[d];
    t2[d] = tangent2[d];
  }

  Eigen::Matrix<real, 2, 2> matrix;
  matrix(0, 0) = MeshTools::dot(t1, xab);
  matrix(0, 1) = MeshTools::dot(t2, xab);
  matrix(1, 0) = MeshTools::dot(t1, xac);
  matrix(1, 1) = MeshTools::dot(t2, xac);
  return matrix.inverse();
}

template <typename T1, typename T2>
struct HashPair {
  std::size_t operator()(const std::pair<T1, T2>& data) const {
    // Taken from: https://stackoverflow.com/questions/2590677/how-do-i-combine-hash-values-in-c0x
    // (probably any other lcg-like hash function would work as well)
    const std::hash<T1> hasher1;
    const std::hash<T2> hasher2;
    std::size_t seed = hasher1(data.first);
    seed ^= hasher2(data.second) + 0x9e3779b9 + (seed << 6U) + (seed >> 2U);
    return seed;
  }
};
} // namespace

void ReceiverBasedOutputBuilder::initTopology() {
  auto& topology = outputData_->topology;

  // Bucket the receivers by face and, within a face, by position. Buckets are created on first
  // touch, so the order the generators produced is preserved: face-major for the elementwise
  // output, file order for the pickpoint output.
  struct PointBucket {
    std::vector<std::size_t> receiverIds;
    std::size_t nearestGpIndex{};
    std::size_t nearestInternalGpIndex{};
  };
  struct FaceBucket {
    std::size_t faultFaceIndex{};
    std::size_t elementIndex{};
    std::size_t localFaceSideId{};
    std::vector<PointBucket> points;
    std::map<std::array<double, 3>, std::size_t> pointIds;
  };

  std::vector<FaceBucket> faceBuckets;
  std::unordered_map<std::size_t, std::size_t> faceIds;

  for (const auto& [index, receiver] : common::enumerate(outputData_->receivers)) {
    if (!receiver.isInside) {
      continue;
    }

    const auto faceKey = faceToLtsMap_->get(receiver.faultFaceIndex.value()).global;
    if (faceIds.find(faceKey) == faceIds.end()) {
      faceIds[faceKey] = faceBuckets.size();
      auto& bucket = faceBuckets.emplace_back();
      bucket.faultFaceIndex = receiver.faultFaceIndex.value();
      bucket.elementIndex = receiver.elementIndex.value();
      bucket.localFaceSideId =
          static_cast<std::size_t>(static_cast<std::uint8_t>(receiver.localFaceSideId.value()));
    }
    auto& faceBucket = faceBuckets[faceIds.at(faceKey)];

    // Exact comparison is intended: receivers which share a position are generated from the very
    // same coordinates -- fused simulations, or a point given twice in the parameter file. The
    // lookup is scoped to the face, since the node points of two adjacent faces may coincide
    // bit-for-bit (a corner of the reference face maps to a mesh vertex exactly).
    //
    // A point takes at most one receiver per simulation, though. A second receiver of the same
    // simulation at the same position is a separate output which merely coincides with the first
    // one -- a point given twice in the parameter file, or a corner which two sub-triangles of the
    // refined elementwise output share. It starts a point of its own, so that the elementwise
    // receivers keep the cell-major order which the elementwise writer indexes them by.
    const std::array<double, 3> coords = receiver.global;
    const auto existing = faceBucket.pointIds.find(coords);
    bool joinsExisting = existing != faceBucket.pointIds.end();
    if (joinsExisting) {
      for (const auto other : faceBucket.points[existing->second].receiverIds) {
        if (outputData_->receivers[other].simIndex == receiver.simIndex) {
          joinsExisting = false;
        }
      }
    }
    if (!joinsExisting) {
      faceBucket.pointIds[coords] = faceBucket.points.size();
      auto& bucket = faceBucket.points.emplace_back();
      bucket.nearestGpIndex = static_cast<std::size_t>(receiver.nearestGpIndex);
      bucket.nearestInternalGpIndex = static_cast<std::size_t>(receiver.nearestInternalGpIndex);
    }
    faceBucket.points[faceBucket.pointIds.at(coords)].receiverIds.push_back(index);
  }

  // Flatten the buckets, renumbering the receivers on the way. This is what makes the point range
  // of a face and the receiver range of a point contiguous, so that the topology needs offsets
  // only.
  std::vector<Receiver> receivers;
  receivers.reserve(outputData_->receivers.size());

  for (const auto& faceBucket : faceBuckets) {
    OutputFace face{};
    face.faultFaceIndex = faceBucket.faultFaceIndex;
    face.position = faceToLtsMap_->get(faceBucket.faultFaceIndex);
    face.elementIndex = faceBucket.elementIndex;
    face.localFaceSideId = faceBucket.localFaceSideId;
    topology.addFace(face);

    for (const auto& pointBucket : faceBucket.points) {
      OutputPoint point{};
      point.faceId = topology.faceCount() - 1;
      point.nearestGpIndex = pointBucket.nearestGpIndex;
      point.nearestInternalGpIndex = pointBucket.nearestInternalGpIndex;
      topology.addPoint(point, pointBucket.receiverIds.size());

      for (const auto receiverId : pointBucket.receiverIds) {
        receivers.push_back(outputData_->receivers[receiverId]);
      }
    }
  }

  outputData_->receivers = std::move(receivers);
  assert(outputData_->receivers.size() == topology.receiverCount());
}

void ReceiverBasedOutputBuilder::initBasisFunctions() {
  const auto& faultInfo = meshReader_->getFault();
  const auto& elementsInfo = meshReader_->getElements();
  const auto& verticesInfo = meshReader_->getVertices();
  const auto& mpiGhostMetadata = meshReader_->getGhostlayerMetadata();

  auto& topology = outputData_->topology;

  for (std::size_t faceId = 0; faceId < topology.faceCount(); ++faceId) {
    const auto& face = topology.faces[faceId];
    assert(faultInfo[face.faultFaceIndex].element.hasValue());
    const auto elementIndex = faultInfo[face.faultFaceIndex].element.value();
    const auto& element = elementsInfo[elementIndex];
    const auto neighborElementIndex = faultInfo[face.faultFaceIndex].neighborElement;

    const geometry::ReferenceFaceMap plusFace(faultInfo[face.faultFaceIndex].side);

    if (curvedFaces()) {
      // A curved cell has no affine map to invert. The point is on the face, though: its
      // coordinates in the minus cell follow from the ones in the plus cell through the reference
      // face, at the orientation the kernels of the fault evaluate the minus side at (face
      // relation 1, which the canonical vertex numbering makes the zero orientation).
      const geometry::ReferenceFaceMap minusFace(faultInfo[face.faultFaceIndex].neighborSide,
                                                 geometry::FaceOrientation::Rotate0);
      for (const auto pointId : topology.pointsOf(faceId)) {
        const auto& receiver = outputData_->receivers[topology.representative(pointId)];
        const geometry::CellTransform::VectorEigenT plusReference(receiver.reference.data());
        const auto onFace = plusFace.cellToFace(plusReference);
        topology.points[pointId].basisFunctions =
            getPlusMinusBasisFunctions(plusReference, minusFace.faceToCell(onFace));
        topology.points[pointId].faceBasisFunctions = getFaceBasisFunctions(onFace);
      }
      continue;
    }

    const auto transform = geometry::AffineTransform::fromMeshCell(elementIndex, *meshReader_);

    std::array<CoordinateT, Cell::NumVertices> neighborElemCoords{};
    if (neighborElementIndex.hasValue()) {
      for (size_t vertexIdx = 0; vertexIdx < Cell::NumVertices; ++vertexIdx) {
        const auto address = elementsInfo[neighborElementIndex.value()].vertices[vertexIdx];
        neighborElemCoords[vertexIdx] = verticesInfo[address].coords;
      }
    } else {
      const auto faultSide = faultInfo[face.faultFaceIndex].side;
      const auto neighborRank = element.neighborRanks[faultSide];
      const auto& ghostMetadataItr = mpiGhostMetadata.find(neighborRank);
      assert(ghostMetadataItr != mpiGhostMetadata.end());

      const auto neighborIndex = element.mpiIndices[faultSide];
      for (size_t vertexIdx = 0; vertexIdx < Cell::NumVertices; ++vertexIdx) {
        const auto& array3d = ghostMetadataItr->second[neighborIndex].vertices[vertexIdx];
        neighborElemCoords[vertexIdx] = array3d;
      }
    }

    const auto neighborTransform = geometry::AffineTransform(neighborElemCoords);

    for (const auto pointId : topology.pointsOf(faceId)) {
      const auto& receiver = outputData_->receivers[topology.representative(pointId)];
      topology.points[pointId].basisFunctions =
          getPlusMinusBasisFunctions(receiver.global, transform, neighborTransform);
      const Eigen::Vector3d point(receiver.global[0], receiver.global[1], receiver.global[2]);
      topology.points[pointId].faceBasisFunctions =
          getFaceBasisFunctions(plusFace.cellToFace(transform.spaceToRef(point)));
    }
  }
}

void ReceiverBasedOutputBuilder::initDeviceCollectors(bool elementwise) {
  const auto& faultInfo = meshReader_->getFault();
  const auto& elementsInfo = meshReader_->getElements();

  auto& topology = outputData_->topology;

  // an element and the side of it the fault face is on
  std::unordered_map<std::pair<std::size_t, int>, std::size_t, HashPair<std::size_t, int>>
      elementIndices;
  std::unordered_map<std::pair<int, std::size_t>, GhostElement, HashPair<int, std::size_t>>
      elementIndicesGhost;

  // The gather arrays are built per face: a face needs the traces of the time derivatives its own
  // element and its neighbour write on it, no matter how many output points sit on it.
  for (auto& face : topology.faces) {
    assert(faultInfo[face.faultFaceIndex].element.hasValue());
    const auto elementIndex = faultInfo[face.faultFaceIndex].element.value();
    const auto& element = elementsInfo[elementIndex];
    const auto plus =
        std::pair<std::size_t, int>(elementIndex, faultInfo[face.faultFaceIndex].side);

    if (elementIndices.find(plus) == elementIndices.end()) {
      elementIndices[plus] = elementIndices.size();
    }
    face.deviceDataPlus = elementIndices.at(plus);

    const auto neighborElementIndex = faultInfo[face.faultFaceIndex].neighborElement;
    if (neighborElementIndex.hasValue()) {
      const auto minus = std::pair<std::size_t, int>(neighborElementIndex.value(),
                                                     faultInfo[face.faultFaceIndex].neighborSide);
      if (elementIndices.find(minus) == elementIndices.end()) {
        elementIndices[minus] = elementIndices.size();
      }
    } else {
      const auto faultSide = faultInfo[face.faultFaceIndex].side;
      const auto ghostIndex = std::pair<int, std::size_t>(element.neighborRanks[faultSide],
                                                          element.mpiIndices[faultSide]);
      if (elementIndicesGhost.find(ghostIndex) == elementIndicesGhost.end()) {
        const auto index = elementIndicesGhost.size();
        elementIndicesGhost[ghostIndex] =
            GhostElement{std::pair<std::size_t, int>(elementIndex, faultSide), index};
      }
    }
  }

  // the ghost entries are appended behind the local ones, so their offset is only known once all
  // local elements have been seen
  for (auto& face : topology.faces) {
    const auto neighborElementIndex = faultInfo[face.faultFaceIndex].neighborElement;
    if (neighborElementIndex.hasValue()) {
      face.deviceDataMinus = elementIndices.at(std::pair<std::size_t, int>(
          neighborElementIndex.value(), faultInfo[face.faultFaceIndex].neighborSide));
    } else {
      const auto elementIndex = faultInfo[face.faultFaceIndex].element.value();
      const auto& element = elementsInfo[elementIndex];
      const auto faultSide = faultInfo[face.faultFaceIndex].side;
      const auto ghostIndex = std::pair<int, std::size_t>(element.neighborRanks[faultSide],
                                                          element.mpiIndices[faultSide]);
      face.deviceDataMinus = elementIndices.size() + elementIndicesGhost.at(ghostIndex).index;
    }
  }

  outputData_->cellCount = elementIndices.size() + elementIndicesGhost.size();

  if constexpr (isDeviceOn()) {
    if (elementwise) {
      // rely on the data that is copied anyways
      // (deviceDataCollector needs to be set to avoid a nullptr call)
      outputData_->deviceDataCollector = std::make_unique<seissol::parallel::DataCollector<real>>(
          std::vector<real*>{}, seissol::kernels::Solver::FaceDerivativesSize, true);
    } else {
      // setup (sparse) index arrays (for receivers)

      std::vector<real*> indexPtrs(outputData_->cellCount);

      for (const auto& [index, arrayIndex] : elementIndices) {
        const auto position = wpBackmap_->get(index.first);
        indexPtrs[arrayIndex] = wpStorage_->lookup<LTS::FaceBuffersDevice>(position)[index.second];
        assert(indexPtrs[arrayIndex] != nullptr);
      }
      for (const auto& [_, ghost] : elementIndicesGhost) {
        const auto neighbor = ghost.data;
        const auto arrayIndex = ghost.index + elementIndices.size();

        const auto position = wpBackmap_->get(neighbor.first);
        indexPtrs[arrayIndex] =
            wpStorage_->lookup<LTS::FaceNeighborsDevice>(position)[neighbor.second];
        assert(indexPtrs[arrayIndex] != nullptr);
      }

      outputData_->deviceDataCollector = std::make_unique<seissol::parallel::DataCollector<real>>(
          indexPtrs, seissol::kernels::Solver::FaceDerivativesSize, useMPIUSM());

      for (const auto& variable : variables_) {
        auto* var = drStorage_->varUntyped(variable, initializer::AllocationPlace::Device);
        const std::size_t elementSize = drStorage_->info(variable).bytes;

        std::vector<void*> dataPointers(topology.faceCount());
        for (std::size_t faceId = 0; faceId < topology.faceCount(); ++faceId) {
          dataPointers[faceId] = reinterpret_cast<uint8_t*>(var) +
                                 elementSize * topology.faces[faceId].position.global;
        }

        const bool hostAccessible = useUSM() && !outputData_->extraRuntime.has_value();
        outputData_->deviceVariables[variable] =
            std::make_unique<seissol::parallel::DataCollectorUntyped>(
                dataPointers, elementSize, hostAccessible);
      }
    }
  }
}

void ReceiverBasedOutputBuilder::initFaultDirections() {
  const auto& faultInfo = meshReader_->getFault();
  auto& topology = outputData_->topology;

  for (std::size_t faceId = 0; faceId < topology.faceCount(); ++faceId) {
    auto& face = topology.faces[faceId];
    const auto& fault = faultInfo[face.faultFaceIndex];
    setDirections(face.frame.faultDirections,
                  fault.normal.data(),
                  fault.tangent1.data(),
                  fault.tangent2.data());

    if (curvedFaces()) {
      // A point gives what it evaluates there in the frame it has itself, and turns what it reads
      // off the quadrature point nearest to it out of the frame there -- the one the friction law
      // has, from the same transform of the face, so to the bit.
      const auto transform = geometry::faultFaceTransformOf(face.faultFaceIndex, *meshReader_);
      const geometry::ReferenceFaceMap plusFace(fault.side);
      for (const auto pointId : topology.pointsOf(faceId)) {
        auto& point = topology.points[pointId];
        const auto& receiver = outputData_->receivers[topology.representative(pointId)];
        const auto own = geometry::faultFrameAt(
            *transform,
            fault,
            plusFace.cellToFace(geometry::CellTransform::VectorEigenT(receiver.reference.data())));
        setDirections(point.frame.emplace().faultDirections,
                      own.normal.data(),
                      own.tangent1.data(),
                      own.tangent2.data());

        const auto there =
            geometry::faultFrameAt(*transform, fault, quadraturePoint(point.nearestGpIndex));
        auto& quadraturePointFrame = point.quadraturePointFrame.emplace();
        std::copy_n(there.tangent1.data(), Cell::Dim, quadraturePointFrame.tangent1.begin());
        std::copy_n(there.tangent2.data(), Cell::Dim, quadraturePointFrame.tangent2.begin());
        quadraturePointFrame.stressToPoint = stressBetweenFrames(there, own);
      }
    }
  }
}

void ReceiverBasedOutputBuilder::initRotationMatrices() {
  auto& topology = outputData_->topology;
  for (auto& face : topology.faces) {
    setRotations(face.frame);
  }
  for (auto& point : topology.points) {
    if (point.frame.has_value()) {
      setRotations(point.frame.value());
    }
  }
}

void ReceiverBasedOutputBuilder::initOutputVariables(
    std::array<bool, std::tuple_size_v<DrVarsT>>& outputMask) {
  auto assignMask = [&outputMask](auto& var, int receiverId) {
    var.isActive = outputMask[receiverId];
  };
  misc::forEach(outputData_->vars, assignMask);

  auto allocateVariables = [this](auto& var, int) {
    var.maxCacheLevel = outputData_->maxCacheLevel;
    var.allocateData(this->outputData_->receivers.size());
  };
  misc::forEach(outputData_->vars, allocateVariables);
}

void ReceiverBasedOutputBuilder::initJacobian2dMatrices() {
  const auto& faultInfo = meshReader_->getFault();
  auto& topology = outputData_->topology;

  for (std::size_t faceId = 0; faceId < topology.faceCount(); ++faceId) {
    auto& face = topology.faces[faceId];
    // the two edge vectors spanning the face are the columns of its Jacobian
    const auto faceJacobian = geometry::AffineFaceTransform::fromMeshCell(
                                  face.elementIndex, face.localFaceSideId, *meshReader_)
                                  .refToSpaceJacobian(geometry::FaceTransform::FaceVectorT::Zero());
    face.frame.jacobianT2d = jacobian2d(faceJacobian,
                                        face.frame.faultDirections.tangent1.data(),
                                        face.frame.faultDirections.tangent2.data());

    if (curvedFaces()) {
      // the rupture velocity is taken at the internal quadrature point nearest to the output
      // point, so it is the Jacobian there, against the frame there
      const auto& fault = faultInfo[face.faultFaceIndex];
      const auto transform = geometry::faultFaceTransformOf(face.faultFaceIndex, *meshReader_);
      for (const auto pointId : topology.pointsOf(faceId)) {
        auto& point = topology.points[pointId];
        const auto at = quadraturePoint(point.nearestInternalGpIndex);
        const auto frame = geometry::faultFrameAt(*transform, fault, at);
        point.frame.value().jacobianT2d = jacobian2d(
            transform->refToSpaceJacobian(at), frame.tangent1.data(), frame.tangent2.data());
      }
    }
  }
}

void ReceiverBasedOutputBuilder::assignNearestInternalGaussianPoints() {
  auto& geoPoints = outputData_->receivers;
  constexpr int NumPoly = ConvergenceOrder - 1;

  for (auto& geoPoint : geoPoints) {
    assert(geoPoint.nearestGpIndex != -1 && "nearestGpIndex must be initialized first");
    if constexpr (Config::DRQuadRule == DRQuadRuleType::Stroud) {
      geoPoint.nearestInternalGpIndex =
          getClosestInternalStroudGp(geoPoint.nearestGpIndex, NumPoly);
    } else {
      geoPoint.nearestInternalGpIndex = geoPoint.nearestGpIndex;
    }
  }
}

void ReceiverBasedOutputBuilder::assignFaultTags() {
  auto& geoPoints = outputData_->receivers;
  const auto& faultInfo = meshReader_->getFault();
  for (auto& geoPoint : geoPoints) {
    geoPoint.faultTag = faultInfo[geoPoint.faultFaceIndex.value()].tag;
  }
}

void ReceiverBasedOutputBuilder::assignFusedIndices() {
  auto& geoPoints = outputData_->receivers;
  for (auto& geoPoint : geoPoints) {
    geoPoint.gpIndex = multisim::NumSimulations * geoPoint.nearestGpIndex + geoPoint.simIndex;
    geoPoint.internalGpIndexFused =
        multisim::NumSimulations * geoPoint.nearestInternalGpIndex + geoPoint.simIndex;
  }
}

bool ReceiverBasedOutputBuilder::curvedFaces() const {
  return Curvilinear && meshReader_->geometryOrder() > 1;
}

void ReceiverBasedOutputBuilder::placeOnCurvedFaces(Receivers& receivers) const {
  if (!curvedFaces()) {
    return;
  }
  // the receivers come cell by cell, so the maps of a cell are set up once for all of its receivers
  std::optional<std::size_t> cell;
  std::unique_ptr<geometry::CellTransform> curved;
  std::unique_ptr<geometry::CellTransform> straight;
  for (auto& receiver : receivers) {
    if (!receiver.isInside) {
      continue;
    }
    if (cell != receiver.elementIndex.value()) {
      cell = receiver.elementIndex.value();
      curved = geometry::cellTransformOf(cell.value(), *meshReader_);
      straight = std::make_unique<geometry::AffineTransform>(
          geometry::AffineTransform::fromMeshCell(cell.value(), *meshReader_));
    }
    const auto onFace = [&](const geometry::CellTransform::VectorEigenT& reference) {
      const auto point = curved->refToSpace(reference);
      return CoordinateT{point(0), point(1), point(2)};
    };
    receiver.global = onFace(geometry::CellTransform::VectorEigenT(receiver.reference.data()));
    // the corners of the triangle are on the plane through the vertices of the face, where the
    // straight map gives their reference coordinates
    for (std::size_t vertex = 0; vertex < Face::NumVertices; ++vertex) {
      auto& corner = receiver.globalTriangle.point(vertex);
      corner = onFace(straight->spaceToRef(geometry::CellTransform::VectorEigenT(corner.data())));
    }
  }
}

} // namespace seissol::dr::output
