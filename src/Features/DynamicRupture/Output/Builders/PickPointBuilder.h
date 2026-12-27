// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_BUILDERS_PICKPOINTBUILDER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_BUILDERS_PICKPOINTBUILDER_H_

#include "Core/Common/Iterator.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/PointMapper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/FaultFaces.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "ReceiverBasedOutputBuilder.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::dr::output {
/// Builds an output of receivers on the fault from the file with their positions: each goes to the
/// closest one of the fault faces of all ranks that it lies over or under, and moves onto it along
/// the normal. Collective; a position that no face takes ends the run.
class PickPointBuilder : public ReceiverBasedOutputBuilder {
  public:
  ~PickPointBuilder() override = default;
  void setParams(seissol::initializer::parameters::PickpointParameters params) {
    pickpointParams_ = std::move(params);
  }

  void setTimestep(double timestep, double endtime) {
    timestep_ = timestep;
    endtime_ = endtime;
  }

  void build(
      std::unordered_map<std::size_t, std::shared_ptr<ReceiverOutputData>>& pickPointOutputData) {
    readCoordsFromFile();
    initReceiverLocations(pickPointOutputData);
    for (auto& [id, singleClusterOutputData] : pickPointOutputData) {
      singleClusterOutputData->clusterId = id;
      outputData_ = singleClusterOutputData;
      outputData_->extraRuntime.emplace(0);

      assignNearestGaussianPoints();
      assignNearestInternalGaussianPoints();
      assignFusedIndices();
      assignFaultTags();
      initTimeCaching();
      // initTopology establishes the face/point hierarchy all following steps index into, and
      // fixes the receiver numbering; everything below has to run after it
      initTopology();
      initOutputVariables(pickpointParams_.outputMask);
      initBasisFunctions();
      initDeviceCollectors(false);
      initFaultDirections();
      initRotationMatrices();
      initJacobian2dMatrices();
      outputData_->isActive = true;
    }
  }

  protected:
  void readCoordsFromFile() {
    if (!pickpointParams_.pickpointFileName.has_value()) {
      logError() << "Pickpoint/on-fault receiver file requested, but not given in the parameters.";
    }

    for (const auto& coords : readPickpoints(pickpointParams_.pickpointFileName.value())) {
      Receiver point{};
      for (std::size_t i = 0; i < coords.size(); ++i) {
        point.global[i] = coords[i];
      }

      potentialReceivers_.push_back(point);
    }
  }

  void initReceiverLocations(
      std::unordered_map<std::size_t, std::shared_ptr<ReceiverOutputData>>& outputDataPerCluster) {
    const auto numReceivers = potentialReceivers_.size();

    const auto& meshElements = meshReader_->getElements();
    const auto& faultInfos = meshReader_->getFault();

    // the face this rank has for each receiver: its distance and what it is known by on all ranks
    constexpr auto None = std::numeric_limits<double>::infinity();
    std::vector<double> distances(numReceivers, None);
    std::vector<std::uint64_t> faceIds(numReceivers);
    std::vector<short> byShape(numReceivers);

    // the OpenMP region takes the receivers through a reference: as a member of this class, which
    // holds an optional (in pickpointParams_), they make NVHPC (24.9, 26.9) fail internally in
    // C++20 mode ("size of unknown type") where the file also constructs the class
    auto& potentialReceivers = potentialReceivers_;
    auto faces = localFaces();
    faces.extendReach(Mpi::mpi.allreduce(faces.reach(), MPI_MAX));

#pragma omp parallel for schedule(static)
    for (size_t receiverIdx = 0; receiverIdx < numReceivers; ++receiverIdx) {
      try {
        auto& receiver = potentialReceivers[receiverIdx];

        const auto closest = faces.closest(receiver.global);

        if (closest.has_value()) {
          const auto& faultItem = faultInfos.at(closest->face);

          assert(faultItem.element.hasValue());
          const auto& element = meshElements.at(faultItem.element.value());

          const auto faceTransform = seissol::geometry::AffineFaceTransform::fromMeshCell(
              faultItem.element.value(), faultItem.side, *meshReader_);
          const Eigen::Vector3d given(receiver.global.data());
          receiver.globalTriangle = toExtTriangle(faceTransform);
          projectPointToFace(receiver.global, receiver.globalTriangle, faultItem.normal);

          distances[receiverIdx] = closest->distance;
          faceIds[receiverIdx] = closest->id;
          byShape[receiverIdx] = closest->byShape ? 1 : 0;
          receiver.faultFaceIndex = closest->face;
          receiver.localFaceSideId = faultItem.side;
          receiver.globalReceiverIndex = receiverIdx;
          receiver.elementIndex = element.localId;
          receiver.elementGlobalIndex = element.globalId;
          receiver.localNeighborFaceSideId = faultItem.neighborSide;
          receiver.elementNeighborGlobalIndex = faultItem.neighborGlobalId;

          const auto point = seissol::geometry::AffineTransform::fromMeshCell(
                                 faultItem.element.value(), *meshReader_)
                                 .spaceToRef(Eigen::Vector3d(receiver.global.data()));
          std::ranges::copy(point, receiver.reference.begin());

          if (curvedFaces()) {
            // the point of the curved face nearest to the one given, found from the one of the
            // plane face through its vertices
            const auto curved = seissol::geometry::faceTransformOf(
                faultItem.element.value(), faultItem.side, *meshReader_);
            const auto start =
                seissol::geometry::ReferenceFaceMap(faultItem.side).cellToFace(point);
            const auto chi = closestPointOnFace(*curved, given, start);
            const auto onFace = curved->refToSpace(chi);
            const auto reference = curved->refToCell(chi);
            std::copy_n(onFace.data(), Cell::Dim, receiver.global.begin());
            std::copy_n(reference.data(), Cell::Dim, receiver.reference.begin());
          }
        }
      } catch (const std::exception& error) {
        logError() << "An error occurred while trying to find an on-fault receiver point:"
                   << std::string(error.what());
      }
    }

    // A face takes the points over and under it, however far they are: so several ranks may have a
    // face for a receiver, of which the closest one takes it, as among the faces of one rank.
    // Curved faces that hold a receiver go before the triangles through the vertices of others.
    auto byShapeAnywhere = byShape;
    Mpi::mpi.allreduceContainer(byShapeAnywhere, MPI_MAX);
    for (std::size_t i = 0; i < numReceivers; ++i) {
      if (byShape[i] < byShapeAnywhere[i]) {
        distances[i] = None;
      }
    }
    const auto assigned = seissol::initializer::assignPoints(distances, faceIds);
    for (std::size_t i = 0; i < numReceivers; ++i) {
      potentialReceivers_[i].isInside = assigned[i];
    }

    reportFoundReceivers();
    for (const auto& receiver : potentialReceivers_) {
      if (receiver.isInside) {
        for (std::size_t i = 0; i < numSimulations_; ++i) {
          auto singleReceiver = receiver;
          singleReceiver.simIndex = i;
          singleReceiver.copy = i / fusedSimulations_;

          const auto layerId =
              faceToLtsMap_->get(receiver.faultFaceIndex.value(), singleReceiver.copy).color;
          if (outputDataPerCluster[layerId] == nullptr) {
            outputDataPerCluster[layerId] = std::make_shared<ReceiverOutputData>();
          }
          outputDataPerCluster[layerId]->receivers.push_back(singleReceiver);
        }
      }
    }
  }

  /// the faces of the fault whose plus side is on this rank, by their index in the mesh
  [[nodiscard]] FaultFaces localFaces() const {
    const auto& mesh = *meshReader_;
    FaultFaces::CurvedFace curvedFace;
    if (curvedFaces()) {
      curvedFace = [&mesh](std::size_t index) {
        const auto& face = mesh.getFault().at(index);
        return seissol::geometry::faceTransformOf(face.element.value(), face.side, mesh);
      };
    }
    FaultFaces faces(std::move(curvedFace));
    for (const auto& [index, face] : seissol::common::enumerate(mesh.getFault())) {
      if (face.element.hasValue()) {
        const auto cell = face.element.value();
        const auto plane =
            seissol::geometry::AffineFaceTransform::fromMeshCell(cell, face.side, mesh);
        const auto offset =
            curvedFaces() ? seissol::initializer::CellShape::ofMeshCell(cell, mesh).offset() : 0.0;
        // (a number of the face that is the same on all ranks: its place on the first one of its
        // two cells, in the order of the cells of the mesh)
        const auto id = std::min(
            static_cast<std::uint64_t>(face.globalId) * Cell::NumFaces + face.side,
            static_cast<std::uint64_t>(face.neighborGlobalId) * Cell::NumFaces + face.neighborSide);
        faces.add(index, id, toExtTriangle(plane), face.normal, offset);
      }
    }
    return faces;
  }

  void initTimeCaching() override {
    const auto intervalOrEnd = std::min(pickpointParams_.writeInterval, endtime_);
    const auto neededCacheLevel =
        static_cast<std::size_t>(std::ceil(intervalOrEnd / timestep_) + 1);

    outputData_->maxCacheLevel = neededCacheLevel;
    outputData_->cachedTime.resize(outputData_->maxCacheLevel, 0.0);
    outputData_->currentCacheLevel = 0;
  }

  void reportFoundReceivers() const {
    std::vector<short> found(potentialReceivers_.size());
    std::ranges::transform(potentialReceivers_, found.begin(), [](const Receiver& receiver) {
      return static_cast<short>(receiver.isInside);
    });
    Mpi::mpi.reduceContainer(found, MPI_SUM, 0);

    if (localRank_ == 0) {
      bool allReceiversFound{true};
      std::size_t missing = 0;
      for (size_t idx{0}; idx < found.size(); ++idx) {
        const auto isFound = found[idx];
        if (isFound == 0) {
          logWarning() << "On-fault receiver " << idx
                       << " is not inside any element along the rupture surface";
          allReceiversFound = false;
          ++missing;
        }
      }
      if (allReceiversFound) {
        logInfo() << "All point receivers found along the fault";
      } else {
        logError() << missing << "on-fault receivers have not been found.";
      }
    }
  }

  private:
  seissol::initializer::parameters::PickpointParameters pickpointParams_;
  std::vector<Receiver> potentialReceivers_;
  double timestep_{std::numeric_limits<double>::infinity()};
  double endtime_{std::numeric_limits<double>::infinity()};
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_BUILDERS_PICKPOINTBUILDER_H_
