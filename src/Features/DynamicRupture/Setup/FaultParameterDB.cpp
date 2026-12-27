// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "FaultParameterDB.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace seissol::initializer {

template <typename Cfg>
data::DataTable FaultGPGenerator<Cfg>::generate() const {
  constexpr size_t NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;
  // the points in double precision, also where the configuration computes in single precision: the
  // parameters at a point do not depend on the precision then
  static_assert(tensor::quadpointsF64<Cfg>::Shape[0] == dr::misc::NumBoundaryGaussPoints<Cfg>);

  // element, side and the face transform of each fault face managed by this generator (we have
  // one generator per LTS layer), set up once rather than per point and column
  struct FaultFace {
    std::size_t element{0};
    std::int8_t side{0};
    // through the map of the face, which is curved where the cell is
    std::shared_ptr<const seissol::geometry::FaceTransform> transform;
  };
  const std::vector<Fault>& fault = meshReader_.getFault();
  const auto faces = std::make_shared<std::vector<FaultFace>>();
  faces->reserve(faceIDs_.size());
  for (const auto& faultId : faceIDs_) {
    const Fault& f = fault.at(faultId);
    std::size_t element = 0;
    std::int8_t side = 0;
    auto sideOrientation = seissol::geometry::FaceOrientation::Local;
    if (f.element.hasValue()) {
      element = f.element.value();
      side = f.side;
    } else {
      assert(f.neighborElement.hasValue());

      element = f.neighborElement.value();
      side = f.neighborSide;
      // the canonical vertex numbering pins the face orientation index to zero
      sideOrientation = seissol::geometry::FaceOrientation::Rotate0;
    }
    faces->push_back(FaultFace{.element = element,
                               .side = side,
                               .transform = seissol::geometry::faceTransformOf(
                                   element, side, meshReader_, sideOrientation)});
  }

  data::DataTable table(NumPoints * faceIDs_.size());
  bindPointSet(
      table,
      [faces](std::size_t first, std::size_t count, double* xyz) {
        const auto pointsView =
            init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
        for (std::size_t i = 0; i < count; ++i) {
          const auto q = first + i;
          const auto n = q % NumPoints;
          // padded points are in the middle of the tetrahedron
          const auto localPoints =
              n < dr::misc::NumBoundaryGaussPoints<Cfg>
                  ? seissol::geometry::FaceTransform::FaceVectorT(pointsView(n, 0),
                                                                  pointsView(n, 1))
                  : seissol::geometry::FaceTransform::FaceVectorT(Face::ReferenceBarycenter.data());
          const auto point = (*faces)[q / NumPoints].transform->refToSpace(localPoints);
          for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
            xyz[i * Cell::Dim + dim] = point(dim);
          }
        }
      },
      [faces, &elements = meshReader_.getElements()](
          std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto& face = (*faces)[(first + i) / NumPoints];
          out[i] = elements[face.element].faultTags[face.side];
        }
      });
  return table;
}

namespace {

/// The ghost cell across the face `side` of the cell `element` of this rank.
const seissol::geometry::GhostElementMetadata& ghostAcross(
    const seissol::geometry::MeshReader& meshReader, const Element& element, std::int8_t side) {
  const auto linear =
      meshReader.toLinearGhostlayer().at({element.neighborRanks[side], element.mpiIndices[side]});
  const auto& ghost = meshReader.linearGhostlayer()[linear];
  return meshReader.getGhostlayerMetadata().at(ghost.rank)[ghost.inRankIndices[0]];
}

} // namespace

double slowdownOf(const seissol::geometry::MeshReader& meshReader, const FaultSide& side) {
  const auto& face = meshReader.getFault().at(side.meshFace);
  const auto& elements = meshReader.getElements();
  const auto& own = side.side == 0 ? face.element : face.neighborElement;
  if (own.hasValue()) {
    return elements[own.value()].slowdown;
  }
  return side.side == 0
             ? ghostAcross(meshReader, elements[face.neighborElement.value()], face.neighborSide)
                   .slowdown
             : ghostAcross(meshReader, elements[face.element.value()], face.side).slowdown;
}

std::function<double(std::size_t)> FaultSidesGenerator::slowdown() const {
  std::vector<double> slowdowns(sides_.size());
  for (std::size_t i = 0; i < sides_.size(); ++i) {
    slowdowns[i] = slowdownOf(meshReader_, sides_[i]);
  }
  if (std::ranges::all_of(slowdowns, [](double slowdown) { return slowdown == 1.0; })) {
    return {};
  }
  return [slowdowns = std::move(slowdowns), pointsPerSide = points_.size()](std::size_t point) {
    return slowdowns[point / pointsPerSide];
  };
}

data::DataTable FaultSidesGenerator::generate() const {
  const std::vector<Fault>& fault = meshReader_.getFault();
  const std::vector<Element>& elements = meshReader_.getElements();
  const auto cellToVertex = CellToVertexArray::fromMeshReader(meshReader_);

  // the barycentre and the group of the cell on one side of a fault face, given by the element
  // on this rank that has the face and the side of it; the cell across is a ghost cell where the
  // element has no neighbor on this rank there
  struct SideCell {
    Eigen::Vector3d barycenter{Eigen::Vector3d::Zero()};
    int group{0};
  };
  const auto ownCell = [&](std::size_t element) {
    SideCell cell{.barycenter = Eigen::Vector3d::Zero(), .group = elements[element].group};
    for (const auto& vertex : cellToVertex.elementCoordinates(element)) {
      cell.barycenter += vertex / Cell::NumVertices;
    }
    return cell;
  };
  const auto cellAcross = [&](std::size_t element, std::int8_t side) {
    const auto& own = elements[element];
    if (own.neighbors[side].hasValue()) {
      return ownCell(own.neighbors[side].value());
    }
    const auto& metadata = ghostAcross(meshReader_, own, side);
    SideCell cell{.barycenter = Eigen::Vector3d::Zero(), .group = metadata.group};
    for (const auto& vertex : metadata.vertices) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        cell.barycenter(d) += vertex[d] / Cell::NumVertices;
      }
    }
    return cell;
  };

  // every point, with the group of its cell; few enough to be set up at once
  const auto points = std::make_shared<std::vector<Eigen::Vector3d>>();
  const auto groups = std::make_shared<std::vector<std::int32_t>>();
  points->reserve(sides_.size() * points_.size());
  groups->reserve(sides_.size() * points_.size());
  for (const auto& faultSide : sides_) {
    const Fault& f = fault.at(faultSide.meshFace);
    // the points as the fault places them (see FaultGPGenerator): through the face of the plus
    // side where that side is on this rank, otherwise through the face of the minus side, whose
    // orientation the canonical vertex numbering pins to zero
    std::size_t element = 0;
    std::int8_t side = 0;
    auto sideOrientation = seissol::geometry::FaceOrientation::Local;
    if (f.element.hasValue()) {
      element = f.element.value();
      side = f.side;
    } else {
      assert(f.neighborElement.hasValue());
      element = f.neighborElement.value();
      side = f.neighborSide;
      sideOrientation = seissol::geometry::FaceOrientation::Rotate0;
    }
    const bool onSideOfElement = (faultSide.side == 0) == f.element.hasValue();
    const auto cell = onSideOfElement ? ownCell(element) : cellAcross(element, side);
    // through the map of the face, which is curved where the cell is
    const auto face =
        seissol::geometry::faceTransformOf(element, side, meshReader_, sideOrientation);

    for (const auto& point : points_) {
      points->emplace_back((1 - InwardPull) * face->refToSpace(point) +
                           InwardPull * cell.barycenter);
      groups->push_back(cell.group);
    }
  }

  data::DataTable table(points->size());
  bindPointSet(
      table,
      [points](std::size_t first, std::size_t count, double* xyz) {
        for (std::size_t i = 0; i < count; ++i) {
          for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
            xyz[i * Cell::Dim + dim] = (*points)[first + i](dim);
          }
        }
      },
      [groups](std::size_t first, std::size_t count, std::int32_t* out) {
        std::copy_n(groups->begin() + first, count, out);
      });
  return table;
}

#define SEISSOL_INSTANTIATE(Cfg) template class FaultGPGenerator<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

template <typename T>
void FaultParameterDB<T>::evaluate(data::DataReader& model, const QueryGenerator& queryGen) {
  auto table = queryGen.generate();

  // the point q of the query lies on the face faces[q / pointsPerFace] of the arrays, if the faces
  // are given; i.e. the arrays may hold the points of faces which the query does not contain, in
  // between the ones it does
  std::vector<std::uint32_t> faceIndex;
  if (faces_.has_value()) {
    faceIndex.assign(faces_->begin(), faces_->end());
  }
  for (const auto& [name, binding] : parameters_) {
    const auto [memory, stride] = binding;
    const auto pointStride = static_cast<std::size_t>(stride) * numSimulations_;
    if (faces_.has_value()) {
      table.bindCellPointView(name,
                              data::Direction::Out,
                              memory,
                              pointsPerFace_,
                              pointsPerFace_ * pointStride,
                              pointStride,
                              simid_,
                              faceIndex.data());
    } else {
      table.bindView(name, data::Direction::Out, memory, pointStride, simid_);
    }
  }

  data::evaluate(model, table, "fault material");
}

template class FaultParameterDB<float>;
template class FaultParameterDB<double>;

std::set<std::string> faultProvides(const data::ModelLoader& models, const std::string& fileName) {
  if (fileName.empty()) {
    return {};
  }

  const auto model = models(fileName, {"x", "y", "z"});
  return data::suppliedParameters(*model);
}

} // namespace seissol::initializer
