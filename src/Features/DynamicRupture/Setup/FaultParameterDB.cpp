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
#include <memory>
#include <set>
#include <string>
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

template <typename Cfg>
data::DataTable FaultSidesGenerator<Cfg>::generate() const {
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
    const auto linear =
        meshReader_.toLinearGhostlayer().at({own.neighborRanks[side], own.mpiIndices[side]});
    const auto& ghost = meshReader_.linearGhostlayer()[linear];
    const auto& metadata =
        meshReader_.getGhostlayerMetadata().at(ghost.rank)[ghost.inRankIndices[0]];
    SideCell cell{.barycenter = Eigen::Vector3d::Zero(), .group = metadata.group};
    for (const auto& vertex : metadata.vertices) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        cell.barycenter(d) += vertex[d] / Cell::NumVertices;
      }
    }
    return cell;
  };

  // every point, with the group of its cell; few enough to be set up at once
  constexpr std::size_t NumPoints = PointsPerSide;
  const auto points = std::make_shared<std::vector<Eigen::Vector3d>>();
  const auto groups = std::make_shared<std::vector<std::int32_t>>();
  points->reserve(2 * NumPoints * fault.size());
  groups->reserve(2 * NumPoints * fault.size());
  const auto pointsView = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  for (const Fault& f : fault) {
    // the points as the fault places them (see FaultGPGenerator): through the face of the plus
    // side where that side is on this rank, otherwise through the face of the minus side, whose
    // orientation the canonical vertex numbering pins to zero
    std::size_t element = 0;
    std::int8_t side = 0;
    auto sideOrientation = seissol::geometry::FaceOrientation::Local;
    std::array<SideCell, 2> cells{};
    if (f.element.hasValue()) {
      element = f.element.value();
      side = f.side;
      cells[0] = ownCell(element);
      cells[1] = cellAcross(element, side);
    } else {
      assert(f.neighborElement.hasValue());
      element = f.neighborElement.value();
      side = f.neighborSide;
      sideOrientation = seissol::geometry::FaceOrientation::Rotate0;
      cells[0] = cellAcross(element, side);
      cells[1] = ownCell(element);
    }
    // through the map of the face, which is curved where the cell is
    const auto face =
        seissol::geometry::faceTransformOf(element, side, meshReader_, sideOrientation);

    for (const auto& cell : cells) {
      for (std::size_t n = 0; n < NumPoints; ++n) {
        const auto onFace = face->refToSpace(
            seissol::geometry::FaceTransform::FaceVectorT(pointsView(n, 0), pointsView(n, 1)));
        points->push_back((1 - InwardPull) * onFace + InwardPull * cell.barycenter);
        groups->push_back(cell.group);
      }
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

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class FaultGPGenerator<Cfg>;                                                            \
  template class FaultSidesGenerator<Cfg>;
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
