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
#include "Core/Common/Real.h"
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
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::initializer {

template <typename Cfg>
data::DataTable FaultGPGenerator<Cfg>::generate() const {
  constexpr size_t NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;
  // the points in double precision, also where the configuration computes in single precision: the
  // parameters at a point do not depend on the precision then
  static_assert(tensor::quadpointsF64<Cfg>::Shape[0] == dr::misc::NumBoundaryGaussPoints<Cfg>);

  // element, side and the face transform of each fault face managed by this generator, set up once
  // rather than per point and column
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

template <typename Cfg>
void FaultParameterDB::request(const std::string& fileName,
                               const std::vector<FaultFacePosition>& faces,
                               const std::vector<std::size_t>& simulations,
                               const std::unordered_map<std::string, void*>& parameters) {
  std::vector<std::size_t> meshFaces;
  std::vector<std::size_t> positions;
  meshFaces.reserve(faces.size());
  positions.reserve(faces.size());
  for (const auto& face : faces) {
    meshFaces.push_back(face.meshFace);
    positions.push_back(face.position);
  }
  std::set<std::string> names;
  for (const auto& [name, memory] : parameters) {
    names.insert(name);
  }

  const auto store = [positions, simulations, parameters](const std::string& parameter,
                                                          const double* values) {
    constexpr auto NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;
    auto* memory = static_cast<Real<Cfg>*>(parameters.at(parameter));
    for (std::size_t i = 0; i < positions.size(); ++i) {
      for (std::size_t point = 0; point < NumPoints; ++point) {
        const auto first = (positions[i] * NumPoints + point) * Cfg::NumSimulations;
        for (const auto simulation : simulations) {
          memory[first + simulation] = static_cast<Real<Cfg>>(values[i * NumPoints + point]);
        }
      }
    }
  };

  requests_[fileName][names].push_back(
      Request{.points = FaultGPGenerator<Cfg>(meshReader_, meshFaces).generate(), .store = store});
}

void FaultParameterDB::evaluate() {
  for (const auto& [fileName, byParameters] : requests_) {
    const auto model = models_(fileName, {"x", "y", "z"});
    for (const auto& [parameters, requests] : byParameters) {
      std::vector<data::DataTable> pointSets;
      pointSets.reserve(requests.size());
      for (const auto& request : requests) {
        pointSets.push_back(request.points);
      }
      auto table = joinPointSets(std::move(pointSets));

      std::map<std::string, std::vector<double>> values;
      for (const auto& parameter : parameters) {
        auto& ofParameter = values[parameter];
        ofParameter.resize(table.numPoints());
        table.bindView(parameter, data::Direction::Out, ofParameter.data());
      }
      data::evaluate(*model, table, "fault material");

      for (const auto& [parameter, ofParameter] : values) {
        std::size_t first = 0;
        for (const auto& request : requests) {
          request.store(parameter, ofParameter.data() + first);
          first += request.points.numPoints();
        }
      }
    }
  }
  requests_.clear();
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class FaultGPGenerator<Cfg>;                                                            \
  template void FaultParameterDB::request<Cfg>(                                                    \
      const std::string& fileName,                                                                 \
      const std::vector<FaultFacePosition>& faces,                                                 \
      const std::vector<std::size_t>& simulations,                                                 \
      const std::unordered_map<std::string, void*>& parameters);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

std::set<std::string> faultProvides(const data::ModelLoader& models, const std::string& fileName) {
  if (fileName.empty()) {
    return {};
  }

  const auto model = models(fileName, {"x", "y", "z"});
  return data::suppliedParameters(*model);
}

} // namespace seissol::initializer
