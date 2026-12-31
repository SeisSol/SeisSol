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
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"

#include <Eigen/Core>
#include <array>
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

namespace {

/// The corners of the cell on the plus side of the face `face` of the faults of `mesh`.
std::array<CoordinateT, Cell::NumVertices> plusCorners(const Fault& face,
                                                       const geometry::MeshReader& mesh) {
  const auto& elements = mesh.getElements();
  if (!face.element.hasValue()) {
    // it is on another rank, behind the cell on the minus side
    const auto& cell = elements[face.neighborElement.value()];
    return mesh.getGhostlayerMetadata()
        .at(cell.neighborRanks[face.neighborSide])[cell.mpiIndices[face.neighborSide]]
        .vertices;
  }
  std::array<CoordinateT, Cell::NumVertices> corners{};
  for (std::size_t i = 0; i < corners.size(); ++i) {
    corners[i] = mesh.getVertices()[elements[face.element.value()].vertices[i]].coords;
  }
  return corners;
}

} // namespace

FaultFacePlace::FaultFacePlace(const Fault& face, const geometry::MeshReader& mesh)
    : transform_(geometry::AffineTransform(plusCorners(face, mesh)),
                 geometry::ReferenceFaceMap(face.side, geometry::FaceOrientation::Local)) {}

template <typename Cfg>
Eigen::Vector3d FaultFacePlace::at(std::size_t point) const {
  // the points in double precision, also where the configuration computes in single precision: the
  // parameters at a point do not depend on the precision then
  static_assert(tensor::quadpointsF64<Cfg>::Shape[0] == dr::misc::NumBoundaryGaussPoints<Cfg>);
  using FaceVectorT = geometry::FaceTransform::FaceVectorT;
  if (point >= dr::misc::NumBoundaryGaussPoints<Cfg>) {
    return transform_.refToSpace(FaceVectorT(Face::ReferenceBarycenter.data()));
  }
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  return transform_.refToSpace(FaceVectorT(points(point, 0), points(point, 1)));
}

template <typename Cfg>
data::DataTable FaultGPGenerator<Cfg>::generate() const {
  constexpr size_t NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;

  // the fault faces managed by this generator, set up once rather than per point and column
  struct FaultFace {
    FaultFacePlace place;
    std::int32_t tag{0};
  };
  const std::vector<Fault>& fault = meshReader_.getFault();
  const auto faces = std::make_shared<std::vector<FaultFace>>();
  faces->reserve(faceIDs_.size());
  for (const auto& faultId : faceIDs_) {
    const auto& face = fault.at(faultId);
    faces->push_back(FaultFace{.place = FaultFacePlace(face, meshReader_), .tag = face.tag});
  }

  data::DataTable table(NumPoints * faceIDs_.size());
  bindPointSet(
      table,
      [faces](std::size_t first, std::size_t count, double* xyz) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto q = first + i;
          const auto point = (*faces)[q / NumPoints].place.template at<Cfg>(q % NumPoints);
          for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
            xyz[i * Cell::Dim + dim] = point(dim);
          }
        }
      },
      [faces](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = (*faces)[(first + i) / NumPoints].tag;
        }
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
  template Eigen::Vector3d FaultFacePlace::at<Cfg>(std::size_t point) const;                       \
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
