// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PreflightStress.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/Equilibrium/Setup/StressModel.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Setup/PlasticityModel.h"
#include "Features/Plasticity/Setup/PlasticityNodes.h"
#include "Features/Plasticity/Setup/PlasticityPointGenerator.h"
#include "Simulation/PreflightMesh.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::initializer::stresscheck {

namespace {

using equilibrium::PointStress;
using equilibrium::StressNames;

//! the components of the traction in the model of the faults: normal, along the strike and along
//! the dip; each with its older name
constexpr std::array<std::pair<const char*, const char*>, 3> TractionNames{
    {{"T_n", "Pn0"}, {"T_s", "Ts0"}, {"T_d", "Td0"}}};

//! the points per direction of the quadrature in the cells and on their faces
constexpr std::size_t QuadraturePoints = 3;

//! @brief Points at which a model is evaluated.
class Points {
  public:
  void add(const Eigen::Vector3d& point, int group) {
    xyz_.insert(xyz_.end(), {point(0), point(1), point(2)});
    groups_.push_back(group);
  }
  [[nodiscard]] std::size_t size() const { return groups_.size(); }
  [[nodiscard]] Eigen::Vector3d operator[](std::size_t i) const {
    return {xyz_[Cell::Dim * i], xyz_[Cell::Dim * i + 1], xyz_[Cell::Dim * i + 2]};
  }
  //! @brief The columns that a model reads; they refer to these points.
  [[nodiscard]] data::DataTable table() const {
    data::DataTable table(size());
    table.bindViewConst<double>("x", data::Direction::In, xyz_.data(), Cell::Dim, 0);
    table.bindViewConst<double>("y", data::Direction::In, xyz_.data(), Cell::Dim, 1);
    table.bindViewConst<double>("z", data::Direction::In, xyz_.data(), Cell::Dim, 2);
    table.bindViewConst<std::int32_t>("group", data::Direction::In, groups_.data());
    return table;
  }

  private:
  std::vector<double> xyz_;
  std::vector<std::int32_t> groups_;
};

//! @brief Spreads the numbers of the nodes evenly (the finalizer of splitmix64).
std::uint64_t hashOf(std::uint64_t value) {
  value += 0x9e3779b97f4a7c15ULL;
  value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31U);
}

//! @brief The hash of the face with the nodes @p nodes , the same for the cells on both sides of
//! it.
std::uint64_t hashOf(std::array<std::uint64_t, 3> nodes) {
  std::ranges::sort(nodes);
  return hashOf(hashOf(hashOf(nodes[0]) ^ nodes[1]) ^ nodes[2]);
}

std::array<Eigen::Vector3d, 4> cornersOf(const meshscan::CellChunk& chunk, std::size_t cell) {
  std::array<Eigen::Vector3d, 4> corners{};
  for (std::size_t k = 0; k < corners.size(); ++k) {
    corners[k] = Eigen::Vector3d(chunk.vertices[cell][k].data());
  }
  return corners;
}

//! @brief The normal of the triangle @p corners , with twice its area as length.
Eigen::Vector3d areaNormal(const std::array<Eigen::Vector3d, 3>& corners) {
  return (corners[1] - corners[0]).cross(corners[2] - corners[0]);
}

Eigen::Vector3d pointOf(const std::array<Eigen::Vector3d, 3>& corners,
                        const std::array<double, 2>& reference) {
  return (1 - reference[0] - reference[1]) * corners[0] + reference[0] * corners[1] +
         reference[1] * corners[2];
}

/**
 * @brief The columns of the traction or of the stress in the model @p model of the faults, as the
 * run takes them (see BaseDRInitializer::stressIdentifiers); empty if it gives neither.
 */
std::vector<std::string> faultStressNames(data::DataReader& model) {
  const auto supplied = data::suppliedParameters(model);
  std::vector<std::string> traction;
  for (const auto& [name, oldName] : TractionNames) {
    if (supplied.contains(name)) {
      traction.emplace_back(name);
    } else if (supplied.contains(oldName)) {
      traction.emplace_back(oldName);
    }
  }
  if (traction.size() == Cell::Dim) {
    return traction;
  }
  if (equilibrium::missingStresses(supplied).empty()) {
    return {StressNames.begin(), StressNames.end()};
  }
  return {};
}

/**
 * @brief The traction that the model @p model of the faults, which gives @p names (see
 * faultStressNames), has at @p points , where the normals of the faults are @p normals .
 */
std::vector<Eigen::Vector3d> faultTractionAt(data::DataReader& model,
                                             const std::vector<std::string>& names,
                                             const Points& points,
                                             const std::vector<Eigen::Vector3d>& normals) {
  std::vector<double> values(names.size() * points.size());
  std::vector<Eigen::Vector3d> traction(points.size());
  if (traction.empty()) {
    return traction;
  }
  auto table = points.table();
  for (std::size_t i = 0; i < names.size(); ++i) {
    table.bindView<double>(names[i], data::Direction::Out, values.data(), names.size(), i);
  }
  data::evaluate(model, table, "the initial stress of the faults");
  for (std::size_t p = 0; p < traction.size(); ++p) {
    const double* given = &values[names.size() * p];
    const auto& normal = normals[p];
    if (names.size() == StressNames.size()) {
      PointStress stress;
      std::copy_n(given, StressNames.size(), stress.given.begin());
      traction[p] = stress.effective() * normal;
    } else {
      // in the directions of the normal, of the strike and of the dip
      CoordinateT strike{};
      CoordinateT dip{};
      dr::misc::computeStrikeAndDipVectors({normal(0), normal(1), normal(2)}, strike, dip);
      traction[p] = given[0] * normal + given[1] * Eigen::Vector3d(strike.data()) +
                    given[2] * Eigen::Vector3d(dip.data());
    }
  }
  return traction;
}

//! @brief The largest of the smallest @p share of the numbers in @p sorted .
double quantile(const std::vector<double>& sorted, double share) {
  if (sorted.empty()) {
    return 0;
  }
  const auto count = std::ceil(share * static_cast<double>(sorted.size()));
  return sorted[std::max(static_cast<std::size_t>(count), std::size_t{1}) - 1];
}

} // namespace

//! @brief Points in the rock, each in a cell of the mesh.
class StressCheck::RockPoints : public Points {
  public:
  void add(const Eigen::Vector3d& point, int group, const CellPlace& cell) {
    Points::add(point, group);
    const auto [found, isNew] = positions_.emplace(cell.id, ids_.size());
    if (isNew) {
      ids_.push_back(cell.id);
      centers_.push_back(cell.center);
    }
    cells_.push_back(found->second);
  }
  //! @brief The indices of the cells in the mesh file, each once, and their centers.
  [[nodiscard]] const std::vector<std::size_t>& ids() const { return ids_; }
  [[nodiscard]] const std::vector<Eigen::Vector3d>& centers() const { return centers_; }
  //! @brief The position in ids() of the cell of the point @p i .
  [[nodiscard]] std::size_t cellOf(std::size_t i) const { return cells_[i]; }

  private:
  std::unordered_map<std::size_t, std::size_t> positions_;
  std::vector<std::size_t> ids_;
  std::vector<Eigen::Vector3d> centers_;
  std::vector<std::size_t> cells_;
};

StressCheck::StressCheck(StressCheckSettings settings)
    : settings_(std::move(settings)),
      withPressure_(
          settings_.stressFile.has_value() ||
          data::suppliedParameters(*settings_.stress).contains(equilibrium::PressureName)),
      largestHash_(settings_.nodes <= settings_.sample ? std::numeric_limits<std::uint64_t>::max()
                                                       : std::numeric_limits<std::uint64_t>::max() /
                                                             settings_.nodes * settings_.sample),
      surface_(settings_.sample), faults_(settings_.sample) {}

bool StressCheck::isChosen(std::uint64_t node) const { return hashOf(node) <= largestHash_; }

bool StressCheck::isRock(int group) const {
  return dispatchConfig(settings_.runConfigs.configOfGroup(group), [](auto cfg) {
    return model::MaterialOf<decltype(cfg)>::SupportsPlasticity;
  });
}

StressCheck::CellPlace StressCheck::placeOf(const meshscan::CellChunk& chunk, std::size_t cell) {
  const auto corners = cornersOf(chunk, cell);
  return {.id = chunk.first + cell,
          .center = 0.25 * (corners[0] + corners[1] + corners[2] + corners[3])};
}

std::vector<PointStress> StressCheck::stressAt(const RockPoints& points) const {
  std::vector<PointStress> stress(points.size());
  if (stress.empty()) {
    return stress;
  }
  if (!settings_.stressFile.has_value()) {
    auto table = points.table();
    equilibrium::bindStress(table, stress, withPressure_);
    data::evaluate(*settings_.stress, table, "the initial stress of the rock");
    return stress;
  }
  const auto stresses =
      readCellStresses(settings_.stressFile.value(), points.ids(), points.centers());
#pragma omp parallel for schedule(static)
  for (std::size_t i = 0; i < stress.size(); ++i) {
    stress[i].given = stresses.at(points.cellOf(i), points[i]);
    stress[i].pressure = stresses.pressureAt(points.cellOf(i), points[i]);
  }
  return stress;
}

void StressCheck::visit(const meshscan::CellChunk& chunk, const std::vector<double>& densities) {
  std::vector<std::size_t> cells;
  for (std::size_t cell = 0; cell < chunk.vertices.size(); ++cell) {
    if (chunk.valid[cell] == 0) {
      continue;
    }
    const bool rock = isRock(chunk.groups[cell]);
    if (rock) {
      offerFaces(chunk, cell);
    }
    bool chosen = false;
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      if (isChosen(chunk.nodes[cell][k])) {
        chosen = true;
        auto& sum = sums_[chunk.nodes[cell][k]];
        sum.place = Eigen::Vector3d(chunk.vertices[cell][k].data());
        sum.complete = sum.complete && rock;
      }
    }
    if (chosen && rock) {
      cells.push_back(cell);
    }
  }
  findings_.cells += cells.size();
  addForces(chunk, cells, densities);
  addYielding(chunk, cells);
}

void StressCheck::offerFaces(const meshscan::CellChunk& chunk, std::size_t cell) {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const auto& info = chunk.faces[cell][face];
    const bool surface =
        info.type == FaceType::FreeSurface || info.type == FaceType::FreeSurfaceGravity;
    const bool fault = info.type == FaceType::DynamicRupture && settings_.fault != nullptr;
    if (!surface && !fault) {
      continue;
    }
    FaceCorners seen;
    seen.group = chunk.groups[cell];
    seen.cell = placeOf(chunk, cell);
    std::array<std::uint64_t, 3> nodes{};
    for (std::size_t k = 0; k < nodes.size(); ++k) {
      const auto vertex = MeshTools::FACE2NODES[face][k];
      nodes[k] = chunk.nodes[cell][vertex];
      seen.corners[k] = Eigen::Vector3d(chunk.vertices[cell][vertex].data());
    }
    if (surface) {
      if (auto* entry = surface_.find(hashOf(nodes)); entry != nullptr) {
        *entry = seen;
      }
    } else if (auto* entry = faults_.find(hashOf(nodes)); entry != nullptr) {
      entry->tag = info.tag;
      (info.plus ? entry->plus : entry->minus) = seen;
    }
  }
}

void StressCheck::addForces(const meshscan::CellChunk& chunk,
                            const std::vector<std::size_t>& cells,
                            const std::vector<double>& densities) {
  const auto [cellPoints, cellWeights] = quadrature::simplexRule<3>(QuadraturePoints);
  const auto [facePoints, faceWeights] = quadrature::simplexRule<2>(QuadraturePoints);

  // the points in the cells, and those on their faces at the boundary of the mesh
  struct BoundaryFace {
    std::size_t cell{0};
    std::size_t face{0};
  };
  std::vector<BoundaryFace> boundary;
  RockPoints points;
  for (const auto cell : cells) {
    const auto corners = cornersOf(chunk, cell);
    const auto place = placeOf(chunk, cell);
    for (const auto& point : cellPoints) {
      points.add((1 - point[0] - point[1] - point[2]) * corners[0] + point[0] * corners[1] +
                     point[1] * corners[2] + point[2] * corners[3],
                 chunk.groups[cell],
                 place);
    }
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto type = chunk.faces[cell][face].type;
      if (type != FaceType::Regular && type != FaceType::DynamicRupture) {
        boundary.push_back({.cell = cell, .face = face});
      }
    }
  }
  const auto cornersOfFace = [&](const BoundaryFace& at) {
    std::array<Eigen::Vector3d, 3> corners{};
    for (std::size_t k = 0; k < corners.size(); ++k) {
      corners[k] =
          Eigen::Vector3d(chunk.vertices[at.cell][MeshTools::FACE2NODES[at.face][k]].data());
    }
    return corners;
  };
  for (const auto& face : boundary) {
    const auto corners = cornersOfFace(face);
    for (const auto& point : facePoints) {
      points.add(pointOf(corners, point), chunk.groups[face.cell], placeOf(chunk, face.cell));
    }
  }
  const auto stress = stressAt(points);
  for (const auto& point : stress) {
    findings_.scale = std::max(findings_.scale, point.total().cwiseAbs().maxCoeff());
  }

  std::size_t next = 0;
  for (const auto cell : cells) {
    Eigen::Matrix3d mean = Eigen::Matrix3d::Zero();
    double sumOfWeights = 0;
    for (const auto weight : cellWeights) {
      mean += weight * stress[next].total();
      sumOfWeights += weight;
      ++next;
    }
    mean /= sumOfWeights;

    const auto corners = cornersOf(chunk, cell);
    Eigen::Matrix3d edges;
    edges << corners[1] - corners[0], corners[2] - corners[0], corners[3] - corners[0];
    const double volume = std::abs(edges.determinant()) / 6;
    if (!(volume > 0)) {
      // the run rejects such a cell, which the scan of the mesh reports
      continue;
    }
    // the gradients of the functions of the nodes, as rows
    Eigen::Matrix<double, 4, 3> gradients;
    gradients.bottomRows<3>() = edges.inverse();
    gradients.row(0) = -gradients.bottomRows<3>().colwise().sum();
    const double weight =
        densities[cell] * settings_.gravitationalAcceleration * volume / Cell::NumVertices;
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      if (isChosen(chunk.nodes[cell][k])) {
        auto& sum = sums_[chunk.nodes[cell][k]];
        sum.force -= volume * mean * gradients.row(static_cast<Eigen::Index>(k)).transpose().eval();
        sum.force(2) -= weight;
        sum.weight += weight;
      }
    }
  }

  for (const auto& face : boundary) {
    const Eigen::Vector3d normal = areaNormal(cornersOfFace(face));
    for (std::size_t p = 0; p < facePoints.size(); ++p) {
      const Eigen::Vector3d traction = stress[next].total() * normal;
      ++next;
      const auto& point = facePoints[p];
      const std::array<double, 3> values{1 - point[0] - point[1], point[0], point[1]};
      for (std::size_t k = 0; k < values.size(); ++k) {
        const auto node = chunk.nodes[face.cell][MeshTools::FACE2NODES[face.face][k]];
        if (isChosen(node)) {
          sums_[node].force += faceWeights[p] * values[k] * traction;
        }
      }
    }
  }
}

void StressCheck::addYielding(const meshscan::CellChunk& chunk,
                              const std::vector<std::size_t>& cells) {
  if (settings_.plasticity == nullptr || !settings_.plasticityParameters.enabled) {
    return;
  }
  const auto all = CellToVertexArray::fromVectors(chunk.vertices, chunk.groups);
  for (const auto config : settings_.runConfigs.configs()) {
    std::vector<std::size_t> ofConfig;
    for (const auto cell : cells) {
      const auto group = chunk.groups[cell];
      if (settings_.runConfigs.configOfGroup(group) == config &&
          !settings_.plasticityParameters.disabledGroups.contains(group)) {
        ofConfig.push_back(cell);
      }
    }
    if (ofConfig.empty()) {
      continue;
    }
    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
        // as PlasticityFeature::initModel
        const PlasticityPointGenerator generator(CellToVertexArray::subset(all, ofConfig),
                                                 plasticityNodes<Cfg>(),
                                                 settings_.plasticityParameters.pointwise);
        const bool fromFile = settings_.stressFile.has_value();
        auto parameters = evaluatePlasticity(*settings_.plasticity, generator, fromFile);
        if (fromFile) {
          std::vector<std::size_t> ids;
          std::vector<Eigen::Vector3d> centers;
          for (const auto cell : ofConfig) {
            const auto place = placeOf(chunk, cell);
            ids.push_back(place.id);
            centers.push_back(place.center);
          }
          setInitialStress(
              readCellStresses(settings_.stressFile.value(), ids, centers), generator, parameters);
        }

        const auto pointsPerCell = generator.outputPerCell();
        for (std::size_t i = 0; i < ofConfig.size(); ++i) {
          double beyond = 0;
          for (std::size_t p = 0; p < pointsPerCell; ++p) {
            const auto& point = parameters[i * pointsPerCell + p];
            const double angle = std::atan(point.bulkFriction);
            const double cohesion = point.plastCo * std::cos(angle);
            const double sine = std::sin(angle);
            const auto node = model::plasticity::yieldOfNode<double>(
                {point.sXX, point.sYY, point.sZZ, point.sXY, point.sYZ, point.sXZ},
                cohesion,
                sine,
                1.0);
            if (node.yields) {
              const auto& s = node.deviator;
              const double tau = std::sqrt(0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) +
                                           s[3] * s[3] + s[4] * s[4] + s[5] * s[5]);
              // (the factor is tau_c / tau - 1)
              beyond = std::max(beyond, -node.factor * tau);
            }
          }
          ++findings_.plasticCells;
          if (beyond > 0) {
            ++findings_.yieldingCells;
            findings_.beyondStrength.offer(beyond, placeOf(chunk, ofConfig[i]).center);
          }
        }
      }
    });
  }
}

void StressCheck::checkSurface(StressFindings& findings) const {
  const auto facePoints = quadrature::simplexRule<2>(QuadraturePoints).first;
  RockPoints points;
  std::vector<Eigen::Vector3d> normals;
  for (const auto& [hash, face] : surface_.entries()) {
    const Eigen::Vector3d normal = areaNormal(face.corners).normalized();
    for (const auto& point : facePoints) {
      points.add(pointOf(face.corners, point), face.group, face.cell);
      normals.push_back(normal);
    }
  }
  const auto stress = stressAt(points);
  findings.surfaceFaces = surface_.entries().size();
  for (std::size_t p = 0; p < stress.size(); ++p) {
    findings.surface.offer((stress[p].effective() * normals[p]).norm(), points[p]);
  }
}

void StressCheck::checkFaults(StressFindings& findings) const {
  if (settings_.fault == nullptr) {
    return;
  }
  const auto names = faultStressNames(*settings_.fault);
  if (names.empty()) {
    return;
  }
  const auto facePoints = quadrature::simplexRule<2>(QuadraturePoints).first;
  // the same points in the model of the faults, and in the rock on one side or both sides of them
  Points onFault;
  RockPoints inRock;
  std::vector<Eigen::Vector3d> normals;
  std::vector<std::size_t> sides;
  for (const auto& [hash, face] : faults_.entries()) {
    const auto& known = face.plus.has_value() ? face.plus : face.minus;
    if (!known.has_value()) {
      continue;
    }
    auto corners = known->corners;
    if (!face.plus.has_value()) {
      // the normal of a fault leads from its plus side to its minus side
      std::swap(corners[1], corners[2]);
    }
    const Eigen::Vector3d normal = areaNormal(corners).normalized();
    for (const auto& reference : facePoints) {
      const auto point = pointOf(corners, reference);
      onFault.add(point, static_cast<int>(face.tag));
      normals.push_back(normal);
      sides.push_back(0);
      for (const auto& side : {face.plus, face.minus}) {
        if (side.has_value()) {
          inRock.add(point, side->group, side->cell);
          ++sides.back();
        }
      }
    }
  }
  const auto rock = stressAt(inRock);
  const auto fault = faultTractionAt(*settings_.fault, names, onFault, normals);
  findings.faultFaces = faults_.entries().size();
  std::size_t next = 0;
  for (std::size_t p = 0; p < fault.size(); ++p) {
    Eigen::Matrix3d mean = Eigen::Matrix3d::Zero();
    for (std::size_t side = 0; side < sides[p]; ++side) {
      mean += rock[next].effective() / static_cast<double>(sides[p]);
      ++next;
    }
    findings.fault.offer((fault[p] - mean * normals[p]).norm(), onFault[p]);
  }
}

StressFindings StressCheck::findings() const {
  auto findings = findings_;
  findings.withPressure = withPressure_;
  std::vector<double> missing;
  double force = 0;
  double weight = 0;
  for (const auto& [node, sum] : sums_) {
    if (sum.complete && sum.weight > 0) {
      const double share = sum.force.norm() / sum.weight;
      missing.push_back(share);
      findings.missing.offer(share, sum.place);
      force += sum.force(2);
      weight += sum.weight;
    }
  }
  std::ranges::sort(missing);
  findings.nodes = missing.size();
  findings.missingMedian = quantile(missing, 0.5);
  findings.missing99 = quantile(missing, 0.99);
  // where the stress carries nothing, the missing force is the weight, downwards
  findings.carried = weight > 0 ? 1 + force / weight : 0;
  checkSurface(findings);
  checkFaults(findings);
  return findings;
}

} // namespace seissol::initializer::stresscheck
