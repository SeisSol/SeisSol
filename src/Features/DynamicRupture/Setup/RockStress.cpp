// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RockStress.h"

#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Parallel/MPI.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::dr::initializer {

using seissol::initializer::CellStresses;

namespace {

using Corners = std::array<Eigen::Vector3d, Cell::NumVertices>;

Corners cornersOf(const Element& cell, const std::vector<Vertex>& vertices) {
  Corners corners{};
  for (std::size_t i = 0; i < corners.size(); ++i) {
    corners[i] = Eigen::Vector3d(vertices[cell.vertices[i]].coords.data());
  }
  return corners;
}

Corners cornersOf(const geometry::GhostElementMetadata& cell) {
  Corners corners{};
  for (std::size_t i = 0; i < corners.size(); ++i) {
    corners[i] = Eigen::Vector3d(cell.vertices[i].data());
  }
  return corners;
}

Eigen::Vector3d centerOf(const Corners& corners) {
  return (corners[0] + corners[1] + corners[2] + corners[3]) / Cell::NumVertices;
}

Eigen::Vector3d faceCenterOf(const Corners& corners, std::size_t side) {
  const auto& nodes = MeshTools::FACE2NODES[side];
  return (corners[nodes[0]] + corners[nodes[1]] + corners[nodes[2]]) / Face::NumVertices;
}

} // namespace

RockStress::RockStress(const std::string& file, const geometry::MeshReader& mesh) {
  const auto& elements = mesh.getElements();
  const auto& vertices = mesh.getVertices();

  // the cells at the faces, each once
  std::unordered_map<std::size_t, std::size_t> positions;
  std::vector<std::size_t> ids;
  std::vector<Eigen::Vector3d> centers;
  const auto positionOf = [&](std::size_t id, const Corners& corners) {
    const auto [found, isNew] = positions.emplace(id, ids.size());
    if (isNew) {
      ids.push_back(id);
      centers.push_back(centerOf(corners));
    }
    return found->second;
  };

  // The corners of the cell on one side of a face, which is `element` on this rank, or without a
  // value behind the side `side` of the cell `other`, which is.
  const auto cornersOn =
      [&](const OptionalSize& element, const OptionalSize& other, std::int8_t side) {
        if (element.hasValue()) {
          return cornersOf(elements[element.value()], vertices);
        }
        const auto& cell = elements[other.value()];
        return cornersOf(
            mesh.getGhostlayerMetadata().at(cell.neighborRanks[side])[cell.mpiIndices[side]]);
      };

  sides_.reserve(mesh.getFault().size());
  for (const auto& face : mesh.getFault()) {
    // (in the same way on both ranks of a face, so that these find the same stress)
    const auto plus = cornersOn(face.element, face.neighborElement, face.neighborSide);
    const auto minus = cornersOn(face.neighborElement, face.element, face.side);
    sides_.push_back(
        {Side{.cell = positionOf(face.globalId, plus)},
         Side{.cell = positionOf(face.neighborGlobalId, minus),
              .shift = faceCenterOf(minus, face.neighborSide) - faceCenterOf(plus, face.side)}});
  }
  stresses_ = seissol::initializer::readCellStresses(file, ids, centers, Mpi::mpi.comm());
}

std::array<double, CellStresses::Components> RockStress::at(std::size_t face,
                                                            const Eigen::Vector3d& place) const {
  std::array<double, CellStresses::Components> mean{};
  for (const auto& side : sides_[face]) {
    const auto stress = stresses_.at(side.cell, place + side.shift);
    for (std::size_t i = 0; i < mean.size(); ++i) {
      mean[i] += stress[i] / 2;
    }
  }
  return mean;
}

} // namespace seissol::dr::initializer
