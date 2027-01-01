// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_T_H_

// The cells around the faces of a fault, on any number of ranks: against all cells of the mesh,
// which each rank also has by itself here.

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Parallel/MPI.h"
#include "FaultedBox.h"
#include "Features/DynamicRupture/Setup/FacePatch.h"

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <mpi.h>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace facepatch {

using Corners = Eigen::Matrix<double, Cell::Dim, Cell::NumVertices>;

/// Two places are the same one if they are this close; the edges of the cells are around 1.
constexpr double Near = 1e-9;

/// Lets every rank work by itself as long as it exists.
class Alone {
  public:
  Alone() { Mpi::mpi.setComm(MPI_COMM_SELF); }
  ~Alone() { Mpi::mpi.setComm(MPI_COMM_WORLD); }
  Alone(const Alone&) = delete;
  Alone(Alone&&) = delete;
  auto operator=(const Alone&) -> Alone& = delete;
  auto operator=(Alone&&) -> Alone& = delete;
};

inline Corners cornersOf(const geometry::MeshReader& mesh, const Element& element) {
  Corners corners;
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    corners.col(i) = Eigen::Vector3d(mesh.getVertices()[element.vertices[i]].coords.data());
  }
  return corners;
}

inline Eigen::Matrix3d cornersOfSide(const Corners& corners, std::size_t side) {
  Eigen::Matrix3d ofSide;
  for (Eigen::Index i = 0; i < ofSide.cols(); ++i) {
    ofSide.col(i) = corners.col(MeshTools::FACE2NODES[side][i]);
  }
  return ofSide;
}

/// Whether two places, or cells with corners in the same order, are the same. One coordinate tells
/// most of them apart, in a fraction of the time that all take if the code is not optimized.
template <typename FirstT, typename SecondT>
bool isSame(const FirstT& first, const SecondT& second) {
  return std::abs(first(0, 0) - second(0, 0)) < Near && (first - second).norm() < Near;
}

/// Whether one of the points `points` (its columns) is the point `point`.
template <typename PointsT>
bool isAmong(const Eigen::Vector3d& point, const PointsT& points) {
  for (Eigen::Index i = 0; i < points.cols(); ++i) {
    if (isSame(points.col(i), point)) {
      return true;
    }
  }
  return false;
}

// --- the cells of a patch ------------------------------------------------------------------------

/// A box with faults that meet, one of which ends inside, and another one where the box goes on
/// periodically. It has the fewest cubes along y that a periodic box can have, so that some cells
/// lie at a face twice.
inline FaultedBox boxWithFaults(bool periodic) {
  static const Eigen::Vector3d Extent(4, 2, 3);
  return {geometry::BoxMeshSpec{.cubes = {4, 2, 3},
                                .origin = {0, 0, 0},
                                .extent = {4, 2, 3},
                                .periodic = {periodic, periodic, periodic},
                                .group = {}},
          [](const Eigen::Vector3d& center) {
            const auto isAt = [](double value, double plane) {
              return std::abs(value - plane) < Near;
            };
            return isAt(center(1), 0) || isAt(center(1), 2) ||
                   (isAt(center(1), 1) && center(2) < 2) || (isAt(center(0), 2) && center(1) < 1);
          },
          // no cell is like another one, but the box still goes on periodically
          [](const Eigen::Vector3d& vertex) {
            const Eigen::Array3d at = 2 * std::numbers::pi * vertex.cwiseQuotient(Extent).array() +
                                      Eigen::Array3d(1, 2, 3);
            return Eigen::Vector3d(vertex + 0.1 * Eigen::Vector3d(std::sin(at.sum()),
                                                                  std::cos(at(1) - at(2)),
                                                                  std::sin(at(0) + 2 * at(1))));
          },
          {20, 30, 40}};
}

/// A cell of the mesh in one of the places where it lies.
struct Image {
  const Element* element{};
  Corners corners;
};

/// All cells of the box, and those that lie around it where it is periodic.
inline std::vector<Image> imagesOf(const geometry::MeshReader& mesh, bool periodic) {
  std::vector<Image> images;
  const int reach = periodic ? 1 : 0;
  for (int x = -reach; x <= reach; ++x) {
    for (int y = -reach; y <= reach; ++y) {
      for (int z = -reach; z <= reach; ++z) {
        const Eigen::Vector3d shift(4 * x, 2 * y, 3 * z);
        for (const auto& element : mesh.getElements()) {
          images.push_back(
              {.element = &element, .corners = cornersOf(mesh, element).colwise() + shift});
        }
      }
    }
  }
  return images;
}

/// The cells of a patch are all that have a corner in common with its face, as they are in the
/// mesh.
inline void checkCells(const dr::FacePatch& patch, const std::vector<Image>& images) {
  const auto face = cornersOfSide(patch.cells.front().corners, patch.side);
  std::size_t count = 0;
  for (const auto& image : images) {
    bool touches = false;
    for (Eigen::Index i = 0; i < image.corners.cols(); ++i) {
      touches = touches || isAmong(image.corners.col(i), face);
    }
    const auto cell = std::ranges::find_if(patch.cells, [&](const dr::PatchCell& candidate) {
      return isSame(candidate.corners, image.corners);
    });
    if (touches != (cell != patch.cells.end())) {
      FAIL_CHECK("a cell is missing in the patch or does not belong there");
    }
    if (cell == patch.cells.end()) {
      continue;
    }
    ++count;

    std::optional<std::uint8_t> firstOnFault;
    for (std::uint8_t side = 0; side < Cell::NumFaces; ++side) {
      const bool onFault = image.element->boundaries[side] == FaceType::DynamicRupture;
      CHECK(cell->onFault[side] == onFault);
      if (onFault && !firstOnFault.has_value()) {
        firstOnFault = side;
      }
    }
    CHECK(cell->sideOfFields == firstOnFault);
  }
  CHECK(count == patch.cells.size());
}

/// Each place has one number, and two cells know each other exactly if they have a face in common.
inline void checkNeighbors(const dr::FacePatch& patch) {
  std::map<std::size_t, Eigen::Vector3d> places;
  std::map<std::array<std::size_t, 3>, std::vector<std::pair<std::size_t, std::size_t>>> sides;
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    const auto& cell = patch.cells[place];
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      const auto known = places.emplace(cell.vertices[i], cell.corners.col(i)).first;
      CHECK((known->second - cell.corners.col(i)).norm() < Near);
    }
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      std::array<std::size_t, 3> vertices{};
      for (std::size_t i = 0; i < vertices.size(); ++i) {
        vertices[i] = cell.vertices[MeshTools::FACE2NODES[side][i]];
      }
      std::ranges::sort(vertices);
      sides[vertices].emplace_back(place, side);
    }
  }
  for (auto first = places.begin(); first != places.end(); ++first) {
    for (auto second = std::next(first); second != places.end(); ++second) {
      if ((first->second - second->second).norm() < Near) {
        FAIL_CHECK("a place has two numbers");
      }
    }
  }
  for (const auto& side : sides) {
    const auto& ofCells = side.second;
    REQUIRE(ofCells.size() <= 2);
    for (std::size_t i = 0; i < ofCells.size(); ++i) {
      const auto& [place, own] = ofCells[i];
      const auto& neighbor = patch.cells[place].neighbors[own];
      CHECK(neighbor.hasValue() == (ofCells.size() == 2));
      if (neighbor.hasValue()) {
        CHECK(neighbor.value() == ofCells[1 - i].first);
        CHECK(static_cast<std::size_t>(patch.cells[place].neighborSides[own]) ==
              ofCells[1 - i].second);
      }
    }
  }
}

/// The patch is that of the face `fault`, and starts with the cell on its plus side.
inline void checkFace(const dr::FacePatch& patch, const Fault& fault, const FaultedBox& box) {
  const auto& plus = patch.cells.front();
  REQUIRE(plus.neighbors[patch.side].hasValue());
  const auto& minus = patch.cells[plus.neighbors[patch.side].value()];
  const Eigen::Vector3d across = (minus.corners - plus.corners).rowwise().mean();
  CHECK(across.dot(Eigen::Vector3d(fault.normal.data())) > 0);
  if (fault.element.hasValue()) {
    const auto& element = box.getElements()[fault.element.value()];
    CHECK(patch.side == static_cast<std::size_t>(fault.side));
    CHECK(plus.corners == cornersOf(box, element));
  }
  if (fault.neighborElement.hasValue()) {
    // (on the other end of a periodic box, a cell is somewhere else)
    const auto& element = box.getElements()[fault.neighborElement.value()];
    Corners offset = minus.corners - cornersOf(box, element);
    offset.colwise() -= Eigen::Vector3d(offset.col(0));
    CHECK(offset.norm() < Near);
    CHECK(plus.neighborSides[patch.side] == fault.neighborSide);
  }
}

/// Whether two patches are the same to the last bit.
inline bool areSame(const dr::FacePatch& first, const dr::FacePatch& second) {
  return first.side == second.side &&
         std::ranges::equal(
             first.cells, second.cells, [](const dr::PatchCell& one, const dr::PatchCell& other) {
               return one.corners == other.corners && one.vertices == other.vertices &&
                      one.neighbors == other.neighbors &&
                      one.neighborSides == other.neighborSides && one.onFault == other.onFault &&
                      one.sideOfFields == other.sideOfFields;
             });
}

// --- flat faults ---------------------------------------------------------------------------------

/// A box with a fault in the plane y = 2, that `bend` moves along y by the place of its points, as
/// it does the other vertices. If `branches`, another fault stands on it in the plane x = 2.
template <typename BendT>
FaultedBox boxWithBend(bool branches, const BendT& bend) {
  return {geometry::BoxMeshSpec{.cubes = {4, 4, 4},
                                .origin = {0, 0, 0},
                                .extent = {4, 4, 4},
                                .periodic = {false, false, true},
                                .group = {}},
          [branches](const Eigen::Vector3d& center) {
            return std::abs(center(1) - 2) < Near ||
                   (branches && std::abs(center(0) - 2) < Near && center(1) > 2);
          },
          [&bend](const Eigen::Vector3d& vertex) {
            return Eigen::Vector3d(vertex(0), vertex(1) + bend(vertex(0)), vertex(2));
          },
          {30, 40, 20}};
}

/// The displacements of the corners by flatten(), for a corner each: the place and where it goes.
inline std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>>
    movesBetween(const dr::FacePatch& before, const dr::FacePatch& after) {
  std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> moves;
  for (std::size_t place = 0; place < before.cells.size(); ++place) {
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      moves.emplace_back(before.cells[place].corners.col(i), after.cells[place].corners.col(i));
    }
  }
  return moves;
}

} // namespace facepatch

TEST_CASE("The patch of a fault face has all cells at its corners" *
          doctest::test_suite("dynamicrupture")) {
  using namespace facepatch;
  for (const bool periodic : {false, true}) {
    CAPTURE(periodic);
    std::optional<FaultedBox> whole;
    std::vector<dr::FacePatch> ofWhole;
    {
      const Alone alone;
      whole.emplace(boxWithFaults(periodic));
      const dr::FacePatches patches(whole.value());
      for (std::size_t face = 0; face < whole->getFault().size(); ++face) {
        ofWhole.push_back(patches.of(face));
      }
    }
    // (the planes y = 0, which is one only in a periodic box, y = 1, and x = 2)
    REQUIRE(ofWhole.size() == (periodic ? 2 * 4 * 3 : 0) + 2 * 4 * 2 + 2 * 3);
    const auto images = imagesOf(whole.value(), periodic);

    const auto box = boxWithFaults(periodic);
    const dr::FacePatches patches(box);
    std::array<std::size_t, 1> plusFaces{};
    for (std::size_t face = 0; face < box.getFault().size(); ++face) {
      CAPTURE(face);
      const auto& fault = box.getFault()[face];
      const auto patch = patches.of(face);
      REQUIRE(patch.cells.size() > 2);
      checkFace(patch, fault, box);
      checkCells(patch, images);
      checkNeighbors(patch);
      // the same on all ranks that have the face, whatever the other ranks are
      CHECK(std::ranges::count_if(
                ofWhole, [&](const dr::FacePatch& other) { return areSame(patch, other); }) == 1);
      plusFaces[0] += fault.element.hasValue() ? 1 : 0;
    }
    Mpi::mpi.allreduceContainer(plusFaces, MPI_SUM);
    CHECK(plusFaces[0] == ofWhole.size());
  }
}

TEST_CASE("The fault around a face becomes plane, and nothing else moves" *
          doctest::test_suite("dynamicrupture")) {
  using namespace facepatch;
  const auto bend = [](double x) { return 0.15 * std::sin(1.3 * x); };
  for (const bool branches : {false, true}) {
    CAPTURE(branches);
    const auto box = boxWithBend(branches, bend);
    const dr::FacePatches patches(box);
    for (std::size_t face = 0; face < box.getFault().size(); ++face) {
      CAPTURE(face);
      const auto before = patches.of(face);
      const auto middle = cornersOfSide(before.cells.front().corners, before.side);
      const double center = middle.row(0).mean();
      const bool isFirst = std::abs(center - 2) > 0.1;
      // an edge of the face at which both faults meet
      const bool atBranch = branches && ((middle.row(0).array() - 2).abs() < Near &&
                                         (middle.row(1).array() - 2 - bend(2)).abs() < Near)
                                                .count() >= 2;

      auto after = before;
      REQUIRE(dr::flatten(after) == !atBranch);
      if (atBranch) {
        continue;
      }
      const Eigen::Vector3d normal =
          (middle.col(1) - middle.col(0)).cross(middle.col(2) - middle.col(0)).normalized();
      for (const auto& [from, to] : movesBetween(before, after)) {
        // the first fault goes up to the line where the other one stands on it
        const bool onFirst = std::abs(from(1) - 2 - bend(from(0))) < Near;
        const bool onSameSide = !branches || (from(0) - 2) * (center - 2) > -Near;
        const Eigen::Vector3d move = to - from;
        if (isFirst && onFirst && onSameSide) {
          CHECK(std::abs(normal.dot(to - middle.col(0))) < Near);
          CHECK(move.cross(normal).norm() < Near);
        } else {
          CHECK(move.norm() < Near);
        }
        if (isAmong(from, middle)) {
          CHECK(move.norm() == 0);
        }
      }
    }
  }
}

TEST_CASE("A fault with a sharp bend does not become plane" *
          doctest::test_suite("dynamicrupture")) {
  using namespace facepatch;
  for (const double slope : {0.1, 1.5}) {
    CAPTURE(slope);
    const auto box = boxWithBend(false, [&](double x) { return slope * std::abs(x - 2); });
    const dr::FacePatches patches(box);
    for (std::size_t face = 0; face < box.getFault().size(); ++face) {
      CAPTURE(face);
      auto patch = patches.of(face);
      const auto middle = cornersOfSide(patch.cells.front().corners, patch.side);
      const bool atBend = ((middle.row(0).array() - 2).abs() < Near).any();
      CHECK(dr::flatten(patch) == (slope < 1 || !atBend));
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_T_H_
