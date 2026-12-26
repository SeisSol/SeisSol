// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_GEOMETRY_MESHFILESAMPLE_H_
#define SEISSOL_SRC_GEOMETRY_MESHFILESAMPLE_H_

#include "Common/Constants.h"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer::parameters {
struct MeshParameters;
} // namespace seissol::initializer::parameters

namespace seissol::geometry {

/// What a mesh file of the PUML format says of the points of a run, before it is read as a mesh:
/// on one process, without MPI, and a piece at a time, whatever its size.
struct MeshFileSample {
  using Point = std::array<double, Cell::Dim>;

  struct SampledCell {
    /// its number in the file
    std::size_t id{0};
    int group{0};
    /// its vertices in the order of a run (canonicalVertexOrder())
    std::array<Point, Cell::NumVertices> vertices{};
  };

  /// The box around the vertices, where a run puts them: displaced and scaled.
  Point lower{};
  Point upper{};
  /// The groups of the cells, in ascending order.
  std::vector<int> groups;
  /// How many cells the file has.
  std::size_t cellCount{0};
  /// Some of them, in the order of the file: all if there are no more than asked for, or else
  /// blocks spread over the file, and a few of every group.
  std::vector<SampledCell> cells;
};

/// Reads the box, the groups and about `cells` cells of the mesh file of `mesh`. Nothing where the
/// file has no such data, or this build does not read it. Of a mesh whose topology is not that of
/// its vertices (periodic boundaries), the vertices of a cell may be in another order than in a
/// run.
std::optional<MeshFileSample> sampleMeshFile(const initializer::parameters::MeshParameters& mesh,
                                             std::size_t cells);

} // namespace seissol::geometry

#endif // SEISSOL_SRC_GEOMETRY_MESHFILESAMPLE_H_
