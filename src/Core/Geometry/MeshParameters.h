// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_MESHPARAMETERS_H_
#define SEISSOL_SRC_CORE_GEOMETRY_MESHPARAMETERS_H_

#include <Eigen/Dense>
#include <optional>
#include <string>

namespace seissol::initializer::parameters {

/// Where the mesh comes from: from a file in the PUML format, or from the generator of box meshes
/// (section `cubegenerator`).
enum class MeshFormat : int { PUML, CubeGenerator };

/// How a PUML mesh stores the tags of the four faces of a cell: packed into one integer with 8
/// (I32) or 16 bits (I64) for each of them, or as four integers (I32x4). Auto takes what the file
/// says or implies (see geometry::boundaryFormatOf()).
enum class BoundaryFormat : int { Auto, I32, I64, I32x4 };

/// What tells which cells of a PUML mesh are neighbors: the vertices in space, or a topology of its
/// own, e.g. for a periodic mesh, which gives the vertices of each cell once more (IdentifyFace) or
/// a vertex to identify each vertex with (IdentifyVertex). Auto takes what the file says or implies
/// (see geometry::topologyFormatOf()).
enum class TopologyFormat : int { Auto, Geometric, IdentifyFace, IdentifyVertex };

/// Where the positions in a mesh go before anything looks at them: they are displaced first, and
/// multiplied by the matrix `scaling` then.
struct MeshTransform {
  Eigen::Vector3d displacement{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d scaling{Eigen::Matrix3d::Identity()};

  /// whether every position stays where it is
  [[nodiscard]] bool isIdentity() const {
    return displacement == Eigen::Vector3d::Zero() && scaling == Eigen::Matrix3d::Identity();
  }

  /// where the position `xyz` goes
  [[nodiscard]] Eigen::Vector3d operator()(const Eigen::Vector3d& xyz) const {
    return scaling * (xyz + displacement);
  }
};

/// A layer of cells that SeisSol puts in front of the absorbing boundary of the mesh (see
/// geometry::extrude()).
struct ExtrusionParameters {
  /// how thick it is, in the units of the run; there is none for zero
  double thickness{0};
  /// how many cells are on top of each other in it; for zero, so many that they are about as large
  /// as those they stand on
  std::size_t cells{0};
  /// how much higher each of these is than the one before, going outwards; one at least
  double growth{1};

  [[nodiscard]] bool enabled() const { return thickness > 0; }
};

/// The mesh of a run, and how it is read and partitioned (section `meshnml`).
struct MeshParameters {
  bool showEdgeCutStatistics{false};
  BoundaryFormat pumlBoundaryFormat{BoundaryFormat::Auto};
  TopologyFormat pumlTopologyFormat{TopologyFormat::Auto};
  MeshFormat meshFormat{MeshFormat::PUML};
  std::string meshFileName;
  std::string partitioningLib{"Default"};
  std::optional<std::string> faceMapFile;
  MeshTransform transform;
  ExtrusionParameters extrusion;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_GEOMETRY_MESHPARAMETERS_H_
