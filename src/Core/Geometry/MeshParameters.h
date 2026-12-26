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

enum class MeshFormat : int { PUML, CubeGenerator };

enum class BoundaryFormat : int { Auto, I32, I64, I32x4 };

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

struct MeshParameters {
  bool showEdgeCutStatistics{false};
  BoundaryFormat pumlBoundaryFormat{BoundaryFormat::Auto};
  TopologyFormat pumlTopologyFormat{TopologyFormat::Auto};
  MeshFormat meshFormat{MeshFormat::PUML};
  std::string meshFileName;
  std::string partitioningLib{"Default"};
  std::optional<std::string> faceMapFile;
  MeshTransform transform;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_GEOMETRY_MESHPARAMETERS_H_
