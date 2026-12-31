// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STRESSMODEL_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STRESSMODEL_H_

#include "Core/Data/DataTable.h"

#include <Eigen/Core>
#include <array>
#include <set>
#include <string>
#include <vector>

namespace seissol::equilibrium {

/// The components of the stress, as the easi files name them.
constexpr std::array<const char*, 6> StressNames{"s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz"};
/// The pressure in the pores of the rock; a file that gives it gives effective stresses.
constexpr const char* PressureName = "p";

/// The stress at a point; a tension is positive.
struct PointStress {
  /// as the model gives it, in the order of StressNames
  std::array<double, StressNames.size()> given{};
  double pressure{0};

  [[nodiscard]] Eigen::Matrix3d effective() const {
    const auto& s = given;
    Eigen::Matrix3d tensor;
    tensor << s[0], s[3], s[5], s[3], s[1], s[4], s[5], s[4], s[2];
    return tensor;
  }
  /// The stress that carries the weight: the pressure in the pores, if there is one, takes its
  /// part.
  [[nodiscard]] Eigen::Matrix3d total() const {
    return effective() - pressure * Eigen::Matrix3d::Identity();
  }
};

/// The components of the stress of the rock that a model which supplies `supplied` lacks.
std::vector<std::string> missingStresses(const std::set<std::string>& supplied);

/// Lets the model that `table` goes to write the stress at the points of the table into `stress`,
/// one entry per point; the pressure as well, if `withPressure`.
void bindStress(data::DataTable& table, std::vector<PointStress>& stress, bool withPressure);

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STRESSMODEL_H_
