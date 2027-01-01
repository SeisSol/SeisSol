// SPDX-FileCopyrightText: 2015 SeisSol Group
// SPDX-FileCopyrightText: 2023 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_NRF_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_NRF_H_

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <vector>

namespace seissol::sourceterm {

/// The units of the members of Subfault, as texts. It is named like the compound type of NRF files
/// that rconv writes with it; SeisSol does not read it.
// NOLINTNEXTLINE(readability-identifier-naming)
struct Subfault_units {
  char* tinit;
  char* timestep;
  char* mu;
  char* area;
  char* tan1;
  char* tan2;
  char* normal;
};

/// A point source of an NRF file: its onset and its sampling interval [s], its shear modulus [Pa]
/// (zero for the one of the cell), its area [m^2], two tangents and the normal of the fault. The
/// compound type of the file has this layout, since it is read and written as it is.
using Subfault = struct Subfault {
  double tinit{};
  double timestep{};
  double mu{};
  double area{};
  Eigen::Vector3d tan1;
  Eigen::Vector3d tan2;
  Eigen::Vector3d normal;
};

using Offsets = std::array<unsigned, 3U>;

/// The content of an NRF file, by point source: its position [m] and its slip rates [m/s] along
/// tan1, tan2 and the normal of its subfault.
struct NRF {
  std::vector<Eigen::Vector3d> centres;
  std::vector<Subfault> subfaults;
  /// where the samples of a source start in each of the `sliprates`; they end where those of the
  /// next one start, so that there is one entry more than sources
  std::vector<Offsets> sroffsets;
  std::array<std::vector<double>, 3U> sliprates;
  [[nodiscard]] std::size_t size() const { return centres.size(); }
};
} // namespace seissol::sourceterm

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_NRF_H_
