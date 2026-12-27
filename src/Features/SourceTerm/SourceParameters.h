// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_SOURCEPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_SOURCEPARAMETERS_H_

#include <string>

namespace seissol::initializer::parameters {

/// The kind of file that the point sources of a run come from, by its number in the parameter file
/// (`type`): an NRF file (NetCDF rupture format, see rconv) or an FSRM file, an older text format.
enum class PointSourceType : int { None = 0, NrfSource = 42, FsrmSource = 50 };

/// The point sources of a run (section `sourcetype`).
struct SourceParameters {
  PointSourceType type{PointSourceType::None};
  std::string fileName;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_SOURCEPARAMETERS_H_
