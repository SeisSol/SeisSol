// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_BUILDINFO_H_
#define SEISSOL_SRC_BUILDINFO_H_

#include <string>
namespace seissol {

/// What the executable was built from and with: the version and the last commit of the source, the
/// architectures, the device backend, the compiler and the build type; for the log and the run
/// summary. CMake fills the values in (see BuildInfo.cpp.in).
struct BuildInfo {
  const static std::string VersionString;
  const static std::string CommitHash;
  const static std::string CommitYear;
  const static std::string CommitTimestamp;
  const static std::string SeisSolHostArch;
  const static std::string SeisSolDeviceArch;
  const static std::string SeisSolDeviceBackend;
  const static std::string CompilerId;
  const static std::string CompilerVersion;
  const static std::string BuildType;
};

} // namespace seissol

#endif // SEISSOL_SRC_BUILDINFO_H_
