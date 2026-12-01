// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_COMMON_TYPEDEFS_H_
#define SEISSOL_SRC_CORE_COMMON_TYPEDEFS_H_

// the schemes that advance a cell in time (SolverType) and their names, which the build generates
// from the solvers of SeisSol (SEISSOL_SOLVERS in cmake/confignames.cmake)
#include "SolverTypes.h" // IWYU pragma: export

namespace seissol {

enum class DRQuadRuleType { Stroud, Dunavant, WitherdenVincent };

enum class BuildType { Cpu, Gpu };

enum class DeviceBackend { None, Cuda, Hip, Sycl };

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_TYPEDEFS_H_
