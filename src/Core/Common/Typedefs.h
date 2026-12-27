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

/// The quadrature rule on the fault faces, at whose points the friction laws are solved: the
/// conical product rule with (order + 1)^2 points (Stroud), or a symmetric rule with fewer points.
/// The build chooses it for all its configurations (DR_QUAD_RULE).
enum class DRQuadRuleType { Stroud, Dunavant, WitherdenVincent };

/// Whether the build computes on the host or on a device (see `HardwareSupport` in Alignment.h).
enum class BuildType { Cpu, Gpu };

/// The programming model by which the build reaches its device; none in a build for the host (see
/// `Backend` in Alignment.h).
enum class DeviceBackend { None, Cuda, Hip, Sycl };

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_TYPEDEFS_H_
