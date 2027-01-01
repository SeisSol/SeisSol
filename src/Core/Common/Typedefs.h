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

#include <cstddef>

namespace seissol {

/// The quadrature rule on the fault faces, at whose points the friction laws are solved: the
/// conical product rule with (order + 1)^2 points (Stroud), or a symmetric rule with fewer points.
/// The build chooses it for all its configurations (DR_QUAD_RULE).
enum class DRQuadRuleType { Stroud, Dunavant, WitherdenVincent };

/// The basis of the polynomials of a cell and of a face (BASIS), with the matrices SeisSol/matrices
/// writes for it. A checkpoint stores the value, so a basis keeps its number.
enum class BasisType { Dubiner = 0, DubinerNormalized = 1, Bernstein = 2 };

/// The variant of a configuration: its base, or a companion of it whose material varies inside a
/// cell (Nodal), or whose cells may be curved as well (Curved); see cmake/configs.cmake.
enum class OperatorVariant { Standard = 0, Nodal = 1, Curved = 2 };

/// How many variants there are.
inline constexpr std::size_t OperatorVariantCount = 3;

/// Whether the build computes on the host or on a device (see `HardwareSupport` in Alignment.h).
enum class BuildType { Cpu, Gpu };

/// The programming model by which the build reaches its device; none in a build for the host (see
/// `Backend` in Alignment.h).
enum class DeviceBackend { None, Cuda, Hip, Sycl };

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_TYPEDEFS_H_
