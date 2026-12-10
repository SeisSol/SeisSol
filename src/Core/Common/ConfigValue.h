// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_CONFIGVALUE_H_
#define SEISSOL_SRC_CORE_COMMON_CONFIGVALUE_H_

#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>

namespace seissol {

/**
 * @brief The choices that select the kernels of a build, as a runtime value.
 *
 * A compile-time configuration (the generated `Config`) carries one of these as its `Value` and
 * takes each of its constants from the corresponding field, so both describe the same thing. A
 * value can be stored, compared and looked up, which is what code needs that does not know the
 * configuration as a type.
 *
 * What the choices imply for the generated tensors (their sizes, the number of points on a face,
 * ...) is not part of the value: that depends on the target as well. Neither are the choices an
 * executable makes for all of its configurations alike, the solver of a material, the quadrature
 * rule of the dynamic rupture faces and the basis (see `configSolver`, `builtDRQuadRule` and
 * `builtBasis`).
 *
 * A value-initialized `ConfigValue` names no configuration.
 */
struct ConfigValue {
  std::size_t convergenceOrder{};
  std::size_t relaxationMechanisms{};
  model::MaterialType materialType{};
  RealType precision{};
  std::size_t numSimulations{};
  /// a base configuration, or one of its companions (see OperatorVariant)
  OperatorVariant variant{OperatorVariant::Standard};
};

constexpr bool operator==(const ConfigValue& lhs, const ConfigValue& rhs) {
  return lhs.convergenceOrder == rhs.convergenceOrder &&
         lhs.relaxationMechanisms == rhs.relaxationMechanisms &&
         lhs.materialType == rhs.materialType && lhs.precision == rhs.precision &&
         lhs.numSimulations == rhs.numSimulations && lhs.variant == rhs.variant;
}

constexpr bool operator!=(const ConfigValue& lhs, const ConfigValue& rhs) { return !(lhs == rhs); }

/// The name of a material in a configuration name, e.g. `elastic`.
std::string_view materialTypeName(model::MaterialType type);

/// The name of a solver, e.g. `linearck`.
std::string_view solverTypeName(SolverType type);

/// The name of a quadrature rule for dynamic rupture faces, e.g. `stroud`.
std::string_view drQuadRuleName(DRQuadRuleType rule);

/// The name of a basis of the polynomials of a cell, as the option BASIS takes it, e.g.
/// `bernstein`.
std::string_view basisName(BasisType basis);

/// The name of a variant of a configuration, as its configuration name ends with it: empty for a
/// base, "nodal" or "curved" for a companion.
std::string_view variantName(OperatorVariant variant);

/**
 * @brief The canonical name of a configuration.
 *
 * It lists every field of the value in a fixed order, as
 *
 *     <material>[-m<mechanisms>]-o<order>-<precision>[-s<simulations>][-<variant>]
 *
 * e.g. `elastic-o6-f64` or `viscoelastic-m3-o4-f32-s8`. Every part after the material starts with a
 * letter that says what it is. The mechanisms are left out when there are none, the simulations
 * when there is only one. Distinct values have distinct names, so a name can stand for a
 * configuration outside the executable, e.g. in a file.
 */
std::string configName(const ConfigValue& value);

/**
 * @brief The value a canonical name stands for.
 *
 * Returns nothing for every string that `configName` does not produce, including other spellings
 * of a valid configuration (such as `o06`, an explicit `m0` or `s1`, or another order of the
 * parts).
 */
std::optional<ConfigValue> parseConfigName(std::string_view name);

/// A description of the configuration for humans; one field per line.
std::string describeConfig(const ConfigValue& value);

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_CONFIGVALUE_H_
