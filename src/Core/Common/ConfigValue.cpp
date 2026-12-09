// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ConfigValue.h"

#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"

#include <array>
#include <cstddef>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace seissol {

namespace {

template <typename T>
using NameEntry = std::pair<T, std::string_view>;

// (the names of the kinds of material come with them, see MaterialType.h)
constexpr const auto& MaterialNames = model::MaterialTypeNames;

// (the names of the kinds of solver come with them, see Typedefs.h)
constexpr const auto& SolverNames = SolverTypeNames;

constexpr std::array<NameEntry<DRQuadRuleType>, 3> DRQuadRuleNames{{
    {DRQuadRuleType::Stroud, "stroud"},
    {DRQuadRuleType::Dunavant, "dunavant"},
    {DRQuadRuleType::WitherdenVincent, "witherdenvincent"},
}};

constexpr std::array<NameEntry<BasisType>, 3> BasisNames{{
    {BasisType::Dubiner, "dubiner"},
    {BasisType::DubinerNormalized, "dubiner-normalized"},
    {BasisType::Bernstein, "bernstein"},
}};

// the variants of the companions; a base has none in its name
constexpr std::array<NameEntry<OperatorVariant>, 3> VariantNames{{
    {OperatorVariant::Standard, ""},
    {OperatorVariant::Nodal, "nodal"},
    {OperatorVariant::Curved, "curved"},
}};

constexpr std::array<RealType, 2> Precisions{RealType::F32, RealType::F64};

template <typename T, std::size_t N>
std::string_view nameOf(const std::array<NameEntry<T>, N>& table, T value) {
  for (const auto& [entry, name] : table) {
    if (entry == value) {
      return name;
    }
  }
  return "unknown";
}

template <typename T, std::size_t N>
std::optional<T> entryOf(const std::array<NameEntry<T>, N>& table, std::string_view name) {
  for (const auto& [entry, entryName] : table) {
    if (entryName == name) {
      return entry;
    }
  }
  return std::nullopt;
}

std::optional<RealType> precisionOf(std::string_view name) {
  for (const auto precision : Precisions) {
    if (stringRealType(precision) == name) {
      return precision;
    }
  }
  return std::nullopt;
}

/// A number after a one-letter prefix, e.g. `o6`; nothing but digits may follow the prefix.
std::optional<std::size_t> prefixedNumber(std::string_view token, char prefix) {
  if (token.size() < 2 || token.front() != prefix) {
    return std::nullopt;
  }
  std::size_t number = 0;
  for (const char digit : token.substr(1)) {
    if (digit < '0' || digit > '9') {
      return std::nullopt;
    }
    // a number too large to be represented does not survive the comparison with the canonical
    // name in `parseConfigName`
    number = 10 * number + static_cast<std::size_t>(digit - '0');
  }
  return number;
}

std::vector<std::string_view> split(std::string_view text, char separator) {
  std::vector<std::string_view> parts;
  std::size_t start = 0;
  while (true) {
    const auto position = text.find(separator, start);
    if (position == std::string_view::npos) {
      parts.push_back(text.substr(start));
      return parts;
    }
    parts.push_back(text.substr(start, position - start));
    start = position + 1;
  }
}

} // namespace

std::string_view materialTypeName(model::MaterialType type) { return nameOf(MaterialNames, type); }

std::string_view solverTypeName(SolverType type) { return nameOf(SolverNames, type); }

std::string_view drQuadRuleName(DRQuadRuleType rule) { return nameOf(DRQuadRuleNames, rule); }

std::string_view basisName(BasisType basis) { return nameOf(BasisNames, basis); }

std::string_view variantName(OperatorVariant variant) { return nameOf(VariantNames, variant); }

std::string configName(const ConfigValue& value) {
  std::string name;
  name += materialTypeName(value.materialType);
  if (value.relaxationMechanisms > 0) {
    name += "-m" + std::to_string(value.relaxationMechanisms);
  }
  name += "-o" + std::to_string(value.convergenceOrder);
  name += '-';
  name += stringRealType(value.precision);
  if (value.numSimulations != 1) {
    name += "-s" + std::to_string(value.numSimulations);
  }
  if (value.variant != OperatorVariant::Standard) {
    name += '-';
    name += variantName(value.variant);
  }
  return name;
}

std::optional<ConfigValue> parseConfigName(std::string_view name) {
  const auto tokens = split(name, '-');
  std::size_t next = 0;
  const auto peek = [&]() -> std::string_view {
    return next < tokens.size() ? tokens[next] : std::string_view{};
  };

  ConfigValue value{};

  const auto material = entryOf(MaterialNames, peek());
  if (!material.has_value()) {
    return std::nullopt;
  }
  value.materialType = material.value();
  ++next;

  if (const auto mechanisms = prefixedNumber(peek(), 'm'); mechanisms.has_value()) {
    value.relaxationMechanisms = mechanisms.value();
    ++next;
  }

  const auto order = prefixedNumber(peek(), 'o');
  if (!order.has_value()) {
    return std::nullopt;
  }
  value.convergenceOrder = order.value();
  ++next;

  const auto precision = precisionOf(peek());
  if (!precision.has_value()) {
    return std::nullopt;
  }
  value.precision = precision.value();
  ++next;

  value.numSimulations = 1;
  if (const auto simulations = prefixedNumber(peek(), 's'); simulations.has_value()) {
    value.numSimulations = simulations.value();
    ++next;
  }

  if (!peek().empty()) {
    if (const auto variant = entryOf(VariantNames, peek());
        variant.has_value() && variant.value() != OperatorVariant::Standard) {
      value.variant = variant.value();
      ++next;
    }
  }

  if (next != tokens.size()) {
    return std::nullopt;
  }

  // every value has exactly one name; any other spelling does not name it
  if (configName(value) != name) {
    return std::nullopt;
  }
  return value;
}

std::string describeConfig(const ConfigValue& value) {
  std::ostringstream stream;
  stream << "Material: " << materialTypeName(value.materialType) << "\n";
  stream << "Relaxation mechanisms: " << value.relaxationMechanisms << "\n";
  stream << "Convergence order: " << value.convergenceOrder << "\n";
  stream << "Precision: " << stringRealType(value.precision) << "\n";
  stream << "Fused simulations: " << value.numSimulations << "\n";
  if (value.variant != OperatorVariant::Standard) {
    stream << "Variant: " << variantName(value.variant) << " (a companion, see MATERIAL_NODAL and "
           << "CURVILINEAR)\n";
  }
  return stream.str();
}

} // namespace seissol
