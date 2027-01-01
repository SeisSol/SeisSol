// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_CONFIGDISPATCH_H_
#define SEISSOL_SRC_CORE_COMMON_CONFIGDISPATCH_H_

#include "Config.h"
#include "Core/Common/ConfigRegistry.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>

namespace seissol {

/**
 * @brief The configurations built into the executable as types, in the order of their ids.
 *
 * Code that depends on a configuration as a type gets there from a `ConfigId` through
 * `dispatchConfig`, and back through `configIdOf`.
 */
using ConfigVariant = std::variant<SEISSOL_CONFIG_TYPES>;

namespace internal {

template <typename Cfg, std::size_t Index = 0>
constexpr ConfigId configIdOf() {
  static_assert(Index < std::variant_size_v<ConfigVariant>,
                "The configuration is not built into the executable.");
  if constexpr (std::is_same_v<std::variant_alternative_t<Index, ConfigVariant>, Cfg>) {
    return Index;
  } else {
    return configIdOf<Cfg, Index + 1>();
  }
}

/// Calls `function` with an object of the configuration with id `Id`.
template <typename Result, std::size_t Id, typename F>
Result callWithConfig(F&& function) {
  using ConfigT = std::variant_alternative_t<Id, ConfigVariant>;
  // as std::visit did: the table would otherwise convert every result to that of the first
  // configuration without a word, e.g. a Real<Cfg> of double precision to float
  static_assert(std::is_same_v<std::invoke_result_t<F, const ConfigT&>, Result>,
                "dispatchConfig takes a function whose result type is the same for every "
                "configuration.");
  static constexpr ConfigT Config{};
  return std::invoke(std::forward<F>(function), Config);
}

/// Dispatches through a table with one `callWithConfig` per configuration, without std::visit,
/// whose valueless case cannot occur here but would count as a possible exception for every caller.
/// An id outside the table throws std::out_of_range.
template <typename F, std::size_t... Ids>
decltype(auto) dispatchConfigById(ConfigId id, F&& function, std::index_sequence<Ids...> /*ids*/) {
  using Result = std::invoke_result_t<F, const std::variant_alternative_t<0, ConfigVariant>&>;
  static constexpr std::array<Result (*)(F&&), sizeof...(Ids)> Callers{
      &callWithConfig<Result, Ids, F>...};
  return Callers.at(id)(std::forward<F>(function));
}

/// Turns a variant of configurations into a tuple with one `T<Cfg>` for each configuration `Cfg`,
/// in their order, as the member `Type`; for PerConfig.
template <template <typename> typename T, typename Variant>
struct PerConfigValues;

template <template <typename> typename T, typename... Cfgs>
struct PerConfigValues<T, std::variant<Cfgs...>> {
  using Type = std::tuple<T<Cfgs>...>;
};

/// Turns a variant of configurations into the variant of the types `T<Cfg>` of each configuration
/// `Cfg`, in their order, as the member `Type`; for ConfigVariantOf.
template <template <typename> typename T, typename Variant>
struct OfConfigVariant;

template <template <typename> typename T, typename... Cfgs>
struct OfConfigVariant<T, std::variant<Cfgs...>> {
  using Type = std::variant<T<Cfgs>...>;
};

constexpr bool forEachConfigListsVariant() {
  std::size_t index = 0;
  bool listed = true;
#define SEISSOL_CONFIG_LISTED(Cfg) listed = listed && configIdOf<Cfg>() == index++;
  SEISSOL_FOR_EACH_CONFIG(SEISSOL_CONFIG_LISTED)
#undef SEISSOL_CONFIG_LISTED
  return listed && index == std::variant_size_v<ConfigVariant>;
}

} // namespace internal

static_assert(internal::forEachConfigListsVariant(),
              "SEISSOL_FOR_EACH_CONFIG lists the configurations of ConfigVariant, in its order.");

/// The id of a configuration type.
template <typename Cfg>
constexpr ConfigId configIdOf() {
  return internal::configIdOf<Cfg>();
}

namespace internal {
template <typename Cfg, OperatorVariant Variant, std::size_t Index = 0>
constexpr auto companionOf() {
  if constexpr (Index == std::variant_size_v<ConfigVariant>) {
    return std::type_identity<void>{};
  } else {
    using Candidate = std::variant_alternative_t<Index, ConfigVariant>;
    constexpr bool Matches = [] {
      auto value = Cfg::Value;
      value.variant = Variant;
      return Candidate::Value == value;
    }();
    if constexpr (Matches) {
      return std::type_identity<Candidate>{};
    } else {
      return companionOf<Cfg, Variant, Index + 1>();
    }
  }
}
} // namespace internal

/// The companion of the configuration `Cfg` of the variant `Variant` built into the executable (see
/// OperatorVariant): the configuration whose value is that of `Cfg` but for its variant; void where
/// the build has none.
template <typename Cfg, OperatorVariant Variant>
using CompanionOf = decltype(internal::companionOf<Cfg, Variant>())::type;

/**
 * @brief Calls `function` with the configuration type that `id` stands for.
 *
 * The configuration is passed as a value-initialized object of its type; `decltype` recovers the
 * type from it. `function` has to return the same type for every configuration. An id that no
 * configuration of the build has throws std::out_of_range.
 */
template <typename F>
decltype(auto) dispatchConfig(ConfigId id, F&& function) {
  return internal::dispatchConfigById(
      id,
      std::forward<F>(function),
      std::make_index_sequence<std::variant_size_v<ConfigVariant>>());
}

/// Calls `function` as `dispatchConfig` does, once for every configuration built into the
/// executable, in the order of their ids.
template <typename F>
void forEachConfig(const F& function) {
  for (ConfigId id = 0; id < std::variant_size_v<ConfigVariant>; ++id) {
    dispatchConfig(id, function);
  }
}

/// The largest convergence order among the configurations built into the executable.
constexpr std::size_t maxBuiltConvergenceOrder() {
  std::size_t order = 0;
#define SEISSOL_CONFIG_ORDER(Cfg) order = std::max(order, Cfg::ConvergenceOrder);
  SEISSOL_FOR_EACH_CONFIG(SEISSOL_CONFIG_ORDER)
#undef SEISSOL_CONFIG_ORDER
  return order;
}

/**
 * @brief One `T<Cfg>` for every configuration `Cfg` built into the executable.
 *
 * Holds what exists once per configuration, such as the global data of its kernels.
 */
template <template <typename> typename T>
class PerConfig {
  public:
  template <typename Cfg>
  [[nodiscard]] T<Cfg>& get() {
    return std::get<configIdOf<Cfg>()>(values_);
  }

  template <typename Cfg>
  [[nodiscard]] const T<Cfg>& get() const {
    return std::get<configIdOf<Cfg>()>(values_);
  }

  private:
  internal::PerConfigValues<T, ConfigVariant>::Type values_;
};

/**
 * @brief A `T<Cfg>` for one of the configurations `Cfg` built into the executable, at the index of
 * its id.
 *
 * Holds what belongs to an object of some configuration, such as the transformations of a fault
 * face.
 */
template <template <typename> typename T>
using ConfigVariantOf = internal::OfConfigVariant<T, ConfigVariant>::Type;

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_CONFIGDISPATCH_H_
