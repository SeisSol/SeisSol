// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_RUNCONFIGS_H_
#define SEISSOL_SRC_CORE_COMMON_RUNCONFIGS_H_

#include "Core/Common/ConfigRegistry.h"

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace seissol::initializer::parameters {

/// Where the cells of a run compute in a lower order than the configuration of their mesh group
/// has.
struct LowerOrders {
  // none: every cell computes in the order of its mesh group
  std::vector<std::size_t> orders;
  // where positive, a cell takes the lowest of the orders that resolves the waves of this frequency
  // (in Hz) in it, unless it is at a fault, or closer to one than `faultWavelengths` of these waves
  // (see chooseLowerOrders)
  double frequency{0};
  double faultWavelengths{1.5};
  // where positive, a cell whose time step would be shorter than this one (in seconds) takes the
  // highest of the orders in which it is not, or the lowest one (see lowerOrdersForTimestep)
  double timestep{0};
};

/// The configurations the cells of a run compute in, and the number of its simulations.
struct RunConfigs {
  // the configuration the cells of the run compute in, unless their mesh group has its own
  ConfigId config{};
  // the mesh groups whose cells compute in a configuration of their own
  std::unordered_map<int, ConfigId> groupConfigs;
  // the number of simulations of the run; the fused simulations of the cells hold them, and as
  // many copies of the cells as needed
  std::size_t simulationCount{1};
  // the lower orders that the cells may compute in, and where they do
  LowerOrders lowerOrders;

  /// The configuration the cells of a mesh group compute in.
  [[nodiscard]] ConfigId configOfGroup(int group) const;
  /// The configuration a cell of the mesh group `group` computes in whose operator needs the
  /// variant `variant` (an OperatorVariant as a number, Element::variant): the companion of that
  /// variant of the configuration of the group (see variantConfig), at least the companion the
  /// group names, if it names one. With `lowerOrder` above zero, that order takes the place of the
  /// one of the group (Element::lowerOrder).
  [[nodiscard]] ConfigId
      configOfCell(int group, std::uint8_t variant, std::uint8_t lowerOrder = 0) const;
  /// The configurations that a cell may compute in instead of the configuration `id` of its mesh
  /// group: those that differ from it in nothing but one of the lowerOrders, and that have every
  /// companion it has, the lowest order first.
  [[nodiscard]] std::vector<ConfigId> lowerConfigs(ConfigId id) const;
  /// Every configuration the cells of the run may compute in: those of configs(), then the
  /// companions of them (see OperatorVariant) their cells may need, each once.
  [[nodiscard]] std::vector<ConfigId> configsWithCompanions() const;
  /// Every configuration cells of the run may compute in: `config` first, then those of the mesh
  /// groups in the order of their ids, then the lower ones of all of these (see lowerConfigs) in
  /// the same order, each once.
  [[nodiscard]] std::vector<ConfigId> configs() const;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_COMMON_RUNCONFIGS_H_
