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

/// The configurations the cells of a run compute in, and the number of its simulations.
struct RunConfigs {
  // the configuration the cells of the run compute in, unless their mesh group has its own
  ConfigId config{};
  // the mesh groups whose cells compute in a configuration of their own
  std::unordered_map<int, ConfigId> groupConfigs;
  // the number of simulations of the run; the fused simulations of the cells hold them, and as
  // many copies of the cells as needed
  std::size_t simulationCount{1};

  /// The configuration the cells of a mesh group compute in.
  [[nodiscard]] ConfigId configOfGroup(int group) const;
  /// The configuration a cell of the mesh group `group` computes in whose operator needs the
  /// variant `variant` (an OperatorVariant as a number, Element::variant): the companion of that
  /// variant of the configuration of the group (see variantConfig), at least the companion the
  /// group names, if it names one.
  [[nodiscard]] ConfigId configOfCell(int group, std::uint8_t variant) const;
  /// Every configuration the cells of the run may compute in: those of configs(), then the
  /// companions of them (see OperatorVariant) their cells may need, each once.
  [[nodiscard]] std::vector<ConfigId> configsWithCompanions() const;
  /// Every configuration cells of the run may compute in: `config` first, then those of the mesh
  /// groups in the order of their ids, each once.
  [[nodiscard]] std::vector<ConfigId> configs() const;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_COMMON_RUNCONFIGS_H_
