// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: David Schneller

#ifndef SEISSOL_SRC_SIMULATION_ESTIMATOR_H_
#define SEISSOL_SRC_SIMULATION_ESTIMATOR_H_

#include "Core/Common/ConfigRegistry.h"
#include "Simulation/Bench/Proxy.h"

#include <vector>

namespace seissol::solver {

/// The time the local kernel of `config` takes on this rank for a fixed amount of work.
auto miniSeisSol(ConfigId config) -> double;

/// How the work of a cell depends on its configuration: the cost of a cell of each configuration in
/// `configs` relative to a cell of `reference`, indexed by the id of the configuration; 1 for the
/// configurations built that are not in `configs`.
///
/// With `measure`, every rank times the time, local and neighbor kernels of each configuration with
/// the proxy, and all ranks take the median of the ratios over the ranks; collective then.
/// Otherwise, the ratios are those of the hardware FLOPs the kernels count, weighted with the size
/// of a real; that sees nothing of the machine.
auto configCostFactors(const std::vector<ConfigId>& configs, ConfigId reference, bool measure)
    -> std::vector<double>;

/// What a face of dynamic rupture costs each of the two cells at it, relative to a cell of
/// `reference`, for each configuration in `configs` whose material has dynamic rupture, indexed by
/// the id of the configuration; 0 for the others built. Each cell carries half of the work of the
/// faces of a cluster with the friction law `frictionLaw` (the loop of the fault faces, the
/// friction law included) and what the face adds to its own correction.
///
/// With `measure`, every rank times these loops with the proxy, on as many faces as a large cluster
/// has (so that the fixed costs of a loop do not count), and all ranks take the median of the
/// ratios over the ranks; collective then. It also reports what a loop of a few faces costs, the
/// fixed cost of a step of a small cluster of faces, which no weight per face can carry. Otherwise,
/// the ratios are those of the hardware FLOPs the kernels count, weighted with the size of a real;
/// they leave out the friction law. Empty if the proxy has no benchmark of the friction law.
auto ruptureFaceCostFactors(const std::vector<ConfigId>& configs,
                            ConfigId reference,
                            const proxy::FrictionLaw& frictionLaw,
                            bool measure) -> std::vector<double>;

/// What a weight-adjusted cell of each configuration in `configs` adds to the work of a cell of it
/// whose faces are all regular, in proportion to that work, as the clusters count the work (see
/// WeightAdjustable), indexed by the id of the configuration; 0 for the configurations that adjust
/// no cell and for the ones built that are not in `configs`.
auto weightAdjustedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double>;

/// The same for what a curved cell adds besides (see Curvilinear): its volume term in the split
/// form; a curved cell is weight-adjusted as well.
auto curvedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double>;

auto hostDeviceSwitch() -> int;

} // namespace seissol::solver

#endif // SEISSOL_SRC_SIMULATION_ESTIMATOR_H_
