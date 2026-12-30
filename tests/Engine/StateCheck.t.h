// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_ENGINE_STATECHECK_T_H_
#define SEISSOL_TESTS_ENGINE_STATECHECK_T_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Engine.t.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/StateCheck.h"
#include "WavePropagation/Setup/BoxSimulation.h"
#include "WavePropagation/Solver/Storage.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <mpi.h>
#include <string>
#include <utils/env.h>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The check of the waves finds infinite values and NaNs, and says where they are" *
          doctest::test_suite("engine")) {
  enginetest::setUpDevice();
  RunContext run(utils::Env("SEISSOL_"));
  const auto config = defaultConfig();
  solver::BoxSimulation simulation(run, config, solver::BoxSimulationSpec{.cubes = {3, 3, 3}});
  simulation.setConstantState(enginetest::State);
  auto& cells = simulation.engine().ltsStorage();

  dispatchConfig(config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    constexpr std::size_t Size = tensor::Q<Cfg>::size();

    // One simulation less than the cells hold, if they hold several. What belongs to none of the
    // run, as what fills up the vectors, does not count.
    const std::size_t simulationCount = Cfg::NumSimulations > 1 ? Cfg::NumSimulations - 1 : 1;
    std::vector<real> counts(Size);
    init::Q<Cfg>::view::create(counts.data()).forall([&](const auto* entry, auto& value) {
      value = Cfg::NumSimulations == 1 || entry[0] < simulationCount ? 1 : 0;
    });

    // the first cell of this rank
    real* dofs = nullptr;
    std::size_t globalId = 0;
    for (auto& layer : cells.leaves(Ghost)) {
      if (dofs == nullptr && layer.size() > 0) {
        dofs = layer.template var<LTS::Dofs>(Cfg())[0];
        globalId = layer.template var<LTS::SecondaryInformation>()[0].globalId;
      }
    }
    REQUIRE(dofs != nullptr);
    const bool last = Mpi::mpi.rank() == Mpi::mpi.size() - 1;
    const auto lastId = Mpi::mpi.allreduce(last ? globalId : 0, MPI_MAX);

    writer::StateCheck check(cells, simulation.mesh(), simulationCount);
    CHECK_FALSE(check.check(0.25, true).has_value());

    // in a single number of one cell, which the last rank has; all ranks find it
    for (std::size_t i = 0; i < Size; ++i) {
      CAPTURE(i);
      const auto before = dofs[i];
      if (last) {
        dofs[i] = i % 2 == 0 ? std::numeric_limits<real>::quiet_NaN()
                             : -std::numeric_limits<real>::infinity();
      }
      const auto found = check.check(0.25, true);
      CHECK(found.has_value() == (counts[i] != 0));
      dofs[i] = before;
    }

    const auto before = dofs[0];
    const auto broken = std::numeric_limits<real>::infinity();
    const auto contains = [](const std::string& text, const std::string& part) {
      return text.find(part) != std::string::npos;
    };

    dofs[0] = last ? broken : before;
    // the host does not have the unknowns of this very rank: then nothing is known of them
    CHECK_FALSE(check.check(0.5, !last).has_value());
    const auto one = check.check(0.75, true);
    REQUIRE(one.has_value());
    CAPTURE(one.value());
    CHECK(contains(one.value(), "in the wave field at time 0.75 s: in 1 of 162 cells"));
    CHECK(contains(one.value(), "lies the cell " + std::to_string(lastId) + " of the mesh"));
    CHECK(contains(one.value(), "At time 0.25 s, all values were finite."));
    CHECK(contains(one.value(), "in the simulations 0.") == (simulationCount > 1));

    // one cell on each rank
    dofs[0] = broken;
    const auto each = check.check(0.75, true);
    REQUIRE(each.has_value());
    CAPTURE(each.value());
    CHECK(contains(each.value(), "in " + std::to_string(Mpi::mpi.size()) + " of 162 cells"));

    // in double precision, values that are about to be infinite count, too
    dofs[0] = std::numeric_limits<real>::max();
    CHECK(check.check(0.75, true).has_value() == (sizeof(real) == 8));
    dofs[0] = -std::sqrt(std::numeric_limits<real>::max()) / 2;
    CHECK(check.check(0.75, true).has_value() == (sizeof(real) == 8));
    dofs[0] = sizeof(real) == 8 ? 1e99 : 1e37;
    CHECK_FALSE(check.check(0.75, true).has_value());
    dofs[0] = before;
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_ENGINE_STATECHECK_T_H_
