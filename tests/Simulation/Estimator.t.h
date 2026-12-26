// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Kernels/Common.h"
#include "Simulation/Bench/Proxy.h"
#include "Simulation/Estimator.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/LocalIntegrationRecorder.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <variant>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::unit_test {

TEST_CASE("Cost factors of the configurations from their FLOPs" * doctest::test_suite("solver")) {
#ifdef ACL_DEVICE
  // the proxy runs on the device, as in a run
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
#endif

  const auto count = builtConfigCount();
  std::vector<ConfigId> configs(count);
  std::iota(configs.begin(), configs.end(), ConfigId{0});
  const auto last = static_cast<ConfigId>(count - 1);

  // every configuration of the run gets its factor; the reference costs 1
  const auto factors = solver::configCostFactors(configs, 0, false);
  REQUIRE(factors.size() == count);
  CHECK(factors[0] == 1.0);
  for (std::size_t config = 0; config < count; ++config) {
    CAPTURE(config);
    CHECK(std::isfinite(factors[config]));
    CHECK(factors[config] > 0.0);
  }

  // the factors only depend on the reference through its cost
  const auto factorsOfLast = solver::configCostFactors(configs, last, false);
  CHECK(factorsOfLast[last] == 1.0);
  for (std::size_t config = 0; config < count; ++config) {
    CAPTURE(config);
    CHECK(factorsOfLast[config] * factors[last] == doctest::Approx(factors[config]));
  }

  // the configurations that are not in the run cost as much as the reference
  CHECK(solver::configCostFactors({last}, last, false) == std::vector<double>(count, 1.0));

#ifdef ACL_DEVICE
  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
#endif
}

TEST_CASE("The runs of the proxy within a part of the memory of the device" *
          doctest::test_suite("solver")) {
#ifdef ACL_DEVICE
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
#endif

  for (ConfigId config = 0; config < builtConfigCount(); ++config) {
    CAPTURE(config);
    // more cells than any device holds
    constexpr std::uint64_t Cells = std::uint64_t{1} << 40;
    const proxy::ProxyConfig proxyConfig{.cells = Cells,
                                         .kernels = {proxy::Kernel::All},
                                         .mode = proxy::Mode::Cluster,
                                         .verbose = false,
                                         .config = config,
                                         .layer = {}};
    // all cells where they fit, or where the loops run on the host
    CHECK(proxy::cellsWithinDeviceMemory(proxyConfig, 1e12) == Cells);
    const auto cells = proxy::cellsWithinDeviceMemory(proxyConfig, 0.5);
#ifdef ACL_DEVICE
    CHECK(cells < Cells);
    // as many as the data of a cell allow: a few KiB at least, some MiB at most
    const auto memory = 0.5 * static_cast<double>(device.api().getMaxAvailableMem());
    CHECK(memory / static_cast<double>(cells) > 1024.0);
    CHECK(memory / static_cast<double>(cells) < 16.0 * 1024.0 * 1024.0);
    // in proportion to the part of the memory, and one cell at least
    const auto fewer = proxy::cellsWithinDeviceMemory(proxyConfig, 0.125);
    CHECK(static_cast<double>(cells) / static_cast<double>(fewer) ==
          doctest::Approx(4.0).epsilon(0.01));
    CHECK(proxy::cellsWithinDeviceMemory(proxyConfig, 0.0) == 1);
#else
    CHECK(cells == Cells);
#endif
  }

#ifdef ACL_DEVICE
  device.api().finalize();
#endif
}

/*

// disabled for now, due to time constraints

// ---------------------------------------------------------------------------
// Mini SeisSol
// ---------------------------------------------------------------------------

TEST_CASE("Run mini SeisSol" * doctest::test_suite("solver")) {
  // only check if it runs in a reasonable time (cf. SeisSol proxy)
  const auto time = seissol::solver::miniSeisSol(defaultConfig());

  // let it take less than 10000 s
  CHECK(time < 10000);
}

*/

TEST_CASE("Cost factors of the faces of dynamic rupture from their FLOPs" *
          doctest::test_suite("solver")) {
#ifdef ACL_DEVICE
  // the proxy runs on the device, as in a run
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
#endif

  const auto count = builtConfigCount();
  std::vector<ConfigId> configs(count);
  std::iota(configs.begin(), configs.end(), ConfigId{0});

  // a law the proxy has a benchmark of: a face costs something at the cells of the materials with
  // dynamic rupture, and nothing at the others
  const auto factors =
      solver::ruptureFaceCostFactors(configs, 0, proxy::FrictionLaw{.type = 16}, false);
  REQUIRE(factors.size() == count);
  for (std::size_t config = 0; config < count; ++config) {
    CAPTURE(config);
    const bool rupture = dispatchConfig(static_cast<ConfigId>(config), [](auto cfg) {
      using Cfg = decltype(cfg);
      return model::MaterialOf<Cfg>::SupportsDR;
    });
    CHECK(std::isfinite(factors[config]));
    if (rupture) {
      CHECK(factors[config] > 0.0);
    } else {
      CHECK(factors[config] == 0.0);
    }
  }

  // one it has none of: the parameter weighs a face
  CHECK(solver::ruptureFaceCostFactors(configs, 0, proxy::FrictionLaw{.type = 2}, false).empty());

#ifdef ACL_DEVICE
  device.api().finalize();
#endif
}

TEST_CASE("The cost of a layer between and beyond the measured sizes" *
          doctest::test_suite("solver")) {
  // in microseconds (doctest::Approx compares small numbers with a margin of about 1e-5 otherwise)
  const auto us = [](double seconds) { return seconds * 1e6; };

  // a fixed part of 100 us up to 64 cells, then 1 us per further cell
  const solver::LayerCost cost({{32, 100e-6}, {64, 100e-6}, {128, 164e-6}, {256, 292e-6}});

  CHECK(cost(0) == 0.0);
  // in between, linearly; below the smallest and beyond the largest size, along the first and the
  // last stretch
  CHECK(us(cost(1)) == doctest::Approx(100));
  CHECK(us(cost(96)) == doctest::Approx(132));
  CHECK(us(cost(200)) == doctest::Approx(236));
  CHECK(us(cost(512)) == doctest::Approx(548));

  // a layer of 16 and 48 cells saves the fixed part of the second layer
  CHECK(us(cost.combinedSaving(16, 48)) == doctest::Approx(100));
  // and of 100 and 100 cells, less: 2 x 136 us against 236 us
  CHECK(us(cost.combinedSaving(100, 100)) == doctest::Approx(36));
  CHECK(cost.combinedSaving(0, 48) == 0.0);
  // 192 us for 224 cells more; of the 100 us, the 32 cells themselves take 27.4 us
  CHECK(cost.fixedCells() == doctest::Approx(100 / (192.0 / 224) - 32));

  // noise does not make a larger layer cheaper
  const solver::LayerCost noisy({{32, 100e-6}, {64, 90e-6}, {128, 200e-6}});
  CHECK(us(noisy.points()[1].second) == doctest::Approx(100));
  CHECK(us(noisy(48)) == doctest::Approx(100));

  // hardly a fixed part (as on CPUs): below the smallest size, less than with it, but not below 0
  const solver::LayerCost proportional({{8, 10e-6}, {16, 18e-6}, {32, 34e-6}});
  CHECK(us(proportional(4)) == doctest::Approx(6));
  CHECK(us(proportional.combinedSaving(4, 12)) == doctest::Approx(2));
  CHECK(proportional.fixedCells() == doctest::Approx(2));
  const solver::LayerCost steep({{8, 2e-6}, {16, 18e-6}});
  CHECK(steep(1) == 0.0);
  CHECK(steep.fixedCells() == 0.0);
}

TEST_CASE("From how many cells on the predictor keeps the time derivatives nobody reads" *
          doctest::test_suite("solver")) {
  // a cell saves 10 ns, a launch takes 8 us: the cells have to save four times that
  CHECK(static_cast<double>(solver::keepingThreshold(30e-9, 20e-9, 8e-6)) ==
        doctest::Approx(3200).epsilon(1e-3));
  // the less a cell saves, the more cells it takes
  CHECK(solver::keepingThreshold(30e-9, 25e-9, 8e-6) >
        solver::keepingThreshold(30e-9, 20e-9, 8e-6));

  // a kernel that is slower, as fast, or faster only within the noise
  CHECK(solver::keepingThreshold(20e-9, 23e-9, 8e-6) == recording::NeverKeepDerivatives);
  CHECK(solver::keepingThreshold(20e-9, 20e-9, 8e-6) == recording::NeverKeepDerivatives);
  CHECK(solver::keepingThreshold(20e-9, 19.8e-9, 8e-6) == recording::NeverKeepDerivatives);
}

} // namespace seissol::unit_test
