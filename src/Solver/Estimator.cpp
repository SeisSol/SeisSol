// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: David Schneller

#include "Estimator.h"

#include "Common/Executor.h"
#include "Kernels/Common.h"
#include "Numerical/Statistics.h"
#include "Proxy/Common.h"
#include "Proxy/Runner.h"

#include <utils/logger.h>

namespace seissol::solver {

auto miniSeisSol() -> double {
  // A device that has been idle raises its clocks within some hundred milliseconds under load; ten
  // steps (~20 ms on a B200) measured how fast it did that, not how fast it computes: on Horizon
  // (November 2026), some nodes came out 1.5 times as fast as the others, but were 3 % faster in
  // 1000 steps, and their ranks got 1.5 times the cells. So the kernels run for a while first.
  constexpr bool OnDevice = isDeviceOn();
  auto config = proxy::ProxyConfig{50000,
                                   OnDevice ? 100U : 10U,
                                   {seissol::proxy::Kernel::Local},
                                   false,
                                   OnDevice ? Executor::Device : Executor::Host};
  config.warmup = OnDevice ? 0.5 : 0.0;

  if (OnDevice) {
    logInfo() << "Running MiniSeisSol with" << config.cells << "cells and" << config.timesteps
              << "repetitions, after" << config.warmup << "s of warm-up.";
  } else {
    logInfo() << "Running MiniSeisSol with" << config.cells << "cells and" << config.timesteps
              << "repetitions.";
  }
  const auto proxyResult = seissol::proxy::runProxy(config);

  const auto summary = statistics::parallelSummary(proxyResult.time);
  logInfo() << "Runtime results:" << "min:" << summary.min << "max" << summary.max
            << "mean:" << summary.mean << "median:" << summary.median << "stddev:" << summary.std;

  return proxyResult.time;
}

auto hostDeviceSwitch() -> int {
  if constexpr (!isDeviceOn()) {
    return 0;
  }

  unsigned clusterSize = 1;
  bool found = false;
  logInfo() << "Running host-device switchpoint detection test";
  for (int i = 0; i < 20; ++i) {
    auto config = proxy::ProxyConfig{clusterSize,
                                     static_cast<unsigned int>(clusterSize < 100 ? 100 : 10),
                                     {seissol::proxy::Kernel::Local},
                                     false,
                                     Executor::Host};
    const auto resultHost = proxy::runProxy(config);
    config.executor = Executor::Device;
    const auto resultDevice = proxy::runProxy(config);

    if (resultHost.time > resultDevice.time) {
      clusterSize -= 1;
      found = true;
      break;
    }

    clusterSize *= 2;
  }

  if (!found) {
    clusterSize = 0;
  }

  const auto summary = statistics::parallelSummary(clusterSize);

  logInfo() << "Switchpoint summary:" << "min:" << summary.min << "max" << summary.max
            << "mean:" << summary.mean << "median:" << summary.median << "stddev:" << summary.std;

  return 0;
}

} // namespace seissol::solver
