// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FrictionSolver.h"

#include "Config.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"

#include <cstddef>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::friction_law {

namespace {
/// The integrals from 0 to `end` of the polynomials that are 1 at one of the points `points` and 0
/// at the others.
std::vector<double> lagrangeIntegrals(const std::vector<double>& points, double end) {
  // exact: their degree is below the number of the points
  const auto [nodes, weights] =
      quadrature::shiftedGaussLegendre(static_cast<unsigned>(points.size()), 0, end);
  std::vector<double> integrals(points.size());
  for (std::size_t j = 0; j < points.size(); ++j) {
    for (std::size_t node = 0; node < nodes.size(); ++node) {
      double value = weights[node];
      for (std::size_t k = 0; k < points.size(); ++k) {
        if (k != j) {
          value *= (nodes[node] - points[k]) / (points[j] - points[k]);
        }
      }
      integrals[j] += value;
    }
  }
  return integrals;
}
} // namespace

template <typename Cfg>
FrictionSolver::FrictionTime FrictionSolver::computeDeltaT(const std::vector<double>& timePoints) {
  std::vector<double> deltaT(misc::TimeSteps<Cfg>);

  if (timePoints.size() != deltaT.size()) {
    logError() << "Internal time point count mismatch. Given vs. expected:" << timePoints.size()
               << deltaT.size();
  }

  deltaT[0] = timePoints[0]; // - 0
  for (std::size_t timeIndex = 1; timeIndex < misc::TimeSteps<Cfg>; ++timeIndex) {
    deltaT[timeIndex] = timePoints[timeIndex] - timePoints[timeIndex - 1];
  }

  // add the segment [lastPoint, timestep] to the last point
  deltaT.back() += timePoints[0];

  std::vector<double> slipTimes = timePoints;
  slipTimes.push_back(timePoints.back() + timePoints[0]);

  std::vector<double> slipIntegrals;
  slipIntegrals.reserve(slipTimes.size() * timePoints.size());
  for (const double time : slipTimes) {
    const auto integrals = lagrangeIntegrals(timePoints, time);
    slipIntegrals.insert(slipIntegrals.end(), integrals.begin(), integrals.end());
  }

  return {.deltaT = std::move(deltaT),
          .slipTimes = std::move(slipTimes),
          .slipIntegrals = std::move(slipIntegrals)};
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template FrictionSolver::FrictionTime FrictionSolver::computeDeltaT<Cfg>(                        \
      const std::vector<double>& timePoints);                                                      \
  template class FrictionSolverImpl<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::friction_law
