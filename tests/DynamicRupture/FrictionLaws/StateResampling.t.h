// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_STATERESAMPLING_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_STATERESAMPLING_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/LinearSlipWeakening.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Typedefs.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace seissol::unit_test {

namespace resampletest {

namespace cpu = seissol::dr::friction_law::cpu;
namespace misc = seissol::dr::misc;
using initializer::parameters::DRParameters;
using initializer::parameters::StateResampling;

template <typename Cfg>
constexpr std::size_t NumPoints = misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;

template <typename Cfg>
constexpr Real<Cfg> Epsilon = 1e3 * std::numeric_limits<Real<Cfg>>::epsilon();

template <typename Cfg>
using Points = std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>;

template <typename Cfg>
seissol::dr::FrictionLawParameters<Real<Cfg>> lawParameters(StateResampling resampling) {
  DRParameters parameters{};
  parameters.stateResampling = resampling;
  return seissol::dr::FrictionLawParameters<Real<Cfg>>(parameters);
}

/// A face that slips at the first half of its points, and rests at the others; each of the fused
/// simulations at a rate of its own.
template <typename Cfg>
Points<Cfg> partlySlipping() {
  Points<Cfg> values{};
  for (std::size_t point = 0; point < misc::NumBoundaryGaussPoints<Cfg> / 2; ++point) {
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      values[point * Cfg::NumSimulations + sim] = static_cast<Real<Cfg>>(sim + 1);
    }
  }
  return values;
}

/// What linear slip weakening adds to the slip for a slip rate.
template <typename Cfg>
Points<Cfg> resampledSlipRate(StateResampling resampling, const Points<Cfg>& slipRate) {
  auto global = seissol::Pool<Cfg>::host();
  cpu::NoSpecialization<Cfg> law(lawParameters<Cfg>(resampling));
  law.allocateAuxiliaryMemory(&global);

  alignas(Alignment) Real<Cfg> input[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) Real<Cfg> output[misc::NumPaddedPoints<Cfg>]{};
  std::copy(slipRate.begin(), slipRate.end(), std::begin(input));
  law.resampleSlipRate(output, input);

  Points<Cfg> result{};
  std::copy(std::begin(output), std::end(output), result.begin());
  return result;
}

/// Fast velocity weakening, with its state variable in reach.
template <typename Cfg>
class FastVelocityWeakening : public cpu::FastVelocityWeakeningLaw<Cfg, cpu::NoTP<Cfg>> {
  public:
  using cpu::FastVelocityWeakeningLaw<Cfg, cpu::NoTP<Cfg>>::FastVelocityWeakeningLaw;

  void setStateVariable(Real<Cfg> (*stateVariable)[misc::NumPaddedPoints<Cfg>]) {
    this->stateVariable_ = stateVariable;
  }
};

/// The state variable of fast velocity weakening after a step that takes it from one value to
/// another.
template <typename Cfg>
Points<Cfg> resampledState(StateResampling resampling,
                           const Points<Cfg>& before,
                           const Points<Cfg>& after) {
  auto global = seissol::Pool<Cfg>::host();
  FastVelocityWeakening<Cfg> law(lawParameters<Cfg>(resampling));
  law.allocateAuxiliaryMemory(&global);

  alignas(Alignment) Real<Cfg> state[1][misc::NumPaddedPoints<Cfg>]{};
  std::copy(before.begin(), before.end(), std::begin(state[0]));
  law.setStateVariable(state);
  law.resampleStateVar(after, 0);

  Points<Cfg> result{};
  std::copy(std::begin(state[0]), std::end(state[0]), result.begin());
  return result;
}

} // namespace resampletest

TEST_CASE("Friction laws resample their state by default" * doctest::test_suite("dynamicrupture")) {
  using namespace resampletest;
  CHECK(seissol::dr::FrictionLawParameters<double>().resampleState);
  CHECK(seissol::dr::FrictionLawParameters<double>(DRParameters{}).resampleState);

  DRParameters parameters{};
  parameters.stateResampling = StateResampling::None;
  CHECK_FALSE(seissol::dr::FrictionLawParameters<double>(parameters).resampleState);
}

TEST_CASE_TEMPLATE_DEFINE("Resampling of the state increment" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StateResamplingTest) {
  using namespace resampletest;
  using real = Real<Cfg>;
  constexpr auto Eps = Epsilon<Cfg>;

  const auto slipRate = partlySlipping<Cfg>();

  SUBCASE("Full: a projection which keeps constants") {
    const auto once = resampledSlipRate<Cfg>(StateResampling::Full, slipRate);
    const auto twice = resampledSlipRate<Cfg>(StateResampling::Full, once);

    Points<Cfg> uniform{};
    std::fill_n(uniform.begin(), NumPoints<Cfg>, static_cast<real>(3));
    const auto uniformOnce = resampledSlipRate<Cfg>(StateResampling::Full, uniform);

    for (std::size_t i = 0; i < NumPoints<Cfg>; ++i) {
      CAPTURE(i);
      CHECK(twice[i] == AbsApprox(once[i]).epsilon(Eps).delta(Eps));
      CHECK(uniformOnce[i] == AbsApprox(static_cast<real>(3)).epsilon(Eps));
    }
  }

  SUBCASE("Full: points at rest take a share of the slip of the others") {
    const auto once = resampledSlipRate<Cfg>(StateResampling::Full, slipRate);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      real largest = 0;
      for (std::size_t i = sim; i < NumPoints<Cfg>; i += Cfg::NumSimulations) {
        if (slipRate[i] == 0) {
          largest = std::max(largest, std::abs(once[i]));
        }
      }
      CAPTURE(sim);
      CHECK(largest > static_cast<real>(0.05) * static_cast<real>(sim + 1));
    }
  }

  SUBCASE("None: each point keeps its own slip") {
    const auto once = resampledSlipRate<Cfg>(StateResampling::None, slipRate);
    for (std::size_t i = 0; i < NumPoints<Cfg>; ++i) {
      CAPTURE(i);
      CHECK(once[i] == slipRate[i]);
    }
  }

  SUBCASE("The state variable of fast velocity weakening") {
    Points<Cfg> before{};
    Points<Cfg> after{};
    for (std::size_t i = 0; i < NumPoints<Cfg>; ++i) {
      before[i] = static_cast<real>(0.4);
      after[i] = static_cast<real>(0.4) - static_cast<real>(0.1) * slipRate[i];
    }
    const auto none = resampledState<Cfg>(StateResampling::None, before, after);
    const auto full = resampledState<Cfg>(StateResampling::Full, before, after);
    const auto share = resampledSlipRate<Cfg>(StateResampling::Full, slipRate);
    for (std::size_t i = 0; i < NumPoints<Cfg>; ++i) {
      CAPTURE(i);
      CHECK(none[i] == after[i]);
      CHECK(full[i] ==
            AbsApprox(static_cast<real>(0.4) - static_cast<real>(0.1) * share[i]).epsilon(Eps));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(StateResamplingTest, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_STATERESAMPLING_T_H_
