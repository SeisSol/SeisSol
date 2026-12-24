// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/FrictionLaws/RateAndStateCommon.h"
#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Precision.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace seissol::unit_test {

/// Fast velocity weakening on one face, with the fields that the solve for the slip rate reads.
class FastLawOnOneFace
    : public dr::friction_law::cpu::FastVelocityWeakeningLaw<dr::friction_law::cpu::NoTP> {
  public:
  explicit FastLawOnOneFace(initializer::parameters::DRParameters* parameters)
      : dr::friction_law::cpu::FastVelocityWeakeningLaw<dr::friction_law::cpu::NoTP>(parameters) {
    this->a_ = &a;
    this->mu_ = &mu;
    this->slipRateMagnitude_ = &slipRate;
    this->impAndEta_ = &impAndEta;
  }

  alignas(Alignment) real a[dr::misc::NumPaddedPoints]{};
  alignas(Alignment) real mu[dr::misc::NumPaddedPoints]{};
  alignas(Alignment) real slipRate[dr::misc::NumPaddedPoints]{};
  dr::ImpedancesAndEta impAndEta{};
};

TEST_CASE("Rate and state solves for a slip rate and its friction coefficient") {
  constexpr auto Points = dr::misc::NumPaddedPoints;

  // A locked fault under 45 MPa of normal stress. In single precision, the rounding error of the
  // shear stress is worth more slip rate than the solve tolerates, so that it does not converge.
  initializer::parameters::DRParameters parameters{};
  parameters.rsSr0 = 1e-6;
  FastLawOnOneFace law(&parameters);
  law.impAndEta.etaS = 4.6e6;
  law.impAndEta.invEtaS = 1 / 4.6e6;

  std::array<real, Points> state{};
  std::array<real, Points> normalStress{};
  std::array<real, Points> shearStress{};
  for (std::uint32_t i = 0; i < Points; ++i) {
    law.a[i] = 0.01;
    law.slipRate[i] = 1e-16;
    normalStress[i] = -45e6;
    shearStress[i] = 18.45e6 + 1e4 * i;
    // the state in which the fault holds 18.45 MPa at the first guess of the slip rate
    state[i] = 0.01 * (std::log(2e-6 / 1e-16 / 2) + 0.41 / 0.01);
    // no value that a solve may leave behind
    law.mu[i] = std::numeric_limits<real>::quiet_NaN();
  }

  std::array<real, Points> slipRate{};
  law.invertSlipRateIterative(0, state, normalStress, shearStress, slipRate);

  constexpr double Epsilon = std::numeric_limits<real>::epsilon();
  const auto details = law.getMuDetails(0, state);
  for (std::uint32_t i = 0; i < Points; ++i) {
    CHECK(slipRate[i] > 0.99e-16);
    CHECK(law.mu[i] == AbsApprox(law.updateMu(i, slipRate[i], details)).epsilon(10 * Epsilon));
    // the friction holds the shear stress, less what the slip radiates; the tolerance of the solve
    // is 1e-8 m/s
    const double residual = -static_cast<double>(law.mu[i]) * normalStress[i] - shearStress[i] +
                            law.impAndEta.etaS * slipRate[i];
    CHECK(residual ==
          AbsApprox(0).epsilon(law.impAndEta.etaS * 1.0e-8 + 100 * Epsilon * shearStress[i]));
  }
}

TEST_CASE("Rate and state finds the slip rate from the lower limit of slip rates") {
  constexpr auto Points = dr::misc::NumPaddedPoints;

  // The fault of above. The stress of a wave can lower its slip rate by many orders of magnitude
  // in a step, and the solve cuts a guess below zero to the lower limit. As the stress returns, so
  // does the slip rate.
  initializer::parameters::DRParameters parameters{};
  parameters.rsSr0 = 1e-6;
  FastLawOnOneFace law(&parameters);
  law.impAndEta.etaS = 4.6e6;
  law.impAndEta.invEtaS = 1 / 4.6e6;

  std::array<real, Points> state{};
  std::array<real, Points> normalStress{};
  std::array<real, Points> shearStress{};
  for (std::uint32_t i = 0; i < Points; ++i) {
    law.a[i] = 0.01;
    // from the limit, and from a rate that a step cuts to it
    law.slipRate[i] = i % 2 == 0 ? dr::friction_law::rs::almostZero() : 3;
    normalStress[i] = -45e6;
    shearStress[i] = 10e6 + 10e6 * i / Points;
    state[i] = 0.01 * (std::log(2e-6 / 1e-16 / 2) + 0.41 / 0.01);
  }

  std::array<real, Points> slipRate{};
  law.invertSlipRateIterative(0, state, normalStress, shearStress, slipRate);

  for (std::uint32_t i = 0; i < Points; ++i) {
    // 2 V_0 sinh(tau / (a sigma)) exp(-psi / a), the slip rate without what the slip radiates
    const double logExact = std::log(1e-6) + static_cast<double>(shearStress[i]) / 0.45e6 -
                            static_cast<double>(state[i]) / law.a[i];
    CAPTURE(i);
    CHECK(std::log(static_cast<double>(slipRate[i])) == AbsApprox(logExact).epsilon(1e-3));
  }
}

TEST_CASE("The friction coefficient keeps its value and derivative at all slip rates") {
  // asinh(x exp(c)) and exp(c) / sqrt(1 + (x exp(c))^2), for x = V / (2 V_0) from the lower limit
  // of the slip rate to 100 m/s, and c = psi / a up to a well locked fault
  constexpr double Epsilon = std::numeric_limits<real>::epsilon();
  const double lowest = std::log(static_cast<double>(dr::friction_law::rs::almostZero()));
  for (int i = 0; i <= 200; ++i) {
    const auto x = static_cast<real>(std::exp(lowest + (std::log(1e2) - lowest) * i / 200) / 2e-6);
    for (int j = -20; j <= 80; ++j) {
      const auto c = static_cast<real>(j + 0.3);
      const auto cExp = dr::friction_law::rs::computeCExp(c);

      const double z = static_cast<double>(x) * std::exp(static_cast<double>(c));
      const double derivative = std::exp(static_cast<double>(c)) / std::sqrt(1 + z * z);
      CAPTURE(x);
      CAPTURE(c);
      CHECK(dr::friction_law::rs::arsinhexp(x, c, cExp) ==
            AbsApprox(std::asinh(z)).epsilon(100 * Epsilon * std::max(1.0, std::abs(j + 0.3))));
      CHECK(dr::friction_law::rs::arsinhexpDerivative(x, c, cExp) / derivative ==
            AbsApprox(1).epsilon(100 * Epsilon));
    }
  }
}

} // namespace seissol::unit_test
