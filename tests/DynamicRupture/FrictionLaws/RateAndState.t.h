// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Precision.h"
#include "TestHelper.h"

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
  ImpedancesAndEta impAndEta{};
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

} // namespace seissol::unit_test
