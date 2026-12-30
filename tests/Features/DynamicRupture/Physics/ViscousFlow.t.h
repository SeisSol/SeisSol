// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/ViscousFlow.h"

#include <cmath>
#include <limits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("The flow stress of a shear zone is a power of the slip rate" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::viscous_flow::Flow;
  // (the exponent of the numbers multiplies the rounding of a logarithm)
  const auto tolerance = 200 * static_cast<double>(std::numeric_limits<RealT>::epsilon());
  constexpr double Stress = 3e7;
  constexpr double Reference = 0.5;
  for (const double exponent : {1.0, 3.0, 8.0}) {
    CAPTURE(exponent);
    const Flow<RealT> flow{.stress = static_cast<RealT>(Stress),
                           .inverseExponent = static_cast<RealT>(1 / exponent),
                           .logReferenceSlipRate = static_cast<RealT>(std::log(Reference))};
    for (const double slipRate : {1e-16, 1e-4, 0.5, 20.0}) {
      CAPTURE(slipRate);
      CHECK(static_cast<double>(flow.strengthAt(static_cast<RealT>(slipRate))) ==
            doctest::Approx(Stress * std::pow(slipRate / Reference, 1 / exponent))
                .epsilon(tolerance)
                .scale(0));
    }
  }

  // no slip rate lifts the stress of a shear zone with an infinite exponent, and none makes a
  // shear zone flow that takes an infinite stress for it
  const Flow<RealT> plastic{.stress = static_cast<RealT>(Stress)};
  const Flow<RealT> none{.stress = std::numeric_limits<RealT>::infinity(),
                         .inverseExponent = static_cast<RealT>(1.0)};
  for (const RealT slipRate : {std::numeric_limits<RealT>::min(), static_cast<RealT>(7.0)}) {
    CAPTURE(slipRate);
    CHECK(plastic.strengthAt(slipRate) == static_cast<RealT>(Stress));
    CHECK(none.strengthAt(slipRate) == std::numeric_limits<RealT>::infinity());
  }
}

TEST_CASE_TEMPLATE("The flow of a shear zone limits its strength" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::viscous_flow::Flow;
  const auto tolerance = 20 * static_cast<double>(std::numeric_limits<RealT>::epsilon());
  constexpr double Stress = 3e7;
  constexpr RealT SlipRate = 1.0;
  const Flow<RealT> flow{.stress = static_cast<RealT>(Stress),
                         .inverseExponent = static_cast<RealT>(0.25)};

  SUBCASE("The strength goes over from the one of the friction to the one of the flow") {
    for (const double ratio : {1e-12, 1e-5, 1e-2, 0.3, 1.0, 4.0, 40.0, 1e6, 1e20}) {
      CAPTURE(ratio);
      const auto share = flow.share(SlipRate, static_cast<RealT>(ratio * Stress));
      CHECK(static_cast<double>(share.strength) ==
            doctest::Approx(std::tanh(ratio) / ratio).epsilon(tolerance).scale(0));
      const double decay = std::exp(-2 * ratio);
      CHECK(static_cast<double>(share.slope) ==
            doctest::Approx(4 * decay / ((1 + decay) * (1 + decay))).epsilon(tolerance));
    }
    // there is always a share, with which the normal stress is divided
    const auto flowing = flow.share(std::numeric_limits<RealT>::min(), static_cast<RealT>(1e9));
    CHECK(flowing.strength > 0);
    CHECK(flowing.slope == 0);
  }

  SUBCASE("A fault without a strength or without a flow stays as it is") {
    const Flow<RealT> none{.stress = std::numeric_limits<RealT>::infinity(),
                           .inverseExponent = static_cast<RealT>(1.0)};
    for (const auto share : {flow.share(SlipRate, 0),
                             none.share(SlipRate, 0),
                             none.share(SlipRate, static_cast<RealT>(8e7)),
                             none.share(std::numeric_limits<RealT>::min(), RealT{8e7})}) {
      CHECK(share.strength == 1);
      CHECK(share.slope == 1);
    }
    CHECK(none.friction(SlipRate, static_cast<RealT>(0.6), static_cast<RealT>(1.2e8)) ==
          static_cast<RealT>(0.6));
  }

  SUBCASE("The friction that the fault starts with") {
    const double flowing = Stress;
    // friction and flow carry the traction together
    for (const double traction : {0.0, 1e3, 1e7, 2.2e7}) {
      CAPTURE(traction);
      const auto friction = flow.initialStrength(
          SlipRate, static_cast<RealT>(traction), static_cast<RealT>(0.9 * flowing));
      CHECK(static_cast<double>(friction * flow.share(SlipRate, friction).strength) ==
            doctest::Approx(traction).epsilon(tolerance).scale(0.01 * tolerance));
      CHECK(static_cast<double>(friction) >= traction);
      CHECK(static_cast<double>(friction) <= flowing);
    }
    // which takes a friction that does not end where the flow does not carry more
    CHECK(flow.initialStrength(SlipRate,
                               static_cast<RealT>(0.999 * flowing),
                               static_cast<RealT>(0.9 * flowing)) == static_cast<RealT>(flowing));
    CHECK(flow.frictionalStrength(SlipRate, static_cast<RealT>(1.5 * flowing)) ==
          std::numeric_limits<RealT>::infinity());
    CHECK(flow.initialStrength(
              SlipRate, static_cast<RealT>(1.5 * flowing), static_cast<RealT>(0.9 * flowing)) ==
          static_cast<RealT>(1.5 * flowing));
    // the flow is the weaker one, whatever the fault carries
    for (const double traction : {0.0, 0.5 * flowing, 3 * flowing}) {
      CHECK(flow.initialStrength(
                SlipRate, static_cast<RealT>(traction), static_cast<RealT>(2 * flowing)) ==
            static_cast<RealT>(2 * flowing));
    }
    // without a flow, the friction carries all
    const Flow<RealT> none{.stress = std::numeric_limits<RealT>::infinity(),
                           .inverseExponent = static_cast<RealT>(1.0)};
    CHECK(none.initialStrength(SlipRate, static_cast<RealT>(7e7), static_cast<RealT>(8e7)) ==
          static_cast<RealT>(7e7));
  }
}

// the solve for the slip rate takes the strength as the product of a friction coefficient and a
// normal stress, both with their derivatives by the slip rate
TEST_CASE("The strength of a shear zone that flows has the derivatives of the solve" *
          doctest::test_suite("dynamicrupture")) {
  using dr::friction_law::Dual;
  using dr::friction_law::viscous_flow::Flow;
  constexpr double Step = 1e-5;
  constexpr double Tolerance = 1e-7;
  // some functions of the logarithm of the slip rate
  const auto friction = [](double u) { return 0.5 + 0.03 * std::sin(u); };
  const auto pressing = [](double u) { return 1.2e8 - 9e6 * std::cos(2 * u); };
  const auto frictionSlope = [](double u) { return 0.03 * std::cos(u); };
  const auto pressingSlope = [](double u) { return 18e6 * std::sin(2 * u); };

  for (const double stress : {1e6, 5e7, 2e9, std::numeric_limits<double>::infinity()}) {
    for (const double inverseExponent : {0.0, 0.3, 1.0}) {
      const Flow<double> flow{.stress = stress,
                              .inverseExponent = inverseExponent,
                              .logReferenceSlipRate = std::log(0.1)};
      for (const double u : {-9.0, -2.0, 0.7}) {
        CAPTURE(stress);
        CAPTURE(inverseExponent);
        CAPTURE(u);
        const double slipRate = std::exp(u);
        Dual<double> mu{friction(u), frictionSlope(u) / slipRate};
        const double factor = flow.limit(Dual<double>(slipRate, 1.0), mu, pressing(u));

        CHECK(mu.value == flow.friction(slipRate, friction(u), pressing(u)));

        const auto strength = [&](double v) {
          return flow.friction(std::exp(v), friction(v), pressing(v)) * pressing(v);
        };
        const double whole = (strength(u + Step) - strength(u - Step)) / (2 * Step);
        CHECK(mu.derivative * slipRate * pressing(u) + mu.value * factor * pressingSlope(u) ==
              doctest::Approx(whole).epsilon(Tolerance).scale(1e7));
        const auto effective = [&](double v) {
          return flow.friction(std::exp(v), friction(v), pressing(u));
        };
        const double alone = (effective(u + Step) - effective(u - Step)) / (2 * Step);
        CHECK(mu.derivative * slipRate == doctest::Approx(alone).epsilon(Tolerance).scale(0.1));
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_T_H_
