// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_RATEANDSTATE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_RATEANDSTATE_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/ThermalPressurization.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <type_traits>

namespace seissol::unit_test {

namespace rateandstate {

/// A face of a fault with fast velocity weakening, which creeps in equilibrium until a wave loads
/// every other point of it. `NormalStressT` is how the strength follows the normal stress, and
/// `TPMethod` computes the pressure of the pore fluid.
template <typename Cfg,
          typename NormalStressT = dr::friction_law::ImmediateNormalStress<Cfg>,
          typename TPMethod = dr::friction_law::NoTP<Cfg>>
struct Face {
  using real = Real<Cfg>;
  using Law = dr::friction_law::FastVelocityWeakeningLaw<Cfg, TPMethod, NormalStressT>;
  using Context =
      dr::friction_law::FrictionLawContext<Cfg, dr::friction_law::common::RangeType::CPU>;
  static constexpr std::uint32_t NumPoints =
      dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  using Points = real[1][dr::misc::NumPaddedPoints<Cfg>];
  using Counts = std::uint32_t[1][dr::misc::NumPaddedPoints<Cfg>];

  // the parameters of TPV104
  static constexpr double A = 0.01;
  static constexpr double ReferenceSlipRate = 1e-6;
  static constexpr double NormalStress = -120e6;
  static constexpr double InitialTraction = 40e6;
  static constexpr double InitialSlipRate = 1e-9;
  static constexpr double EtaS = 4.6e6;
  static constexpr double Timestep = 1e-3;
  // a shear zone so thin that a step heats it by hundreds of kelvins, without an effect on its
  // fluid
  static constexpr std::uint32_t NumWavenumbers = dr::misc::DefaultTpGridPoints;
  static constexpr double InitialTemperature = 483.15;
  static constexpr double HalfWidth = 1e-4;
  static constexpr double ThermalDiffusivity = 1e-6;
  static constexpr double HeatCapacity = 2.7e6;

  alignas(Alignment) Points a{};
  alignas(Alignment) Points b{};
  alignas(Alignment) Points f0{};
  alignas(Alignment) Points sl0{};
  alignas(Alignment) Points srW{};
  alignas(Alignment) Points muW{};
  alignas(Alignment) Points stateVariable{};
  alignas(Alignment) Points mu{};
  alignas(Alignment) Points accumulatedSlip{};
  alignas(Alignment) Points slip1{};
  alignas(Alignment) Points slip2{};
  alignas(Alignment) Points slipRate{};
  alignas(Alignment) Points slipRate1{};
  alignas(Alignment) Points slipRate2{};
  alignas(Alignment) Points traction1{};
  alignas(Alignment) Points traction2{};
  alignas(Alignment) Points regularizedNormalStress{};
  alignas(Alignment) Points pressure{};
  alignas(Alignment) Points temperature{};
  alignas(Alignment) Points halfWidthShearZone{};
  alignas(Alignment) Points hydraulicDiffusivity{};
  alignas(Alignment) real theta[NumWavenumbers][dr::misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real pressureSpectrum[NumWavenumbers][dr::misc::NumPaddedPoints<Cfg>]{};
  dr::friction_law::tp::GridPoints<real> gridPoints{NumWavenumbers};
  dr::friction_law::tp::InverseFourierCoefficients<real> inverseFourierCoefficients{NumWavenumbers};
  dr::friction_law::tp::GaussianHeatSource<real> heatSource{NumWavenumbers};
  alignas(Alignment) Counts unconvergedSlipRates{};
  alignas(Alignment) Counts unconvergedStates{};
  dr::ImpedancesAndEta<Cfg> impAndEta{};
  dr::ImpedanceMatrices<Cfg> impedanceMatrices{};

  dr::friction_law::FrictionLawData<Cfg> data;
  dr::friction_law::FrictionLawArgs<Cfg> args;
  Context ctx{};

  Face() {
    const auto fill = [](Points& points, double value) {
      std::fill(std::begin(points[0]), std::end(points[0]), static_cast<real>(value));
    };
    fill(a, A);
    fill(b, 0.014);
    fill(f0, 0.6);
    fill(sl0, 0.4);
    fill(srW, 0.1);
    fill(muW, 0.2);
    fill(slipRate1, InitialSlipRate);
    fill(regularizedNormalStress, NormalStress);
    fill(temperature, InitialTemperature);
    fill(halfWidthShearZone, HalfWidth);
    fill(hydraulicDiffusivity, 4 * ThermalDiffusivity);
    // the state variable with which the fault creeps under the initial traction
    fill(stateVariable,
         A * std::log(2 * ReferenceSlipRate / InitialSlipRate *
                      std::sinh(-InitialTraction / NormalStress / A)));
    impAndEta.etaS = static_cast<real>(EtaS);
    impAndEta.invEtaS = static_cast<real>(1 / EtaS);

    initializer::parameters::DRParameters parameters{};
    parameters.rsSr0 = ReferenceSlipRate;
    parameters.initialTemperature = InitialTemperature;
    parameters.thermalDiffusivity = ThermalDiffusivity;
    parameters.heatCapacity = HeatCapacity;
    parameters.tpGridPoints = NumWavenumbers;
    data.drParameters = dr::FrictionLawParameters<real>(parameters);
    data.impAndEta = &impAndEta;
    data.impedanceMatrices = &impedanceMatrices;
    data.a = a;
    data.b = b;
    data.f0 = f0;
    data.sl0 = sl0;
    data.srW = srW;
    data.muW = muW;
    data.stateVariable = stateVariable;
    data.mu = mu;
    data.accumulatedSlipMagnitude = accumulatedSlip;
    data.slip1 = slip1;
    data.slip2 = slip2;
    data.slipRateMagnitude = slipRate;
    data.slipRate1 = slipRate1;
    data.slipRate2 = slipRate2;
    data.traction1 = traction1;
    data.traction2 = traction2;
    data.regularizedNormalStress = regularizedNormalStress;
    data.pressure = pressure;
    data.temperature = temperature;
    data.halfWidthShearZone = halfWidthShearZone;
    data.hydraulicDiffusivity = hydraulicDiffusivity;
    data.theta = theta;
    data.pressureSpectrum = pressureSpectrum;
    data.unconvergedSlipRates = unconvergedSlipRates;
    data.unconvergedStates = unconvergedStates;

    args.data = &data;
    args.tpGridPoints = gridPoints.data().data();
    args.tpInverseFourierCoefficients = inverseFourierCoefficients.data().data();
    args.heatSource = heatSource.data().data();
    std::fill(std::begin(args.deltaT), std::end(args.deltaT), static_cast<real>(Timestep));
    ctx.data = &data;
    ctx.args = &args;
    dr::friction_law::forEachPoint(ctx, [&](std::uint32_t point) {
      ctx.initialStress.normalStress[point] = static_cast<real>(NormalStress);
      ctx.initialStress.traction1[point] = static_cast<real>(InitialTraction);
      ctx.faultStresses.traction1[point] = static_cast<real>(isLoaded(point) ? load(point) : 0);
    });
    dr::friction_law::computeStrengthNormalStress(ctx);
    Law::preHook(ctx);
  }

  Face(const Face&) = delete;
  Face(Face&&) = delete;
  auto operator=(const Face&) -> Face& = delete;
  auto operator=(Face&&) -> Face& = delete;
  ~Face() = default;

  static bool isLoaded(std::uint32_t point) { return point % 2 == 0; }
  /// the traction of the wave (Pa)
  static double load(std::uint32_t point) { return 45e6 + 1e5 * point; }
};

/// How far the strength may differ from the traction at the slip rate of the solve, relative to
/// both. The state variable takes the slip rate of the iteration before, which may still have been
/// off by a few times what the last one is. And the rounding.
template <typename Cfg>
double strengthTolerance() {
  using TestFace = Face<Cfg>;
  return 10 * TestFace::A * initializer::parameters::DRParameters().rsStateTolerance *
             std::abs(TestFace::NormalStress / TestFace::InitialTraction) +
         100 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
}

/// whether the solve at the points of `Cfg` needs the impedances of Face only
template <typename Cfg>
constexpr bool IsIsotropic = model::MaterialOf<Cfg>::Type != model::MaterialType::Anisotropic;

} // namespace rateandstate

TEST_CASE_TEMPLATE_DEFINE("DR RateAndState solves for the slip rate" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStateSolve) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using TestFace = rateandstate::Face<Cfg>;
    const double tolerance = rateandstate::strengthTolerance<Cfg>();
    TestFace face;
    TestFace::Law::updateFrictionAndSlip(face.ctx, 0);

    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      const double traction =
          TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
      const double slipRate = face.slipRate[0][point];
      // the traction that the radiation of the waves leaves is the strength
      CHECK(traction - TestFace::EtaS * slipRate ==
            doctest::Approx(-face.mu[0][point] * TestFace::NormalStress)
                .epsilon(tolerance)
                .scale(traction));
      if (TestFace::isLoaded(point)) {
        CHECK(slipRate > 0.1);
      } else {
        CHECK(slipRate == doctest::Approx(TestFace::InitialSlipRate).epsilon(0.01));
      }
      CHECK(face.unconvergedSlipRates[0][point] == 0);
      CHECK(face.unconvergedStates[0][point] == 0);
    }
  }
}

// In an anisotropic medium, the slip is not along the traction that the waves bring, but along what
// their radiation leaves of it. And it takes normal stress away from the fault or adds some.
TEST_CASE_TEMPLATE_DEFINE(
    "DR RateAndState finds the direction of the slip in an anisotropic medium" *
        doctest::test_suite("dynamicrupture"),
    Cfg,
    RateAndStateDirection) {
  if constexpr (!rateandstate::IsIsotropic<Cfg>) {
    using TestFace = rateandstate::Face<Cfg>;
    using real = Real<Cfg>;
    const double tolerance = rateandstate::strengthTolerance<Cfg>();
    // normal, first, and second shear direction; symmetric and positive definite
    constexpr std::array<double, 9> Eta{
        8.1e6, 0.9e6, -0.6e6, 0.9e6, 4.6e6, 1.1e6, -0.6e6, 1.1e6, 5.9e6};
    TestFace face;
    std::copy(Eta.begin(), Eta.end(), std::begin(face.impedanceMatrices.eta));
    const auto obliqueLoad = [](std::uint32_t point) {
      return TestFace::isLoaded(point) ? -0.4 * TestFace::load(point) : 0;
    };
    dr::friction_law::forEachPoint(face.ctx, [&](std::uint32_t point) {
      face.ctx.faultStresses.traction2[point] = static_cast<real>(obliqueLoad(point));
    });
    TestFace::Law::updateFrictionAndSlip(face.ctx, 0);

    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      const double traction1 =
          TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
      const double traction2 = obliqueLoad(point);
      const double slipRate1 = face.slipRate1[0][point];
      const double slipRate2 = face.slipRate2[0][point];
      const double slipRate = std::hypot(slipRate1, slipRate2);
      const double left1 = traction1 - (Eta[4] * slipRate1 + Eta[7] * slipRate2);
      const double left2 = traction2 - (Eta[5] * slipRate1 + Eta[8] * slipRate2);
      const double normalStress =
          TestFace::NormalStress - (Eta[3] * slipRate1 + Eta[6] * slipRate2);
      CHECK(slipRate == doctest::Approx(face.slipRate[0][point]).epsilon(tolerance));
      CHECK(std::hypot(left1, left2) == doctest::Approx(-face.mu[0][point] * normalStress)
                                            .epsilon(tolerance)
                                            .scale(std::hypot(traction1, traction2)));
      CHECK(std::abs(left1 * slipRate2 - left2 * slipRate1) <=
            tolerance * std::hypot(traction1, traction2) * slipRate);
      if (TestFace::isLoaded(point)) {
        // not along the traction of the waves
        CHECK(std::abs(traction1 * slipRate2 - traction2 * slipRate1) >
              0.01 * std::hypot(traction1, traction2) * slipRate);
      }
      CHECK(face.unconvergedSlipRates[0][point] == 0);
      CHECK(face.unconvergedStates[0][point] == 0);
    }
  }
}

// Else, the sweeps could go back and forth between two neighboring directions forever.
TEST_CASE_TEMPLATE_DEFINE(
    "DR RateAndState keeps a direction of the slip that is off by rounding only" *
        doctest::test_suite("dynamicrupture"),
    Cfg,
    RateAndStateSettledDirection) {
  if constexpr (!rateandstate::IsIsotropic<Cfg>) {
    using TestFace = rateandstate::Face<Cfg>;
    using real = Real<Cfg>;
    constexpr std::array<double, 9> Eta{
        8.1e6, 0.9e6, -0.6e6, 0.9e6, 4.6e6, 1.1e6, -0.6e6, 1.1e6, 5.9e6};
    TestFace face;
    std::copy(Eta.begin(), Eta.end(), std::begin(face.impedanceMatrices.eta));
    // so fast that the direction follows the impedance
    std::fill(std::begin(face.slipRate1[0]), std::end(face.slipRate1[0]), static_cast<real>(5));
    typename TestFace::Law::template Step<dr::friction_law::common::RangeType::CPU> step;
    TestFace::Law::calcInitialVariables(face.ctx, step, 0);
    const auto sweep = [&] { TestFace::Law::updateDirectionAndProjections(face.ctx, step); };
    for (int i = 0; i < 30; ++i) {
      sweep();
    }
    const auto found1 = step.slipDirection1;
    const auto found2 = step.slipDirection2;

    dr::friction_law::forEachPoint(face.ctx, [&](std::uint32_t point) {
      step.slipDirection1[point] = std::nextafter(found1[point], static_cast<real>(2));
      step.slipDirection2[point] = std::nextafter(found2[point], static_cast<real>(2));
    });
    sweep();
    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      CHECK(step.slipDirection1[point] == std::nextafter(found1[point], static_cast<real>(2)));
      CHECK(step.slipDirection2[point] == std::nextafter(found2[point], static_cast<real>(2)));
    }

    // one that is off by more is not
    dr::friction_law::forEachPoint(face.ctx, [&](std::uint32_t point) {
      step.slipDirection1[point] = found1[point] + static_cast<real>(1e-3);
    });
    sweep();
    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      CHECK(step.slipDirection1[point] != found1[point] + static_cast<real>(1e-3));
      CHECK(step.slipDirection1[point] == doctest::Approx(found1[point]).epsilon(5e-4));
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR RateAndState counts the solves that stop at their limits" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStateCounts) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using TestFace = rateandstate::Face<Cfg>;
    TestFace face;
    const auto limits = face.data.drParameters;

    // a creeping point needs no iteration, and a loaded one more than these
    face.data.drParameters.rsMaxNumberSlipRateUpdates = 1;
    face.data.drParameters.rsNumberStateVariableUpdates = 2;
    TestFace::Law::updateFrictionAndSlip(face.ctx, 0);
    // enough again
    face.data.drParameters = limits;
    TestFace::Law::updateFrictionAndSlip(face.ctx, 1);

    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      const std::uint32_t expected = TestFace::isLoaded(point) ? 1 : 0;
      CHECK(face.unconvergedSlipRates[0][point] == expected);
      CHECK(face.unconvergedStates[0][point] == expected);
    }
  }
}

// The pressure of the pore fluid at the end of a sub-step has the heat of the slip rate that the
// solve finds, which takes the same pressure; also where a sub-step takes away much of the
// strength.
TEST_CASE_TEMPLATE_DEFINE("DR RateAndState solves for the slip rate under the pressure of its "
                          "shear heating" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStatePressurized) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using real = Real<Cfg>;
    using Pressure = dr::friction_law::ThermalPressurization<Cfg>;
    constexpr double PressurePerKelvin = 0.1e6;
    const double tolerance = 10 * rateandstate::strengthTolerance<Cfg>();

    // `normalStress(point)` is the one that the strength takes
    const auto check = [&](auto& face, const auto& normalStress) {
      using TestFace = std::decay_t<decltype(face)>;
      face.data.drParameters.undrainedTPResponse = static_cast<real>(PressurePerKelvin);
      for (std::uint32_t timeIndex = 0; timeIndex < 2; ++timeIndex) {
        CAPTURE(timeIndex);
        TestFace::Law::updateFrictionAndSlip(face.ctx, timeIndex);
        for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
          CAPTURE(point);
          const double traction =
              TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
          CHECK(traction - TestFace::EtaS * face.slipRate[0][point] ==
                doctest::Approx(-face.mu[0][point] * normalStress(point))
                    .epsilon(tolerance)
                    .scale(traction));
          if (TestFace::isLoaded(point)) {
            CHECK(face.pressure[0][point] < -20e6);
          }
          CHECK(face.unconvergedSlipRates[0][point] == 0);
          CHECK(face.unconvergedStates[0][point] == 0);
        }
      }
    };

    rateandstate::Face<Cfg, dr::friction_law::ImmediateNormalStress<Cfg>, Pressure> face;
    check(face, [&](std::uint32_t point) {
      return decltype(face)::NormalStress - face.pressure[0][point];
    });

    rateandstate::Face<Cfg, dr::friction_law::RegularizedNormalStress<Cfg>, Pressure> regularized;
    regularized.data.drParameters.vStar = 1;
    regularized.data.drParameters.prakashLength =
        static_cast<real>(4 * decltype(regularized)::Timestep);
    check(regularized, [&](std::uint32_t point) {
      return static_cast<double>(regularized.regularizedNormalStress[0][point]);
    });
  }
}

// The strength of a sub-step takes the regularized normal stress, which goes a part of the way to
// the effective one; the other half of the points has no normal stress to regularize.
TEST_CASE_TEMPLATE_DEFINE("DR RateAndState solves for the slip rate with a regularized normal "
                          "stress" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStateRegularized) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using real = Real<Cfg>;
    using TestFace = rateandstate::Face<Cfg, dr::friction_law::RegularizedNormalStress<Cfg>>;
    constexpr double VStar = 1.0;
    constexpr double Length = 4 * TestFace::Timestep;
    // a compression that the fault has not forgotten yet, and an opening
    const auto previous = [](std::uint32_t point) { return -150e6 - 1e5 * point; };
    const auto effective = [](std::uint32_t point) {
      return point % 4 < 2 ? TestFace::NormalStress : 20e6;
    };
    TestFace face;
    face.data.drParameters.vStar = static_cast<real>(VStar);
    face.data.drParameters.prakashLength = static_cast<real>(Length);
    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      face.regularizedNormalStress[0][point] = static_cast<real>(previous(point));
      face.ctx.initialStress.normalStress[point] = static_cast<real>(effective(point));
    }
    dr::friction_law::computeStrengthNormalStress(face.ctx);
    TestFace::Law::updateFrictionAndSlip(face.ctx, 0);

    const double share =
        1 - std::exp(-(TestFace::InitialSlipRate + VStar) * TestFace::Timestep / Length);
    const double rounding = 100 * static_cast<double>(std::numeric_limits<real>::epsilon());
    const double tolerance = rateandstate::strengthTolerance<Cfg>();
    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      const double normalStress =
          previous(point) + share * (std::min(effective(point), 0.0) - previous(point));
      CHECK(face.regularizedNormalStress[0][point] ==
            doctest::Approx(normalStress).epsilon(rounding));
      const double traction =
          TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
      CHECK(traction - TestFace::EtaS * face.slipRate[0][point] ==
            doctest::Approx(-face.mu[0][point] * normalStress).epsilon(tolerance).scale(traction));
      CHECK(face.unconvergedSlipRates[0][point] == 0);
    }

    // without a length, the regularization is none
    TestFace atOnce;
    rateandstate::Face<Cfg> without;
    atOnce.data.drParameters.vStar = static_cast<real>(VStar);
    atOnce.data.drParameters.prakashLength = 0;
    std::fill(std::begin(atOnce.regularizedNormalStress[0]),
              std::end(atOnce.regularizedNormalStress[0]),
              static_cast<real>(-1e9));
    TestFace::Law::updateFrictionAndSlip(atOnce.ctx, 0);
    rateandstate::Face<Cfg>::Law::updateFrictionAndSlip(without.ctx, 0);
    for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
      CAPTURE(point);
      CHECK(atOnce.regularizedNormalStress[0][point] ==
            doctest::Approx(TestFace::NormalStress).epsilon(rounding));
      CHECK(atOnce.slipRate[0][point] ==
            doctest::Approx(without.slipRate[0][point]).epsilon(1e4 * rounding));
    }
  }
}

// The normal stress that the strength takes while the shear heating lifts the pressure of the pore
// fluid, at a trial slip rate: it solves its equation, and its derivative is that of the solution.
TEST_CASE_TEMPLATE_DEFINE("DR RegularizedNormalStress resolves the shear heating" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RegularizedShearHeating) {
  using real = Real<Cfg>;
  using dr::friction_law::Dual;
  using Policy = dr::friction_law::RegularizedNormalStress<Cfg>;
  constexpr auto Host = dr::friction_law::common::RangeType::CPU;
  constexpr double PressureSlope = -0.05;
  constexpr double Friction = 0.4;
  constexpr double FrictionSlope = 0.01;
  const double rounding = 100 * static_cast<double>(std::numeric_limits<real>::epsilon());

  typename Policy::template StepValues<Host> values{};
  for (const double previous : {-150e6, -90e6, 0.0}) {
    for (const double stick : {-120e6, -1e6, 0.0, 30e6}) {
      for (const double share : {0.0, 0.3, 1.0}) {
        for (const double slipRate : {0.0, 0.1, 8.0}) {
          CAPTURE(previous);
          CAPTURE(stick);
          CAPTURE(share);
          CAPTURE(slipRate);
          values.previous[0] = static_cast<real>(previous);
          values.share[0] = static_cast<real>(share);
          const auto sigma = Policy::template at<Host>(
              values,
              0,
              Dual<real>(static_cast<real>(stick)),
              static_cast<real>(PressureSlope),
              Dual<real>(static_cast<real>(slipRate), 1),
              Dual<real>(static_cast<real>(Friction), static_cast<real>(FrictionSlope)));
          const double effective =
              std::min(0.0, stick + PressureSlope * Friction * slipRate * sigma.value);
          CHECK(sigma.value == doctest::Approx(previous + share * (effective - previous))
                                   .epsilon(rounding)
                                   .scale(1e6));
          const double divisor = 1 - share * PressureSlope * Friction * slipRate;
          const double derivative = effective < 0
                                        ? sigma.value * share * PressureSlope *
                                              (Friction + slipRate * FrictionSlope) / divisor
                                        : 0;
          CHECK(sigma.derivative == doctest::Approx(derivative).epsilon(rounding).scale(1e6));
        }
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(RateAndStateSolve, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStatePressurized, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateRegularized, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RegularizedShearHeating, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateCounts, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateDirection, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateSettledDirection, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_RATEANDSTATE_T_H_
