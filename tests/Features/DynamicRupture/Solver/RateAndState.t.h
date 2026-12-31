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
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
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

namespace seissol::unit_test {

namespace rateandstate {

/// A face of a fault with fast velocity weakening, which creeps in equilibrium until a wave loads
/// every other point of it. `TPMethod` computes the pressure of the pore fluid.
template <typename Cfg, typename TPMethod = dr::friction_law::NoTP<Cfg>>
struct Face {
  using real = Real<Cfg>;
  using Law = dr::friction_law::FastVelocityWeakeningLaw<Cfg, TPMethod>;
  using Context =
      dr::friction_law::FrictionLawContext<Cfg, dr::friction_law::common::RangeType::CPU>;
  static constexpr std::uint32_t NumPoints =
      dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  using Points = real[1][dr::misc::NumPaddedPoints<Cfg>];
  using Flags = bool[1][dr::misc::NumPaddedPoints<Cfg>];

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
  alignas(Alignment) Points pressure{};
  alignas(Alignment) Points temperature{};
  alignas(Alignment) Points halfWidthShearZone{};
  alignas(Alignment) Points hydraulicDiffusivity{};
  alignas(Alignment) real theta[NumWavenumbers][dr::misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real pressureSpectrum[NumWavenumbers][dr::misc::NumPaddedPoints<Cfg>]{};
  dr::friction_law::tp::GridPoints<real> gridPoints{NumWavenumbers};
  dr::friction_law::tp::InverseFourierCoefficients<real> inverseFourierCoefficients{NumWavenumbers};
  dr::friction_law::tp::GaussianHeatSource<real> heatSource{NumWavenumbers};
  alignas(Alignment) Flags convergenceInner{};
  alignas(Alignment) Flags convergenceOuter{};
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
    data.pressure = pressure;
    data.temperature = temperature;
    data.halfWidthShearZone = halfWidthShearZone;
    data.hydraulicDiffusivity = hydraulicDiffusivity;
    data.theta = theta;
    data.pressureSpectrum = pressureSpectrum;
    std::fill(std::begin(convergenceInner[0]), std::end(convergenceInner[0]), true);
    std::fill(std::begin(convergenceOuter[0]), std::end(convergenceOuter[0]), true);
    data.convergenceInner = convergenceInner;
    data.convergenceOuter = convergenceOuter;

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
      CHECK(face.convergenceInner[0][point]);
      CHECK(face.convergenceOuter[0][point]);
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
    using TestFace = rateandstate::Face<Cfg, dr::friction_law::ThermalPressurization<Cfg>>;
    constexpr double PressurePerKelvin = 0.1e6;
    const double tolerance = 10 * rateandstate::strengthTolerance<Cfg>();
    TestFace face;
    face.data.drParameters.undrainedTPResponse = static_cast<Real<Cfg>>(PressurePerKelvin);

    for (std::uint32_t timeIndex = 0; timeIndex < 2; ++timeIndex) {
      CAPTURE(timeIndex);
      TestFace::Law::updateFrictionAndSlip(face.ctx, timeIndex);
      for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
        CAPTURE(point);
        const double traction =
            TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
        const double pressing = face.pressure[0][point] - TestFace::NormalStress;
        CHECK(traction - TestFace::EtaS * face.slipRate[0][point] ==
              doctest::Approx(face.mu[0][point] * pressing).epsilon(tolerance).scale(traction));
        if (TestFace::isLoaded(point)) {
          CHECK(face.pressure[0][point] < -20e6);
        }
        CHECK(face.convergenceInner[0][point]);
        CHECK(face.convergenceOuter[0][point]);
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(RateAndStateSolve, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStatePressurized, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_RATEANDSTATE_T_H_
