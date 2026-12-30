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
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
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
/// every other point of it.
template <typename Cfg>
struct Face {
  using real = Real<Cfg>;
  using Law = dr::friction_law::FastVelocityWeakeningLaw<Cfg, dr::friction_law::NoTP<Cfg>>;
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
    // the state variable with which the fault creeps under the initial traction
    fill(stateVariable,
         A * std::log(2 * ReferenceSlipRate / InitialSlipRate *
                      std::sinh(-InitialTraction / NormalStress / A)));
    impAndEta.etaS = static_cast<real>(EtaS);
    impAndEta.invEtaS = static_cast<real>(1 / EtaS);

    initializer::parameters::DRParameters parameters{};
    parameters.rsSr0 = ReferenceSlipRate;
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
    data.unconvergedSlipRates = unconvergedSlipRates;
    data.unconvergedStates = unconvergedStates;

    args.data = &data;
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
    // how far the friction coefficient may be off, relative to it, if the slip rate is off by what
    // the solve allows; and the rounding
    const double tolerance = TestFace::A *
                                 initializer::parameters::DRParameters().rsSlipRateTolerance *
                                 std::abs(TestFace::NormalStress / TestFace::InitialTraction) +
                             100 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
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

TEST_CASE_TEMPLATE_APPLY(RateAndStateSolve, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateCounts, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_RATEANDSTATE_T_H_
