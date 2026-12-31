// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATE_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATE_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Common/Executor.h"
#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/ThermalPressurization.h"
#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Typedefs.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Model/MaterialType.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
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
  // a shear zone so thin that a step heats it by hundreds of kelvins
  static constexpr std::size_t NumWavenumbers = dr::misc::DefaultTpGridPoints;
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
  alignas(Alignment) Flags convergenceInner{};
  alignas(Alignment) Flags convergenceOuter{};
  dr::ImpedancesAndEta<Cfg> impAndEta{};
  dr::ImpedanceMatrices<Cfg> impedanceMatrices{};
  dr::FaultStresses<Cfg, Executor::Host> faultStresses{};
  dr::FaultStresses<Cfg, Executor::Host> initialStress{};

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
    std::fill(std::begin(convergenceInner[0]), std::end(convergenceInner[0]), true);
    std::fill(std::begin(convergenceOuter[0]), std::end(convergenceOuter[0]), true);
    impAndEta.etaS = static_cast<real>(EtaS);
    impAndEta.invEtaS = static_cast<real>(1 / EtaS);
    for (std::uint32_t point = 0; point < dr::misc::NumPaddedPoints<Cfg>; ++point) {
      initialStress.normalStress[point] = static_cast<real>(NormalStress);
      initialStress.traction1[point] = static_cast<real>(InitialTraction);
      faultStresses.traction1[point] = static_cast<real>(isLoaded(point) ? load(point) : 0);
    }
  }

  static bool isLoaded(std::uint32_t point) { return point % 2 == 0; }
  /// the traction of the wave (Pa)
  static double load(std::uint32_t point) { return 45e6 + 1e5 * point; }
};

/// the parameters that belong to a Face, whose fluid takes up `undrainedTPResponse` (Pa/K)
template <typename Cfg>
dr::FrictionLawParameters<Real<Cfg>> faceParameters(double undrainedTPResponse) {
  initializer::parameters::DRParameters parameters{};
  parameters.rsSr0 = Face<Cfg>::ReferenceSlipRate;
  parameters.initialTemperature = Face<Cfg>::InitialTemperature;
  parameters.thermalDiffusivity = Face<Cfg>::ThermalDiffusivity;
  parameters.heatCapacity = Face<Cfg>::HeatCapacity;
  parameters.undrainedTPResponse = undrainedTPResponse;
  parameters.tpGridPoints = Face<Cfg>::NumWavenumbers;
  return dr::FrictionLawParameters<Real<Cfg>>(parameters);
}

/// Thermal pressurization with the data of a Face in place of the ones of a layer
template <typename Cfg>
class FacePressurization : public dr::friction_law::cpu::ThermalPressurization<Cfg> {
  public:
  using dr::friction_law::cpu::ThermalPressurization<Cfg>::ThermalPressurization;

  void attach(Face<Cfg>& face) {
    this->temperature_ = face.temperature;
    this->pressure_ = face.pressure;
    this->theta_ = face.theta;
    this->pressureSpectrum_ = face.pressureSpectrum;
    this->halfWidthShearZone_ = face.halfWidthShearZone;
    this->hydraulicDiffusivity_ = face.hydraulicDiffusivity;
  }
};

template <typename Cfg>
class FaceWithoutPressurization : public dr::friction_law::cpu::NoTP<Cfg> {
  public:
  using dr::friction_law::cpu::NoTP<Cfg>::NoTP;

  void attach(Face<Cfg>& /*face*/) {}
};

/// Fast velocity weakening with the data of a Face in place of the ones of a layer
template <typename Cfg, typename TPMethod>
class FaceLaw : public dr::friction_law::cpu::FastVelocityWeakeningLaw<Cfg, TPMethod> {
  public:
  FaceLaw(const dr::FrictionLawParameters<Real<Cfg>>& parameters, Face<Cfg>& face)
      : dr::friction_law::cpu::FastVelocityWeakeningLaw<Cfg, TPMethod>(parameters), face_(face) {
    std::fill(std::begin(this->deltaT_),
              std::end(this->deltaT_),
              static_cast<Real<Cfg>>(Face<Cfg>::Timestep));
    this->impAndEta_ = &face.impAndEta;
    this->impedanceMatrices_ = &face.impedanceMatrices;
    this->mu_ = face.mu;
    this->accumulatedSlipMagnitude_ = face.accumulatedSlip;
    this->slip1_ = face.slip1;
    this->slip2_ = face.slip2;
    this->slipRateMagnitude_ = face.slipRate;
    this->slipRate1_ = face.slipRate1;
    this->slipRate2_ = face.slipRate2;
    this->traction1_ = face.traction1;
    this->traction2_ = face.traction2;
    this->a_ = face.a;
    this->b_ = face.b;
    this->f0_ = face.f0;
    this->sl0_ = face.sl0;
    this->srW_ = face.srW;
    this->muW_ = face.muW;
    this->stateVariable_ = face.stateVariable;
    this->convergenceInner_ = face.convergenceInner;
    this->convergenceOuter_ = face.convergenceOuter;
    this->tpMethod_.attach(face);
    this->preHook(stateVariableBuffer_, 0);
  }

  /// one sub-step of a time step
  void step(std::uint32_t timeIndex) {
    dr::TractionResults<Cfg, Executor::Host> tractionResults{};
    this->updateFrictionAndSlip(face_.faultStresses,
                                face_.initialStress,
                                tractionResults,
                                stateVariableBuffer_,
                                strengthBuffer_,
                                0,
                                timeIndex);
  }

  private:
  Face<Cfg>& face_;
  alignas(Alignment) std::array<Real<Cfg>, dr::misc::NumPaddedPoints<Cfg>> stateVariableBuffer_{};
  alignas(Alignment) std::array<Real<Cfg>, dr::misc::NumPaddedPoints<Cfg>> strengthBuffer_{};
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
    rateandstate::FaceLaw<Cfg, rateandstate::FaceWithoutPressurization<Cfg>> law(
        rateandstate::faceParameters<Cfg>(0), face);
    law.step(0);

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
    using TestFace = rateandstate::Face<Cfg>;
    constexpr double PressurePerKelvin = 0.1e6;
    const double tolerance = 10 * rateandstate::strengthTolerance<Cfg>();
    TestFace face;
    rateandstate::FaceLaw<Cfg, rateandstate::FacePressurization<Cfg>> law(
        rateandstate::faceParameters<Cfg>(PressurePerKelvin), face);

    for (std::uint32_t timeIndex = 0; timeIndex < 2; ++timeIndex) {
      CAPTURE(timeIndex);
      law.step(timeIndex);
      for (std::uint32_t point = 0; point < TestFace::NumPoints; ++point) {
        CAPTURE(point);
        const double traction =
            TestFace::InitialTraction + (TestFace::isLoaded(point) ? TestFace::load(point) : 0);
        const double pressing = face.pressure[0][point] - TestFace::NormalStress;
        CHECK(traction - TestFace::EtaS * face.slipRate[0][point] ==
              doctest::Approx(face.mu[0][point] * pressing).epsilon(tolerance).scale(traction));
        // the traction that acts on the two sides is the one of the solve as well
        CHECK(TestFace::InitialTraction + face.traction1[0][point] ==
              doctest::Approx(traction - TestFace::EtaS * face.slipRate[0][point])
                  .epsilon(tolerance)
                  .scale(traction));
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

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATE_T_H_
