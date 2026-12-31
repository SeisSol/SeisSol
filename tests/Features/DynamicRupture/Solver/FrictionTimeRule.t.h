// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONTIMERULE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONTIMERULE_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawDriver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/LinearSlipWeakening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/NoPorePressure.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <type_traits>

namespace seissol::unit_test {

namespace frictiontimerule {

using dr::friction_law::common::RangeType;
using initializer::parameters::DRParameters;
using initializer::parameters::FrictionTimeRule;
using initializer::parameters::StateResampling;

/// A face of a fault with linear slip weakening, at all of whose points the waves and the stress
/// sources bring the same stresses, smooth in time. Its slip S solves
///   eta dS/dt = tau(t) + mu(S) sigma(t), S(0) = 0,
/// with the shear stress tau and the normal stress sigma, negative in compression; it stays below
/// the critical slip.
template <typename Cfg, FrictionTimeRule Rule>
struct Face {
  using real = Real<Cfg>;
  using NoSpecialization = dr::friction_law::NoSpecialization<Cfg>;
  using Law = dr::friction_law::LinearSlipWeakening<
      Cfg,
      std::conditional_t<Rule == FrictionTimeRule::Collocation,
                         dr::friction_law::Collocation<NoSpecialization>,
                         NoSpecialization>,
      dr::friction_law::NoPorePressure<Cfg>,
      dr::friction_law::Undamped<Cfg>>;
  static constexpr std::uint32_t TimeSteps = dr::misc::TimeSteps<Cfg>;
  static constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;
  using Points = real[NumPaddedPoints];

  static constexpr double StaticFriction = 0.6;
  static constexpr double DynamicFriction = 0.5;
  static constexpr double CriticalSlip = 0.4;
  static constexpr double EtaS = 4.68e6;
  /// one that acts from the start on, and one that has begun before and still rises at the end
  static constexpr std::uint32_t SourceCount = 2;
  static constexpr double Onset[SourceCount]{-1, -0.3};
  static constexpr double RiseTime[SourceCount]{0, 1.2};
  static constexpr double SourceNormalStress[SourceCount]{-120e6, 1e6};
  static constexpr double SourceTraction[SourceCount]{72e6, 1e6};
  /// the time (s) that the runs take, in which the weakening alone makes the slip grow sevenfold
  static constexpr double End = 0.3;

  static double waveNormalStress(double time) { return 1e6 * std::sin(9 * time); }
  static double waveTraction(double time) { return 4e5 * std::cos(14 * time); }

  /// the slip rate that the slip `slip` leaves at the time `time`
  static double slipRateAt(double time, double slip) {
    double normalStress = waveNormalStress(time);
    double traction = waveTraction(time);
    for (std::uint32_t source = 0; source < SourceCount; ++source) {
      const auto fraction = dr::stressSourceFraction<double>(time, RiseTime[source], Onset[source]);
      normalStress += SourceNormalStress[source] * fraction;
      traction += SourceTraction[source] * fraction;
    }
    const double friction =
        StaticFriction - (StaticFriction - DynamicFriction) * slip / CriticalSlip;
    return (traction + friction * normalStress) / EtaS;
  }

  /// the slip at the time End, by the classical method of Runge and Kutta in many steps
  static double exactSlip() {
    constexpr std::size_t Steps = 2000;
    constexpr double H = End / Steps;
    double slip = 0;
    for (std::size_t i = 0; i < Steps; ++i) {
      const double time = i * H;
      const double k1 = slipRateAt(time, slip);
      const double k2 = slipRateAt(time + H / 2, slip + H / 2 * k1);
      const double k3 = slipRateAt(time + H / 2, slip + H / 2 * k2);
      const double k4 = slipRateAt(time + H, slip + H * k3);
      slip += H / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    }
    return slip;
  }

  alignas(Alignment) real sourceStress[SourceCount][6][NumPaddedPoints]{};
  alignas(Alignment) Points sourcePressure[SourceCount]{};
  alignas(Alignment) Points onset[SourceCount]{};
  alignas(Alignment) Points riseTime[SourceCount]{};
  alignas(Alignment) Points cohesion[1]{};
  alignas(Alignment) Points staticFriction[1]{};
  alignas(Alignment) Points dynamicFriction[1]{};
  alignas(Alignment) Points criticalSlip[1]{};
  alignas(Alignment) Points forcedRuptureTime[1]{};
  alignas(Alignment) Points mu[1]{};
  alignas(Alignment) Points accumulatedSlip[1]{};
  alignas(Alignment) Points slip1[1]{};
  alignas(Alignment) Points slip2[1]{};
  alignas(Alignment) Points slipRate[1]{};
  alignas(Alignment) Points slipRate1[1]{};
  alignas(Alignment) Points slipRate2[1]{};
  alignas(Alignment) Points traction1[1]{};
  alignas(Alignment) Points traction2[1]{};
  alignas(Alignment) Points peakSlipRate[1]{};
  alignas(Alignment) Points ruptureTime[1]{};
  alignas(Alignment) Points dynStressTime[1]{};
  bool ruptureTimePending[1][NumPaddedPoints]{};
  bool dynStressTimePending[1][NumPaddedPoints]{};
  // the same on both sides
  alignas(Alignment) real qInterpolated[1][TimeSteps][tensor::QInterpolated<Cfg>::size()]{};
  alignas(Alignment) real imposedStatePlus[1][tensor::QInterpolated<Cfg>::size()]{};
  alignas(Alignment) real imposedStateMinus[1][tensor::QInterpolated<Cfg>::size()]{};
  dr::ImpedancesAndEta<Cfg> impAndEta{};
  dr::ImpedanceMatrices<Cfg> impedanceMatrices{};
  dr::FaultSkin<Cfg> skin{};

  dr::friction_law::FrictionLawData<Cfg> data;
  dr::friction_law::FrictionLawArgs<Cfg> args;

  explicit Face(std::uint32_t sweeps) {
    const auto fill = [](Points& points, double value) {
      std::fill(std::begin(points), std::end(points), static_cast<real>(value));
    };
    for (std::uint32_t source = 0; source < SourceCount; ++source) {
      fill(sourceStress[source][dr::misc::quantity_indices::N], SourceNormalStress[source]);
      fill(sourceStress[source][dr::misc::quantity_indices::T1], SourceTraction[source]);
      fill(onset[source], Onset[source]);
      fill(riseTime[source], RiseTime[source]);
    }
    fill(staticFriction[0], StaticFriction);
    fill(dynamicFriction[0], DynamicFriction);
    fill(criticalSlip[0], CriticalSlip);
    fill(forcedRuptureTime[0], 1e9);
    fill(mu[0], StaticFriction);

    // a solid of the same impedance on both sides, in either form
    constexpr double Admittance = 1 / (2 * EtaS);
    impAndEta.etaS = impAndEta.etaP = static_cast<real>(EtaS);
    impAndEta.invEtaS = static_cast<real>(1 / EtaS);
    impAndEta.invZs = impAndEta.invZsNeig = static_cast<real>(Admittance);
    impAndEta.invZp = impAndEta.invZpNeig = static_cast<real>(Admittance);
    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic ||
                  model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic) {
      constexpr std::size_t Count = tensor::eta<Cfg>::Shape[0];
      for (std::size_t i = 0; i < Count; ++i) {
        impedanceMatrices.impedance[i * Count + i] = static_cast<real>(Admittance);
        impedanceMatrices.impedanceNeig[i * Count + i] = static_cast<real>(Admittance);
        impedanceMatrices.eta[i * Count + i] = static_cast<real>(EtaS);
      }
    }

    DRParameters parameters{};
    parameters.healingThreshold = -1;
    parameters.stateResampling = StateResampling::None;
    parameters.frictionTimeRule = Rule;
    parameters.frictionTimeSweeps = sweeps;
    data.drParameters = dr::FrictionLawParameters<real>(parameters);
    data.drParameters.sourceCount = SourceCount;
    data.impAndEta = &impAndEta;
    data.impedanceMatrices = &impedanceMatrices;
    data.skin = &skin;
    data.stressSourceInFaultCS = sourceStress;
    data.stressSourcePressure = sourcePressure;
    data.stressSourceOnset = onset;
    data.stressSourceRiseTime = riseTime;
    data.cohesion = cohesion;
    data.muS = staticFriction;
    data.muD = dynamicFriction;
    data.dC = criticalSlip;
    data.forcedRuptureTime = forcedRuptureTime;
    data.mu = mu;
    data.accumulatedSlipMagnitude = accumulatedSlip;
    data.slip1 = slip1;
    data.slip2 = slip2;
    data.slipRateMagnitude = slipRate;
    data.slipRate1 = slipRate1;
    data.slipRate2 = slipRate2;
    data.traction1 = traction1;
    data.traction2 = traction2;
    data.peakSlipRate = peakSlipRate;
    data.ruptureTime = ruptureTime;
    data.ruptureTimePending = ruptureTimePending;
    data.dynStressTime = dynStressTime;
    data.dynStressTimePending = dynStressTimePending;
    data.qInterpolatedPlus = qInterpolated;
    data.qInterpolatedMinus = qInterpolated;
    data.imposedStatePlus = imposedStatePlus;
    data.imposedStateMinus = imposedStateMinus;
    args.data = &data;
  }

  Face(const Face&) = delete;
  Face(Face&&) = delete;
  auto operator=(const Face&) -> Face& = delete;
  auto operator=(Face&&) -> Face& = delete;
  ~Face() = default;

  /// Computes `steps` steps up to the time End: at all points at once, or at one after the other as
  /// the threads of a device.
  template <RangeType Type>
  void run(std::uint32_t steps) {
    const double timestep = End / steps;
    const auto [timePoints, timeWeights] = quadrature::shiftedGaussLegendre(TimeSteps, 0, timestep);
    args.setTimePoints(dr::friction_law::FrictionSolver::computeDeltaT<Cfg>(timePoints),
                       timeWeights.data());
    for (std::uint32_t step = 0; step < steps; ++step) {
      const double start = step * timestep;
      args.fullUpdateTime = static_cast<real>(start);
      for (std::uint32_t i = 0; i < TimeSteps; ++i) {
        const double time = start + timePoints[i];
        for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
          using namespace dr::misc::quantity_indices;
          qInterpolated[0][i][N * NumPaddedPoints + point] =
              static_cast<real>(waveNormalStress(time));
          qInterpolated[0][i][T1 * NumPaddedPoints + point] = static_cast<real>(waveTraction(time));
        }
      }
      for (std::uint32_t range = 0; range < (Type == RangeType::CPU ? 1 : NumPaddedPoints);
           ++range) {
        dr::friction_law::FrictionLawContext<Cfg, Type> ctx{};
        ctx.pointIndex = range;
        ctx.data = &data;
        ctx.args = &args;
        ctx.fullUpdateTime = args.fullUpdateTime;
        dr::friction_law::FrictionLawDriver<Cfg, Law>::evaluate(ctx);
      }
    }
  }
};

/// How far the slip after `steps` steps is off, relative to it.
template <typename Cfg, RangeType Type, FrictionTimeRule Rule>
double errorOf(std::uint32_t sweeps, std::uint32_t steps) {
  Face<Cfg, Rule> face(sweeps);
  face.template run<Type>(steps);
  const double exact = Face<Cfg, Rule>::exactSlip();
  REQUIRE(exact < 0.9 * Face<Cfg, Rule>::CriticalSlip);
  const double slip = face.accumulatedSlip[0][0];
  constexpr double Rounding = 100 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
  constexpr std::uint32_t NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  for (std::uint32_t point = 0; point < NumPoints; ++point) {
    CAPTURE(point);
    // everywhere the same, and in the direction of the shear stress
    CHECK(face.accumulatedSlip[0][point] == doctest::Approx(slip).epsilon(Rounding));
    CHECK(face.slip1[0][point] == doctest::Approx(slip).epsilon(Rounding));
    CHECK(face.slip2[0][point] == 0);
  }
  return std::abs(slip - exact) / exact;
}

template <typename Cfg, RangeType Type>
void checkOrder() {
  constexpr std::uint32_t Steps = 6;
  constexpr bool IsDouble = std::is_same_v<Real<Cfg>, double>;
  const auto errorOfBox = errorOf<Cfg, Type, FrictionTimeRule::Box>;
  const auto errorOfCollocation = errorOf<Cfg, Type, FrictionTimeRule::Collocation>;

  // the slip rate of a sub-step is the one at its end, and the strength there the one at its start
  const double box = errorOfBox(1, Steps);
  CHECK(box > 0.05);
  CHECK(std::log2(box / errorOfBox(1, 2 * Steps)) == doctest::Approx(1).epsilon(0.1));

  // the slip rate at the start of a step is a guess of the first order for that at its time points;
  // each sweep adds an order to it, and the slip after many steps has the order of the slip rate
  for (const std::uint32_t sweeps : {1, 2, 3}) {
    CAPTURE(sweeps);
    const double error = errorOfCollocation(sweeps, Steps);
    CHECK(error < box * std::pow(0.2, sweeps));
    // (what the stresses of 72 MPa leave in single precision is only good for the order of one)
    if (IsDouble || sweeps == 1) {
      const double inSmallSteps = errorOfCollocation(sweeps, 2 * Steps);
      CHECK(std::log2(error / inSmallSteps) == doctest::Approx(sweeps + 1).epsilon(0.1));
    }
  }
}

} // namespace frictiontimerule

TEST_CASE_TEMPLATE_DEFINE("The integrals of a slip rate that is a polynomial in time" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          SlipOfPolynomial) {
  constexpr std::size_t TimeSteps = dr::misc::TimeSteps<Cfg>;
  constexpr double Timestep = 0.7;
  const auto [timePoints, timeWeights] = quadrature::shiftedGaussLegendre(TimeSteps, 0, Timestep);
  const auto frictionTime = dr::friction_law::FrictionSolver::computeDeltaT<Cfg>(timePoints);

  REQUIRE(frictionTime.slipTimes.size() == TimeSteps + 1);
  REQUIRE(frictionTime.slipIntegrals.size() == (TimeSteps + 1) * TimeSteps);
  CHECK(frictionTime.slipTimes[TimeSteps] == doctest::Approx(Timestep));
  for (std::size_t i = 0; i <= TimeSteps; ++i) {
    CAPTURE(i);
    const double time = i < TimeSteps ? timePoints[i] : Timestep;
    CHECK(frictionTime.slipTimes[i] == doctest::Approx(time));
    for (std::size_t degree = 0; degree < TimeSteps; ++degree) {
      CAPTURE(degree);
      double integral = 0;
      for (std::size_t j = 0; j < TimeSteps; ++j) {
        integral += frictionTime.slipIntegrals[i * TimeSteps + j] *
                    std::pow(timePoints[j], static_cast<double>(degree));
      }
      CHECK(integral == doctest::Approx(std::pow(time, degree + 1.0) / (degree + 1.0)));
    }
  }
  // over the whole step, those of the quadrature
  for (std::size_t j = 0; j < TimeSteps; ++j) {
    CHECK(frictionTime.slipIntegrals[TimeSteps * TimeSteps + j] == doctest::Approx(timeWeights[j]));
  }
}

TEST_CASE_TEMPLATE_DEFINE("The order in time of linear slip weakening" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FrictionTimeOrder) {
  frictiontimerule::checkOrder<Cfg, frictiontimerule::RangeType::CPU>();
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
  // not in SYCL, whose work items need a device, nor with icx (see StrengthFit.t.h)
  frictiontimerule::checkOrder<Cfg, frictiontimerule::RangeType::GPU>();
#endif
}

TEST_CASE_TEMPLATE_APPLY(SlipOfPolynomial, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(FrictionTimeOrder, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONTIMERULE_T_H_
