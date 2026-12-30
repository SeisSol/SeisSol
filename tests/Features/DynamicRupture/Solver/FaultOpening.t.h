// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTOPENING_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTOPENING_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultOpening.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FaultOpening.h"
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
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <numbers>
#include <vector>

namespace seissol::unit_test {

namespace faultopening {

using dr::friction_law::common::RangeType;
using initializer::parameters::DRParameters;
using initializer::parameters::StateResampling;

/// A face of a fault with linear slip weakening that may open. The waves bring every point its own
/// normal stress, constant in space over neither the points nor the time; see waveNormalStress.
template <typename Cfg>
struct Face {
  using real = Real<Cfg>;
  using Law = dr::friction_law::LinearSlipWeakening<Cfg,
                                                    dr::friction_law::NoSpecialization<Cfg>,
                                                    dr::friction_law::NoPorePressure<Cfg>,
                                                    dr::friction_law::Undamped<Cfg>>;
  static constexpr std::uint32_t TimeSteps = dr::misc::TimeSteps<Cfg>;
  static constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;
  static constexpr std::uint32_t NumQuantities = dr::misc::NumQuantities<Cfg>;
  using Points = real[NumPaddedPoints];

  static constexpr double StaticFriction = 0.6;
  static constexpr double DynamicFriction = 0.2;
  static constexpr double CriticalSlip = 0.05;
  static constexpr double Cohesion = 1e6;
  static constexpr double EtaP = 8.1e6;
  static constexpr double EtaS = 4.68e6;
  /// the share of the plus side in the admittances
  static constexpr double SharePlus = 0.4;
  static constexpr double InitialNormalStress = -20e6;
  static constexpr double InitialTraction = 9e6;
  /// the time (s) that a run takes, and a period of the waves
  static constexpr double End = 0.12;
  static constexpr double Period = 0.16;

  /// The normal stress of the waves at a point: a pull, then a push. It does not reach the initial
  /// normal stress at a fourth of the points, and exceeds it by up to its fourfold at the others.
  static double amplitude(std::uint32_t point) { return 20e6 * (0.75 + 0.5 * (point % 8)); }
  static double waveNormalStress(std::uint32_t point, double time) {
    return amplitude(point) * std::sin(2 * std::numbers::pi * time / Period);
  }

  alignas(Alignment) real sourceStress[1][6][NumPaddedPoints]{};
  alignas(Alignment) Points sourcePressure[1]{};
  alignas(Alignment) Points onset[1]{};
  alignas(Alignment) Points riseTime[1]{};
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
  alignas(Alignment) Points tensileStrength[1]{};
  alignas(Alignment) Points bondDistance[1]{};
  alignas(Alignment) Points gapPressureLoss[1]{};
  alignas(Alignment) Points gapPressureLossWidth[1]{};
  alignas(Alignment) Points gap[1]{};
  alignas(Alignment) Points opening[1]{};
  alignas(Alignment) Points openingRate[1]{};
  alignas(Alignment) double openingEnergy[1][NumPaddedPoints]{};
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

  /// the displacement of the minus side relative to the plus side that the imposed states leave,
  /// along the normal of the fault (m)
  std::vector<double> displacement;
  /// the widest gap of every point so far (m)
  std::vector<double> widestGap;

  static void fill(Points& points, double value) {
    std::fill(std::begin(points), std::end(points), static_cast<real>(value));
  }

  /// A face that opens if `mayOpen`, or has no such thing as an opening.
  explicit Face(bool mayOpen) : displacement(NumPaddedPoints), widestGap(NumPaddedPoints) {
    fill(sourceStress[0][dr::misc::quantity_indices::N], InitialNormalStress);
    fill(sourceStress[0][dr::misc::quantity_indices::T1], InitialTraction);
    fill(onset[0], -1);
    fill(cohesion[0], -Cohesion);
    fill(staticFriction[0], StaticFriction);
    fill(dynamicFriction[0], DynamicFriction);
    fill(criticalSlip[0], CriticalSlip);
    fill(forcedRuptureTime[0], 1e9);
    fill(mu[0], StaticFriction);
    fill(bondDistance[0], CriticalSlip);
    fill(gapPressureLossWidth[0], 1);

    impAndEta.etaS = static_cast<real>(EtaS);
    impAndEta.invEtaS = static_cast<real>(1 / EtaS);
    impAndEta.etaP = static_cast<real>(EtaP);
    impAndEta.invZs = static_cast<real>(SharePlus / EtaS);
    impAndEta.invZsNeig = static_cast<real>((1 - SharePlus) / EtaS);
    impAndEta.invZp = static_cast<real>(SharePlus / EtaP);
    impAndEta.invZpNeig = static_cast<real>((1 - SharePlus) / EtaP);
    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      // without a coupling of the directions
      constexpr std::size_t Count = tensor::eta<Cfg>::Shape[0];
      for (std::size_t i = 0; i < Count; ++i) {
        const double eta = i == 0 ? EtaP : EtaS;
        impedanceMatrices.impedance[i * Count + i] = static_cast<real>(SharePlus / eta);
        impedanceMatrices.impedanceNeig[i * Count + i] = static_cast<real>((1 - SharePlus) / eta);
        impedanceMatrices.eta[i * Count + i] = static_cast<real>(eta);
      }
    }

    DRParameters parameters{};
    parameters.healingThreshold = -1;
    parameters.stateResampling = StateResampling::None;
    data.drParameters = dr::FrictionLawParameters<real>(parameters);
    data.drParameters.sourceCount = 1;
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
    if (mayOpen) {
      data.tensileStrength = tensileStrength;
      data.bondDistance = bondDistance;
      data.gapPressureLoss = gapPressureLoss;
      data.gapPressureLossWidth = gapPressureLossWidth;
      data.gap = gap;
      data.opening = opening;
      data.openingRate = openingRate;
      data.openingEnergy = openingEnergy;
    }
    std::fill(std::begin(ruptureTimePending[0]), std::end(ruptureTimePending[0]), true);
    std::fill(std::begin(dynStressTimePending[0]), std::end(dynStressTimePending[0]), true);
    args.data = &data;
  }

  Face(const Face&) = delete;
  Face(Face&&) = delete;
  auto operator=(const Face&) -> Face& = delete;
  auto operator=(Face&&) -> Face& = delete;
  ~Face() = default;

  /// Computes `steps` steps up to the time End, with `scale` times the waves: at all points at
  /// once, or at one after the other as the threads of a device.
  template <RangeType Type>
  void run(std::uint32_t steps, double scale = 1) {
    using namespace dr::misc::quantity_indices;
    const double timestep = End / steps;
    const auto [timePoints, timeWeights] = quadrature::shiftedGaussLegendre(TimeSteps, 0, timestep);
    args.setTimePoints(dr::friction_law::FrictionSolver::computeDeltaT<Cfg>(timePoints),
                       timeWeights.data());
    for (std::uint32_t step = 0; step < steps; ++step) {
      const double start = step * timestep;
      args.fullUpdateTime = static_cast<real>(start);
      for (std::uint32_t i = 0; i < TimeSteps; ++i) {
        for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
          qInterpolated[0][i][N * NumPaddedPoints + point] =
              static_cast<real>(scale * waveNormalStress(point, start + timePoints[i]));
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
      for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
        displacement[point] +=
            static_cast<double>(imposedStateMinus[0][U * NumPaddedPoints + point]) -
            static_cast<double>(imposedStatePlus[0][U * NumPaddedPoints + point]);
        widestGap[point] = std::max(widestGap[point], static_cast<double>(gap[0][point]));
      }
    }
  }
};

/// The gap of a point during a pull and a push.
struct History {
  double widest{};
  double opening{};
  double atEnd{};
};

/// The history of the gap at the point `point`, from many small steps: the tension that a gap g
/// takes is min(`pressureLoss` g / `width`, `pressureLoss`).
template <typename Cfg>
History historyOf(std::uint32_t point, double pressureLoss, double width) {
  using TestFace = Face<Cfg>;
  constexpr std::size_t Steps = 200000;
  constexpr double H = TestFace::End / Steps;
  History history{};
  double gap = 0;
  const auto rate = [&](double time, double at) {
    return (TestFace::InitialNormalStress + TestFace::waveNormalStress(point, time) -
            std::min(pressureLoss * at / width, pressureLoss)) /
           TestFace::EtaP;
  };
  for (std::size_t i = 0; i < Steps; ++i) {
    const double time = i * H;
    const double middle = std::max(gap + H / 2 * rate(time, gap), 0.0);
    const double next = std::max(gap + H * rate(time + H / 2, middle), 0.0);
    history.opening += std::max(next - gap, 0.0);
    gap = next;
    history.widest = std::max(history.widest, gap);
  }
  history.atEnd = gap;
  return history;
}

/// a face that opens and closes, against the solution in small steps
template <typename Cfg, RangeType Type>
void checkHistory(double pressureLoss, double width) {
  using TestFace = Face<Cfg>;
  constexpr std::uint32_t Steps = 400;
  constexpr std::uint32_t NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  TestFace face(true);
  TestFace::fill(face.gapPressureLoss[0], pressureLoss);
  TestFace::fill(face.gapPressureLossWidth[0], width);
  face.template run<Type>(Steps);

  constexpr auto Eps = static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
  std::uint32_t opened = 0;
  for (std::uint32_t point = 0; point < NumPoints; ++point) {
    CAPTURE(point);
    const auto history = historyOf<Cfg>(point, pressureLoss, width);
    opened += history.widest > 0 ? 1 : 0;
    // of the first order at the start and at the end of an opening, that is, relative to the gap,
    // in the share of a step in its duration
    const double tolerance = 2e-3 * (history.widest + 1e-3);
    CHECK(std::abs(face.widestGap[point] - history.widest) <= tolerance);
    CHECK(std::abs(face.opening[0][point] - history.opening) <= tolerance);
    CHECK(std::abs(face.gap[0][point] - history.atEnd) <= tolerance);
    if (history.widest == 0) {
      CHECK(face.widestGap[point] == 0);
      CHECK(face.opening[0][point] == 0);
    } else {
      // the opening breaks the contacts as slip does
      CHECK(history.widest > TestFace::CriticalSlip / 10);
      CHECK(face.gap[0][point] == 0);
      CHECK(face.ruptureTime[0][point] > 0);
    }
    // the gap is what the imposed states move the two sides apart
    CHECK(std::abs(face.displacement[point] - face.gap[0][point]) <=
          Steps * TestFace::TimeSteps * Eps * (history.opening + 1e-3));
  }
  // both kinds of points are there
  CHECK(opened > 0);
  CHECK(opened < NumPoints);
}

/// an impedance with a coupling between all of its directions, in the share `coupling` of the
/// largest one that leaves it positive definite
template <typename Cfg>
dr::ImpedanceMatrices<Cfg> coupledImpedance(double coupling, double angle) {
  constexpr double Diagonal[3]{8.1e6, 4.4e6, 5.1e6};
  // of a unit vector along the fault
  const double along[2]{std::cos(angle), std::sin(angle)};
  dr::ImpedanceMatrices<Cfg> matrices{};
  for (std::size_t i = 0; i < 3; ++i) {
    matrices.eta[i * 3 + i] = static_cast<Real<Cfg>>(Diagonal[i]);
  }
  for (std::size_t i = 0; i < 2; ++i) {
    const auto entry = coupling * along[i] * std::sqrt(Diagonal[0] * Diagonal[i + 1]);
    matrices.eta[i + 1] = matrices.eta[(i + 1) * 3] = static_cast<Real<Cfg>>(entry);
  }
  return matrices;
}

} // namespace faultopening

TEST_CASE_TEMPLATE("The gap of a fault meets one of its two conditions" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::OpeningSolution;
  using dr::friction_law::solveOpening;
  using dr::friction_law::UncoupledPoint;
  using dr::friction_law::opening::bondShare;
  using dr::friction_law::opening::Gap;
  constexpr auto Eps = static_cast<double>(std::numeric_limits<RealT>::epsilon());
  constexpr double Eta = 8.1e6;
  constexpr double Duration = 2e-4;

  SUBCASE("What is left of the bond") {
    CHECK(bondShare<RealT>(0, 0, 0.5) == 1);
    CHECK(bondShare<RealT>(0.125, 0.125, 0.5) == 0.5);
    CHECK(bondShare<RealT>(0.5, 0, 0.5) == 0);
    CHECK(bondShare<RealT>(3, 1, 0.5) == 0);
    CHECK(bondShare<RealT>(3, 1, std::numeric_limits<RealT>::infinity()) == 1);
  }

  SUBCASE("Under all loads") {
    std::size_t openCount = 0;
    std::size_t closedCount = 0;
    for (const double width : {0.0, 1e-7, 1e-4, 0.03, 2.0}) {
      for (const double bond : {0.0, 3e6}) {
        for (const double loss : {0.0, 2e6}) {
          for (const double lossWidth : {1e-3, 1.0}) {
            const Gap<RealT> gap{.width = static_cast<RealT>(width),
                                 .duration = static_cast<RealT>(Duration),
                                 .bond = static_cast<RealT>(bond),
                                 .pressureLoss = static_cast<RealT>(loss),
                                 .pressureLossWidth = static_cast<RealT>(lossWidth)};
            // those at which the gap just closes, and what surrounds them
            const double closing = -Eta * width / Duration;
            for (const double load : {-6e8,
                                      -5e7,
                                      -1e3,
                                      0.0,
                                      1e3,
                                      2.9e6,
                                      3.1e6,
                                      6e7,
                                      closing + bond - 1e5,
                                      closing + bond + 1e5}) {
              CAPTURE(width);
              CAPTURE(bond);
              CAPTURE(loss);
              CAPTURE(lossWidth);
              CAPTURE(load);
              OpeningSolution<RealT> solution{};
              const UncoupledPoint<RealT> point{.stick = static_cast<RealT>(load),
                                                .eta = static_cast<RealT>(Eta)};
              solveOpening(gap, point, solution);
              const double rate = solution.rate;
              const double after = width + rate * Duration;
              const double stress = load - Eta * rate;
              // rounding of the stress from the load and the rate, and of the gap
              const double roundingStress =
                  20 * Eps * (std::abs(load) + Eta * std::abs(rate) + loss);
              const double roundingWidth = 20 * Eps * (width + std::abs(rate) * Duration);
              if (solution.isOpen) {
                ++openCount;
                CHECK(after >= -roundingWidth);
                const double tension = bond + std::min(loss * after / lossWidth, loss);
                CHECK(std::abs(stress - tension) <=
                      roundingStress + loss / lossWidth * roundingWidth);
                CHECK(static_cast<double>(gap.tensionAt(static_cast<RealT>(after))) ==
                      doctest::Approx(tension).epsilon(20 * Eps));
              } else {
                ++closedCount;
                CHECK(std::abs(after) <= roundingWidth);
                CHECK(stress <= bond + roundingStress);
              }
            }
          }
        }
      }
    }
    CHECK(openCount > 100);
    CHECK(closedCount > 50);
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR FaultOpening takes the friction off an open point" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultOpeningOfPoints) {
  if constexpr (!dr::HasPoreFluid<Cfg>) {
    using namespace faultopening;
    using dr::friction_law::FrictionLawContext;
    using dr::friction_law::openFault;
    using dr::friction_law::opening::NoContact;
    using TestFace = Face<Cfg>;
    using real = Real<Cfg>;
    static constexpr bool IsCoupled =
        model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic;
    constexpr double Duration = 2e-4;
    constexpr double Bond = 3e6;
    constexpr double Loss = 2e6;
    constexpr double LossWidth = 1e-3;

    // the direction in which a coupled point slides is that of an iteration (see
    // AnisotropicSlipRate.t.h)
    const auto eps = static_cast<double>(std::numeric_limits<real>::epsilon());
    std::uint32_t openCount = 0;
    std::uint32_t closedCount = 0;

    const auto checkRange = [&](auto range, double coupling, std::uint32_t variant) {
      constexpr RangeType Type = decltype(range)::value;
      TestFace face(true);
      if constexpr (IsCoupled) {
        face.impedanceMatrices = coupledImpedance<Cfg>(coupling, 0.7 * variant);
      }
      std::fill(std::begin(face.args.timeWeights),
                std::end(face.args.timeWeights),
                static_cast<real>(Duration));
      // the pressure of the fluid that fills the gaps, which counts as a load of the points
      const double gapPressure = variant % 2 == 1 ? -3e7 : 0;
      face.data.drParameters.gapPressure = static_cast<real>(gapPressure);
      // the loads, the gaps and the bonds of the points, all combinations of a few
      const auto stickAt = [&](std::uint32_t point) {
        return 1e6 * (-12 + 5.0 * ((point + variant) % 7));
      };
      const auto widthAt = [&](std::uint32_t point) {
        return (point / 2 + variant) % 3 == 0 ? 1e-4 : 0.0;
      };
      const auto shareAt = [&](std::uint32_t point) { return point % 3 == 0 ? 1.0 : 0.25; };
      const auto lossAt = [&](std::uint32_t point) { return point % 5 < 2 ? Loss : 0.0; };
      const auto tractionAt = [&](std::uint32_t point) { return 1.5e6 * ((point * 3) % 5); };
      const auto angleAt = [&](std::uint32_t point) { return 1.1 * point + variant; };
      for (std::uint32_t point = 0; point < TestFace::NumPaddedPoints; ++point) {
        face.gap[0][point] = static_cast<real>(widthAt(point));
        face.opening[0][point] = static_cast<real>(widthAt(point));
        face.tensileStrength[0][point] = static_cast<real>(Bond);
        face.gapPressureLoss[0][point] = static_cast<real>(lossAt(point));
        face.gapPressureLossWidth[0][point] = static_cast<real>(LossWidth);
        // together with the opening, this slip leaves the bond the share
        face.accumulatedSlip[0][point] =
            static_cast<real>((1 - shareAt(point)) * TestFace::CriticalSlip - widthAt(point));
      }

      for (std::uint32_t first = 0;
           first < (Type == RangeType::CPU ? 1 : TestFace::NumPaddedPoints);
           ++first) {
        FrictionLawContext<Cfg, Type> ctx{};
        ctx.pointIndex = first;
        ctx.data = &face.data;
        ctx.args = &face.args;
        dr::friction_law::forEachPoint(ctx, [&](std::uint32_t point) {
          ctx.strengthNormalStress[point] = static_cast<real>(stickAt(point) + gapPressure);
          ctx.faultStresses.normalStress[point] =
              static_cast<real>(stickAt(point) + gapPressure - TestFace::InitialNormalStress);
          ctx.faultStresses.traction1[point] =
              static_cast<real>(tractionAt(point) * std::cos(angleAt(point)));
          ctx.faultStresses.traction2[point] =
              static_cast<real>(tractionAt(point) * std::sin(angleAt(point)));
        });
        openFault(ctx, 0, static_cast<real>(0));

        dr::friction_law::forEachPoint<false>(ctx, [&](std::uint32_t point) {
          CAPTURE(point);
          CAPTURE(coupling);
          CAPTURE(variant);
          const double width = widthAt(point);
          const double rate = face.openingRate[0][point];
          const double after = face.gap[0][point];
          const double share = shareAt(point);
          const bool isOpen = ctx.strengthNormalStress[point] == NoContact<real>;

          // the slip of this sub-step without friction, under what is left of the cohesion if the
          // point is open; and the normal stress that it leaves
          const real traction1 = ctx.faultStresses.traction1[point];
          const real traction2 = ctx.faultStresses.traction2[point];
          dr::friction_law::common::SlipRateSolution<Cfg> slip{};
          dr::friction_law::common::solveSlipRate<Cfg>(
              face.impAndEta,
              face.impedanceMatrices,
              traction1,
              traction2,
              dr::misc::magnitude(traction1, traction2),
              dr::friction_law::FaultStrength<real>{
                  .atRest = static_cast<real>(TestFace::Cohesion * share), .slope = 0},
              dr::friction_law::nrd::NoDamping{},
              slip);
          // what an opening rate takes off the normal stress and off the shear tractions, and a
          // slip rate off the normal stress
          const auto eta = [&]() -> std::array<double, 3> {
            if constexpr (IsCoupled) {
              const auto* matrix = face.impedanceMatrices.eta;
              return {matrix[0], matrix[1], matrix[2]};
            } else {
              return {TestFace::EtaP, 0, 0};
            }
          }();
          const double etaNormal = eta[0];
          const double shear =
              tractionAt(point) + std::abs(rate) * (std::abs(eta[1]) + std::abs(eta[2]));
          CHECK(std::abs(traction1 - (tractionAt(point) * std::cos(angleAt(point)) -
                                      eta[1] * rate)) <= 10 * eps * shear);
          CHECK(std::abs(traction2 - (tractionAt(point) * std::sin(angleAt(point)) -
                                      eta[2] * rate)) <= 10 * eps * shear);
          const double ofSlip =
              slip.slipRate * (eta[1] * slip.direction1 + eta[2] * slip.direction2);
          const double stress = stickAt(point) - etaNormal * rate - ofSlip;
          const double tolerance =
              100 * eps *
                  (std::abs(stickAt(point)) + std::abs(gapPressure) + etaNormal * std::abs(rate)) +
              (IsCoupled ? 1e-3 * coupling * shear : 0);

          // the change of the normal stress is that of the opening, whatever it is for the strength
          CHECK(ctx.faultStresses.normalStress[point] ==
                doctest::Approx(stickAt(point) + gapPressure - TestFace::InitialNormalStress -
                                etaNormal * rate)
                    .epsilon(20 * eps)
                    .scale(1e7));
          CHECK(ctx.openingRate[point] == static_cast<real>(std::max(rate, 0.0)));
          CHECK(face.opening[0][point] ==
                doctest::Approx(width + std::max(rate, 0.0) * Duration).epsilon(10 * eps));
          if (isOpen) {
            ++openCount;
            CHECK(ctx.cohesionShare[point] == doctest::Approx(share).epsilon(20 * eps));
            CHECK(after == doctest::Approx(width + rate * Duration).epsilon(20 * eps).scale(width));
            const double tension =
                Bond * share + std::min(lossAt(point) * after / LossWidth, lossAt(point));
            CHECK(std::abs(stress - tension) <= tolerance);
          } else {
            ++closedCount;
            CHECK(ctx.cohesionShare[point] == 1);
            CHECK(after == 0);
            CHECK(rate == doctest::Approx(-width / Duration).epsilon(10 * eps));
            CHECK(ctx.strengthNormalStress[point] ==
                  doctest::Approx(stickAt(point) + gapPressure - etaNormal * rate)
                      .epsilon(20 * eps)
                      .scale(1e7));
            CHECK(stress <= Bond * share + tolerance);
          }
        });
      }
    };

    for (const double coupling : {0.0, 0.1, 0.5}) {
      if (!IsCoupled && coupling > 0) {
        break;
      }
      for (std::uint32_t variant = 0; variant < 5; ++variant) {
        checkRange(std::integral_constant<RangeType, RangeType::CPU>(), coupling, variant);
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
        // not in SYCL, whose work items need a device, nor with icx (see StrengthFit.t.h)
        checkRange(std::integral_constant<RangeType, RangeType::GPU>(), coupling, variant);
#endif
      }
    }
    CHECK(openCount > 0);
    CHECK(closedCount > 0);
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR FaultOpening opens and closes a fault again" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultOpeningHistory) {
  if constexpr (!dr::HasPoreFluid<Cfg>) {
    using namespace faultopening;
    checkHistory<Cfg, RangeType::CPU>(0, 1);
    checkHistory<Cfg, RangeType::CPU>(10e6, 0.02);
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
    checkHistory<Cfg, RangeType::GPU>(0, 1);
    checkHistory<Cfg, RangeType::GPU>(10e6, 0.02);
#endif
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR FaultOpening leaves a fault under compression as it is" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultOpeningNowhere) {
  if constexpr (!dr::HasPoreFluid<Cfg>) {
    using namespace faultopening;
    using TestFace = Face<Cfg>;
    // the waves take off up to 85 % of the compression, which makes the points slip
    constexpr double Scale = 0.2;
    constexpr std::uint32_t Steps = 60;
    TestFace face(true);
    TestFace reference(false);
    face.template run<RangeType::CPU>(Steps, Scale);
    reference.template run<RangeType::CPU>(Steps, Scale);

    CHECK(reference.accumulatedSlip[0][6] > 0.001);
    const auto same = [](const auto& left, const auto& right) {
      return std::equal(std::begin(left[0]), std::end(left[0]), std::begin(right[0]));
    };
    CHECK(same(face.accumulatedSlip, reference.accumulatedSlip));
    CHECK(same(face.slip1, reference.slip1));
    CHECK(same(face.slipRate, reference.slipRate));
    CHECK(same(face.traction1, reference.traction1));
    CHECK(same(face.mu, reference.mu));
    CHECK(same(face.ruptureTime, reference.ruptureTime));
    CHECK(same(face.dynStressTime, reference.dynStressTime));
    CHECK(same(face.imposedStatePlus, reference.imposedStatePlus));
    CHECK(same(face.imposedStateMinus, reference.imposedStateMinus));
    for (std::uint32_t point = 0; point < TestFace::NumPaddedPoints; ++point) {
      CHECK(face.gap[0][point] == 0);
      CHECK(face.opening[0][point] == 0);
      CHECK(face.openingRate[0][point] == 0);
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR FaultOpening adds up the work of the normal stress" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultOpeningEnergy) {
  if constexpr (!dr::HasPoreFluid<Cfg>) {
    using namespace dr::misc::quantity_indices;
    using faultopening::RangeType;
    using TestFace = faultopening::Face<Cfg>;
    using real = Real<Cfg>;
    constexpr std::uint32_t TimeSteps = TestFace::TimeSteps;
    constexpr std::uint32_t NumPaddedPoints = TestFace::NumPaddedPoints;
    constexpr double Area = 30;
    static constexpr bool IsCoupled =
        model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic;

    TestFace face(true);
    alignas(Alignment) real minus[TimeSteps][tensor::QInterpolated<Cfg>::size()]{};
    alignas(Alignment) real spaceWeights[kernels::NumSpaceQuadraturePoints<Cfg>]{};
    std::fill(std::begin(spaceWeights), std::end(spaceWeights), static_cast<real>(0.02));
    DRGodunovData<Cfg> godunovData{};
    godunovData.doubledSurfaceArea = Area;
    if constexpr (IsCoupled) {
      // the shear tractions of both sides contribute, too
      for (std::uint32_t i = 0; i < 3; ++i) {
        godunovData.tractionPlusMatrix[i] = static_cast<real>(i == 0 ? TestFace::SharePlus : 0.1);
        godunovData.tractionMinusMatrix[i] =
            static_cast<real>(i == 0 ? 1 - TestFace::SharePlus : -0.2);
      }
    }
    double expected[NumPaddedPoints]{};
    for (std::uint32_t time = 0; time < TimeSteps; ++time) {
      face.args.timeWeights[time] = static_cast<real>(1e-3 * (time + 1));
      for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
        const double normalPlus = 1e6 * (3 + time);
        const double normalMinus = 1e6 * (1 + 0.1 * point);
        const double shearPlus = 2e6;
        const double shearMinus = 3e6 * time;
        const double openingRate = 0.3 + 0.01 * point - 0.1 * time;
        const auto set = [&](real* unknowns, std::uint32_t quantity, double value) {
          unknowns[quantity * NumPaddedPoints + point] = static_cast<real>(value);
        };
        set(face.qInterpolated[0][time], N, normalPlus);
        set(face.qInterpolated[0][time], T1, shearPlus);
        set(face.qInterpolated[0][time], U, 1);
        set(face.qInterpolated[0][time], V, 7);
        set(minus[time], N, normalMinus);
        set(minus[time], T1, shearMinus);
        set(minus[time], U, 1 + openingRate);
        const double ofShear = IsCoupled ? 0.1 * shearPlus - 0.2 * shearMinus : 0;
        const double stress =
            TestFace::SharePlus * normalPlus + (1 - TestFace::SharePlus) * normalMinus + ofShear;
        expected[point] -= 1e-3 * (time + 1) * 0.02 * Area * stress * openingRate;
      }
    }

    double onHost[NumPaddedPoints]{};
    double onDevice[NumPaddedPoints]{};
    dr::friction_law::common::computeOpeningEnergy<Cfg>(onHost,
                                                        face.qInterpolated[0],
                                                        minus,
                                                        face.impAndEta,
                                                        face.args.timeWeights,
                                                        spaceWeights,
                                                        godunovData);
    constexpr double Tolerance = 100 * static_cast<double>(std::numeric_limits<real>::epsilon());
    for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
      dr::friction_law::common::computeOpeningEnergy<Cfg, RangeType::GPU>(onDevice,
                                                                          face.qInterpolated[0],
                                                                          minus,
                                                                          face.impAndEta,
                                                                          face.args.timeWeights,
                                                                          spaceWeights,
                                                                          godunovData,
                                                                          point);
      CHECK(onHost[point] == doctest::Approx(expected[point]).epsilon(Tolerance).scale(100));
      CHECK(onDevice[point] == doctest::Approx(expected[point]).epsilon(Tolerance).scale(100));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(FaultOpeningOfPoints, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(FaultOpeningHistory, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(FaultOpeningNowhere, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(FaultOpeningEnergy, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTOPENING_T_H_
