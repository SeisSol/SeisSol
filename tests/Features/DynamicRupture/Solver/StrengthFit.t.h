// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHFIT_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHFIT_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/LinearSlipWeakening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/NoPorePressure.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/RateAndState.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/StrengthFit.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace strengthfit {

using dr::friction_law::StrengthFit;
using dr::friction_law::common::RangeType;
using dr::misc::StrengthNormalStress;

constexpr std::array<StrengthNormalStress, 2> Fits{StrengthNormalStress::Average,
                                                   StrengthNormalStress::Linear};
constexpr std::uint32_t WeightExponents = 3;

/// relative to values of around 10
template <typename Cfg>
constexpr double Tolerance = 1e3 * std::numeric_limits<Real<Cfg>>::epsilon();

/// One value for each entry of the arrays of a face, those that only pad them included.
template <typename Cfg>
using FacePoints = std::array<Real<Cfg>, dr::misc::NumPaddedPoints<Cfg>>;

/// The coordinates of a quadrature point of the reference face.
template <typename Cfg>
std::array<double, 2> pointOf(std::uint32_t point) {
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  return {points(point, 0), points(point, 1)};
}

/// A normal stress of the waves over the face, for each of the fused simulations: a linear function
/// and, with the factor `rough`, one that is not.
inline double waveStress(std::uint32_t simulation, std::array<double, 2> at, double rough) {
  const double factor = 1.0 + 0.125 * simulation;
  return factor * (-3.0 + 2.0 * at[0] - 5.0 * at[1]) +
         rough * std::sin(factor + 7.0 * at[0] + 11.0 * at[1] * at[1]);
}

/// The stresses of a sub-step: those of the waves from waveStress(), a third of it as the pressure
/// of the pore fluid, and those of the stress sources with other values at each point.
template <typename Cfg>
struct Stresses {
  FacePoints<Cfg> waveNormalStress{};
  FacePoints<Cfg> wavePressure{};
  FacePoints<Cfg> sourceNormalStress{};
  FacePoints<Cfg> sourcePressure{};

  explicit Stresses(double rough) {
    for (std::uint32_t index = 0; index < waveNormalStress.size(); ++index) {
      const auto point = index / Cfg::NumSimulations;
      const auto simulation = index % Cfg::NumSimulations;
      sourceNormalStress[index] = static_cast<Real<Cfg>>(-20.0 - 0.125 * index);
      sourcePressure[index] = static_cast<Real<Cfg>>(0.03125 * index);
      // the entries that pad the arrays hold something, too
      const double value = point < dr::misc::NumBoundaryGaussPoints<Cfg>
                               ? waveStress(simulation, pointOf<Cfg>(point), rough)
                               : 1000.0;
      waveNormalStress[index] = static_cast<Real<Cfg>>(value * 2.0 / 3.0);
      wavePressure[index] = static_cast<Real<Cfg>>(value / 3.0);
    }
  }

  [[nodiscard]] double source(std::size_t index) const {
    return static_cast<double>(sourceNormalStress[index]) + sourcePressure[index];
  }
  [[nodiscard]] double wave(std::size_t index) const {
    return static_cast<double>(waveNormalStress[index]) + wavePressure[index];
  }

  /// The average over the points of a simulation with the weights of the rule of the face.
  [[nodiscard]] double averageWave(std::uint32_t simulation) const {
    const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);
    double sum = 0;
    double weightSum = 0;
    for (std::uint32_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      sum += weights(point) * wave(point * Cfg::NumSimulations + simulation);
      weightSum += weights(point);
    }
    return sum / weightSum;
  }
};

/// Runs `body(ctx, pointIndex)` for all entries of a face with the given stresses, after the
/// friction solver has set the normal stress that the strength takes, and `prepare(ctx)`: for all
/// entries at once, or for one after the other as the threads of a device. These meet in the shared
/// memory of the face, so that there is a first round, in which they fill it.
template <RangeType Type, typename Cfg, typename PrepareT, typename BodyT>
void onFace(const Stresses<Cfg>& stresses,
            const StrengthFit<Cfg>& fit,
            dr::friction_law::FrictionLawData<Cfg>& data,
            const PrepareT& prepare,
            const BodyT& body) {
  constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;
  alignas(Alignment) Real<Cfg> sharedMemory[NumPaddedPoints]{};
  dr::friction_law::FrictionLawArgs<Cfg> args{};
  args.data = &data;
  args.strengthFit = fit;
  for (const bool isLastRound : {false, true}) {
    for (std::uint32_t range = 0; range < (Type == RangeType::CPU ? 1 : NumPaddedPoints); ++range) {
      dr::friction_law::FrictionLawContext<Cfg, Type> ctx{};
      ctx.pointIndex = range;
      ctx.data = &data;
      ctx.args = &args;
      ctx.sharedMemory = sharedMemory;
      dr::friction_law::forEachPoint(ctx, [&](std::uint32_t index) {
        ctx.faultStresses.normalStress[index] = stresses.waveNormalStress[index];
        ctx.faultStresses.fluidPressure[index] = stresses.wavePressure[index];
        ctx.initialStress.normalStress[index] = stresses.sourceNormalStress[index];
        ctx.initialStress.fluidPressure[index] = stresses.sourcePressure[index];
      });
      dr::friction_law::computeStrengthNormalStress(ctx);
      prepare(ctx);
      if (isLastRound) {
        dr::friction_law::forEachPoint(ctx, [&](std::uint32_t index) { body(ctx, index); });
      }
    }
  }
}

/// The normal stress that the strength takes at all entries of a face.
template <RangeType Type, typename Cfg>
FacePoints<Cfg> strengthNormalStress(const Stresses<Cfg>& stresses, const StrengthFit<Cfg>& fit) {
  FacePoints<Cfg> result{};
  dr::friction_law::FrictionLawData<Cfg> data;
  onFace<Type>(
      stresses,
      fit,
      data,
      [](const auto& /*ctx*/) {},
      [&](const auto& ctx, std::uint32_t index) {
        result[index] = ctx.strengthNormalStress[index];
      });
  return result;
}

template <RangeType Type, typename Cfg>
void checkAtThePoint() {
  const Stresses<Cfg> stresses(1.0);
  const auto fit = dr::friction_law::strengthFit<Cfg>(StrengthNormalStress::Point, 0);
  REQUIRE(!fit.exists());
  const auto result = strengthNormalStress<Type>(stresses, fit);
  for (std::size_t index = 0; index < result.size(); ++index) {
    CAPTURE(index);
    // to the last bit what the friction laws took before there was a choice
    CHECK(result[index] == stresses.sourceNormalStress[index] + stresses.waveNormalStress[index] +
                               stresses.sourcePressure[index] + stresses.wavePressure[index]);
  }
}

template <RangeType Type, typename Cfg>
void checkLinearFunctions() {
  const Stresses<Cfg> stresses(0.0);
  for (std::uint32_t exponent = 0; exponent < WeightExponents; ++exponent) {
    CAPTURE(exponent);
    const auto result = strengthNormalStress<Type>(
        stresses, dr::friction_law::strengthFit<Cfg>(StrengthNormalStress::Linear, exponent));
    for (std::uint32_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      for (std::uint32_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
        const auto index = point * Cfg::NumSimulations + simulation;
        CHECK(result[index] - stresses.source(index) ==
              AbsApprox(waveStress(simulation, pointOf<Cfg>(point), 0.0)).epsilon(Tolerance<Cfg>));
      }
    }
  }
}

template <RangeType Type, typename Cfg>
void checkAverage() {
  const Stresses<Cfg> stresses(4.0);
  const auto result = strengthNormalStress<Type>(
      stresses, dr::friction_law::strengthFit<Cfg>(StrengthNormalStress::Average, 0));
  for (std::size_t index = 0; index < result.size(); ++index) {
    CAPTURE(index);
    CHECK(result[index] - stresses.source(index) ==
          AbsApprox(stresses.averageWave(index % Cfg::NumSimulations)).epsilon(Tolerance<Cfg>));
  }
}

template <RangeType Type, typename Cfg>
void checkProjection() {
  for (const auto choice : Fits) {
    for (std::uint32_t exponent = 0; exponent < WeightExponents; ++exponent) {
      CAPTURE(exponent);
      const auto fit = dr::friction_law::strengthFit<Cfg>(choice, exponent);
      const Stresses<Cfg> stresses(4.0);
      const auto result = strengthNormalStress<Type>(stresses, fit);
      Stresses<Cfg> fitted(0.0);
      double largest = 0;
      for (std::size_t index = 0; index < result.size(); ++index) {
        fitted.waveNormalStress[index] =
            static_cast<Real<Cfg>>(result[index] - stresses.source(index));
        fitted.wavePressure[index] = 0;
        largest = std::max(largest, std::abs(fitted.wave(index)));
      }
      // the entries that only pad the arrays hold 1000 at first
      CHECK(largest < 100);
      const auto again = strengthNormalStress<Type>(fitted, fit);
      for (std::size_t index = 0; index < result.size(); ++index) {
        CAPTURE(index);
        CHECK(again[index] == AbsApprox(result[index]).epsilon(Tolerance<Cfg>));
      }
    }
  }
}

/// A face whose points are all compressed by the waves, but the linear fit is tensile at one.
template <RangeType Type, typename Cfg>
void checkTension() {
  constexpr auto NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg>;
  constexpr auto NumCorners = StrengthFit<Cfg>::NumCorners;
  for (std::uint32_t exponent = 0; exponent < WeightExponents; ++exponent) {
    CAPTURE(exponent);
    const auto fit = dr::friction_law::strengthFit<Cfg>(StrengthNormalStress::Linear, exponent);
    // the share of the value at `point` in the fit at the point `at`
    const auto share = [&](std::uint32_t at, std::uint32_t point) {
      double sum = 0;
      for (std::uint32_t corner = 0; corner < NumCorners; ++corner) {
        sum += static_cast<double>(fit.cornerWeights[at * NumCorners + corner]) *
               fit.matrix[point * NumCorners + corner];
      }
      return sum;
    };

    // the point at which a compression of the others lifts the fit the most
    std::uint32_t lifted = 0;
    double largest = 0;
    for (std::uint32_t at = 0; at < NumPoints; ++at) {
      double lift = 0;
      for (std::uint32_t point = 0; point < NumPoints; ++point) {
        lift -= std::min(share(at, point), 0.0);
      }
      if (lift > largest) {
        largest = lift;
        lifted = at;
      }
    }

    Stresses<Cfg> stresses(0.0);
    for (std::uint32_t index = 0; index < NumPoints * Cfg::NumSimulations; ++index) {
      const bool isLifting = share(lifted, index / Cfg::NumSimulations) < 0;
      stresses.waveNormalStress[index] = static_cast<Real<Cfg>>(isLifting ? -1.0 : -0.01);
      stresses.wavePressure[index] = 0;
    }
    const auto result = strengthNormalStress<Type>(stresses, fit);
    for (std::uint32_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const auto index = lifted * Cfg::NumSimulations + simulation;
      CHECK(result[index] - stresses.source(index) > 0.1);
    }
  }
}

/// Holds the normal stress that the friction laws take for their strength against the one that the
/// friction solver has set, and the strength of linear slip weakening against its formula.
template <RangeType Type, typename Cfg>
void checkLaws(StrengthNormalStress choice) {
  using namespace dr::friction_law;
  using SlipWeakening =
      LinearSlipWeakening<Cfg, NoSpecialization<Cfg>, NoPorePressure<Cfg>, Undamped<Cfg>>;
  using RateAndState = FastVelocityWeakeningLaw<Cfg, NoPorePressure<Cfg>>;
  constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;

  const Stresses<Cfg> stresses(4.0);
  const auto fit = dr::friction_law::strengthFit<Cfg>(choice, 1);
  const auto expected = strengthNormalStress<Type>(stresses, fit);

  alignas(Alignment) Real<Cfg> cohesion[1][NumPaddedPoints]{};
  alignas(Alignment) Real<Cfg> mu[1][NumPaddedPoints]{};
  alignas(Alignment) Real<Cfg> slipRateMagnitude[1][NumPaddedPoints]{};
  FrictionLawData<Cfg> data;
  data.cohesion = cohesion;
  data.mu = mu;
  data.slipRateMagnitude = slipRateMagnitude;
  for (std::uint32_t index = 0; index < NumPaddedPoints; ++index) {
    cohesion[0][index] = static_cast<Real<Cfg>>(-0.5 - 0.25 * index);
    mu[0][index] = static_cast<Real<Cfg>>(0.25 + 0.002 * index);
  }

  onFace<Type>(
      stresses,
      fit,
      data,
      [](auto& ctx) {
        SlipWeakening::calcNormalStress(
            ctx, typename NoPorePressure<Cfg>::template StepCoefficients<Type>{});
        SlipWeakening::calcStrengthHook(ctx, 0);
      },
      [&](auto& ctx, std::uint32_t index) {
        CAPTURE(index);
        CHECK(ctx.normalStressBuffer[index] ==
              doctest::Approx(expected[index]).epsilon(Tolerance<Cfg>));
        // (the entries that only pad the arrays are under tension, without a fit)
        const double normalStress = std::min(static_cast<double>(expected[index]), 0.0);
        CHECK(ctx.strengthBuffer[index] ==
              doctest::Approx(-cohesion[0][index] - mu[0][index] * normalStress)
                  .epsilon(Tolerance<Cfg>));
      });

  typename RateAndState::template Step<Type> step{};
  onFace<Type>(
      stresses,
      fit,
      data,
      [&](auto& ctx) { RateAndState::updateNormalStress(ctx, step); },
      [&](const auto& /*ctx*/, std::uint32_t index) {
        CAPTURE(index);
        CHECK(step.normalStressStick[index] ==
              doctest::Approx(expected[index]).epsilon(Tolerance<Cfg>));
        // (without slip and without a pressurization)
        CHECK(step.normalStress[index] ==
              doctest::Approx(std::min(static_cast<double>(expected[index]), 0.0))
                  .epsilon(Tolerance<Cfg>));
      });
}

/// Runs `check` for the range of the host and, where the host can take the place of the threads of
/// a device, for theirs.
template <typename CheckT>
void onBothRanges(const CheckT& check) {
  check.template operator()<RangeType::CPU>();
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
  // The threads of a face meet at barriers, which take the work item of the device in SYCL. And
  // icx 2024.2 reads from wrong addresses where it vectorizes the fit of a thread on the host: it
  // takes two indices of 32 bits for one of 64.
  check.template operator()<RangeType::GPU>();
#endif
}

} // namespace strengthfit

TEST_CASE_TEMPLATE_DEFINE("The strength takes the normal stress at the point by default" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthAtThePoint) {
  using namespace strengthfit;
  onBothRanges([]<RangeType Type> { checkAtThePoint<Type, Cfg>(); });

  // in an anisotropic medium, the normal stress depends on the slip rate at the point
  for (const auto choice : Fits) {
    CHECK(dr::friction_law::strengthFit<Cfg>(choice, 1).exists() == dr::CanFitNormalStress<Cfg>);
  }
}

TEST_CASE_TEMPLATE_DEFINE("The strength takes the normal stress from a polynomial over the face" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthFromFit) {
  using namespace strengthfit;
  if constexpr (dr::CanFitNormalStress<Cfg>) {
    SUBCASE("which keeps linear functions, and the stress sources at the point") {
      onBothRanges([]<RangeType Type> { checkLinearFunctions<Type, Cfg>(); });
    }
    SUBCASE("which averages with the weights of the rule") {
      onBothRanges([]<RangeType Type> { checkAverage<Type, Cfg>(); });
    }
    SUBCASE("which is its own fit, also at the entries that pad the arrays") {
      onBothRanges([]<RangeType Type> { checkProjection<Type, Cfg>(); });
    }
    SUBCASE("which can be tensile where the waves compress every point") {
      // hence the friction laws have to cut off the tension of the fit, not that of the points
      onBothRanges([]<RangeType Type> { checkTension<Type, Cfg>(); });
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("The friction laws take the normal stress of the strength" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthOfLaws) {
  using namespace strengthfit;
  for (const auto choice :
       {StrengthNormalStress::Point, StrengthNormalStress::Average, StrengthNormalStress::Linear}) {
    onBothRanges([&]<RangeType Type> { checkLaws<Type, Cfg>(choice); });
  }
}

// The fault output computes the fit from the degrees of freedom of the cells: it takes the values
// of the fit at the corners of the face as functions of them.
TEST_CASE_TEMPLATE_DEFINE("The fault output has the normal stress of the strength" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthOfOutput) {
  using namespace strengthfit;

  // the shared face is side 0 of the first cell, and another one of the second
  constexpr std::size_t Side = 0;
  const geometry::AffineTransform plus(std::array<CoordinateT, 4>{CoordinateT{0.0, 0.0, 0.0},
                                                                  CoordinateT{0.3, 2.0, 0.1},
                                                                  CoordinateT{1.5, 0.2, 0.0},
                                                                  CoordinateT{0.4, 0.5, -1.7}});
  const geometry::AffineTransform minus(std::array<CoordinateT, 4>{CoordinateT{0.9, 0.7, 2.1},
                                                                   CoordinateT{0.0, 0.0, 0.0},
                                                                   CoordinateT{1.5, 0.2, 0.0},
                                                                   CoordinateT{0.3, 2.0, 0.1}});

  CHECK(
      dr::getStrengthFitFunctions<Cfg>(StrengthNormalStress::Point, 0, Side, plus, minus).empty());

  // the field of a cell with some degrees of freedom, from the values of the basis functions
  const auto field = [](const auto& functions, double phase) {
    double sum = 0;
    for (std::size_t i = 0; i < functions.size(); ++i) {
      sum += functions[i] * std::cos(phase + 2.0 * i);
    }
    return sum;
  };

  for (const auto choice : Fits) {
    for (std::uint32_t exponent = 0; exponent < WeightExponents; ++exponent) {
      CAPTURE(exponent);
      const auto functions = dr::getStrengthFitFunctions<Cfg>(choice, exponent, Side, plus, minus);
      if (!dr::CanFitNormalStress<Cfg>) {
        CHECK(functions.empty());
        continue;
      }
      REQUIRE(functions.size() == StrengthFit<Cfg>::NumCorners);

      FacePoints<Cfg> plusValues{};
      FacePoints<Cfg> minusValues{};
      for (std::uint32_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
        const auto at = pointOf<Cfg>(point);
        const auto position = plus.refToSpace(geometry::ReferenceFaceMap(Side).faceToCell(
            geometry::ReferenceFaceMap::FaceVectorT(at[0], at[1])));
        const auto atPoint = dr::getPlusMinusBasisFunctions<Cfg>(
            {position(0), position(1), position(2)}, plus, minus);
        plusValues[point * Cfg::NumSimulations] =
            static_cast<Real<Cfg>>(field(atPoint.plusSide, 0.0));
        minusValues[point * Cfg::NumSimulations] =
            static_cast<Real<Cfg>>(field(atPoint.minusSide, 1.0));
      }
      const auto fit = dr::friction_law::strengthFit<Cfg>(choice, exponent);
      const auto plusCorners = fit.corners(plusValues.data(), 0);
      const auto minusCorners = fit.corners(minusValues.data(), 0);
      for (std::size_t corner = 0; corner < functions.size(); ++corner) {
        CAPTURE(corner);
        CHECK(field(functions[corner].plusSide, 0.0) ==
              AbsApprox(plusCorners.values[corner]).epsilon(Tolerance<Cfg>));
        CHECK(field(functions[corner].minusSide, 1.0) ==
              AbsApprox(minusCorners.values[corner]).epsilon(Tolerance<Cfg>));
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(StrengthAtThePoint, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(StrengthFromFit, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(StrengthOfLaws, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(StrengthOfOutput, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHFIT_T_H_
