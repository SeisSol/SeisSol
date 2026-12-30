// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/LinearSlipWeakening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/NoPorePressure.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>

namespace seissol::unit_test {

namespace stateresampling {

using dr::friction_law::common::RangeType;
using initializer::parameters::DRParameters;
using initializer::parameters::StateResampling;

template <typename Cfg>
constexpr std::uint32_t NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;

/// One value for each point of a face.
template <typename Cfg>
using FacePoints = std::array<Real<Cfg>, dr::misc::NumPaddedPoints<Cfg>>;

/// Runs `body(ctx)` for a face with the data `data`: for all of its points at once, or for one
/// after the other as the threads of a device. These meet in the shared memory of the face, so that
/// there is a first round, in which they fill it; what `body` finds in the second one counts.
template <typename Cfg, RangeType Type, typename BodyT>
void onFace(const dr::friction_law::FrictionLawData<Cfg>& data, const BodyT& body) {
  constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;
  alignas(Alignment) Real<Cfg> sharedMemory[NumPaddedPoints]{};
  dr::friction_law::FrictionLawArgs<Cfg> args;
  args.data = &data;
  args.resampleMatrix = init::resample<Cfg>::Values;
  for (std::uint32_t round = 0; round < 2; ++round) {
    for (std::uint32_t range = 0; range < (Type == RangeType::CPU ? 1 : NumPaddedPoints); ++range) {
      dr::friction_law::FrictionLawContext<Cfg, Type> ctx{};
      ctx.pointIndex = range;
      ctx.data = &data;
      ctx.args = &args;
      ctx.sharedMemory = sharedMemory;
      body(ctx);
    }
  }
}

template <typename Cfg>
dr::friction_law::FrictionLawData<Cfg> lawData(StateResampling resampling) {
  DRParameters parameters{};
  parameters.stateResampling = resampling;
  dr::friction_law::FrictionLawData<Cfg> data;
  data.drParameters = dr::FrictionLawParameters<Real<Cfg>>(parameters);
  return data;
}

/// What linear slip weakening adds to the slip for the slip rate `slipRate`.
template <typename Cfg, RangeType Type>
FacePoints<Cfg> resampledSlipRate(StateResampling resampling, const FacePoints<Cfg>& slipRate) {
  using namespace dr::friction_law;
  alignas(Alignment) Real<Cfg> values[dr::misc::NumPaddedPoints<Cfg>]{};
  std::copy(slipRate.begin(), slipRate.end(), std::begin(values));

  FacePoints<Cfg> result{};
  onFace<Cfg, Type>(lawData<Cfg>(resampling), [&](FrictionLawContext<Cfg, Type>& ctx) {
    alignas(Alignment) PointValues<Cfg, Type> resampled{};
    NoSpecialization<Cfg>::resampleSlipRate(ctx, values, resampled);
    forEachPoint(ctx, [&](std::uint32_t point) { result[point] = resampled[point]; });
  });
  return result;
}

/// The state variable of fast velocity weakening after a step that changes it from `before` by
/// `change`.
template <typename Cfg, RangeType Type>
FacePoints<Cfg> resampledState(StateResampling resampling,
                               const FacePoints<Cfg>& before,
                               const FacePoints<Cfg>& change) {
  using namespace dr::friction_law;
  alignas(Alignment) Real<Cfg> state[1][dr::misc::NumPaddedPoints<Cfg>]{};
  auto data = lawData<Cfg>(resampling);
  data.stateVariable = state;

  FacePoints<Cfg> result{};
  onFace<Cfg, Type>(data, [&](FrictionLawContext<Cfg, Type>& ctx) {
    forEachPoint(ctx, [&](std::uint32_t point) {
      state[0][point] = before[point];
      ctx.stateVariableBuffer[point] = change[point];
    });
    FastVelocityWeakeningLaw<Cfg, NoPorePressure<Cfg>>::resampleStateVar(ctx);
    forEachPoint(ctx, [&](std::uint32_t point) { result[point] = state[0][point]; });
  });
  return result;
}

template <typename Cfg, RangeType Type>
void check() {
  using real = Real<Cfg>;
  constexpr double Tolerance = 1e3 * static_cast<double>(std::numeric_limits<real>::epsilon());
  const auto resample = resampledSlipRate<Cfg, Type>;

  // a face that slips at the first half of its points and rests at the others, each of the fused
  // simulations at a rate of its own
  FacePoints<Cfg> slipRate{};
  for (std::uint32_t point = 0; point < NumPoints<Cfg> / 2; ++point) {
    slipRate[point] = static_cast<real>(point % Cfg::NumSimulations + 1);
  }
  FacePoints<Cfg> uniform{};
  uniform.fill(3);

  const auto projected = resample(StateResampling::Full, slipRate);
  const auto projectedAgain = resample(StateResampling::Full, projected);
  const auto projectedUniform = resample(StateResampling::Full, uniform);
  const auto unchanged = resample(StateResampling::None, slipRate);

  FacePoints<Cfg> before{};
  FacePoints<Cfg> change{};
  for (std::uint32_t point = 0; point < NumPoints<Cfg>; ++point) {
    before[point] = static_cast<real>(0.4 + 0.001 * point);
    change[point] = static_cast<real>(-0.1) * slipRate[point];
  }
  const auto projectedState = resampledState<Cfg, Type>(StateResampling::Full, before, change);
  const auto unchangedState = resampledState<Cfg, Type>(StateResampling::None, before, change);

  std::array<double, Cfg::NumSimulations> largestShare{};
  for (std::uint32_t point = 0; point < NumPoints<Cfg>; ++point) {
    CAPTURE(point);
    // a projection, which keeps constants
    CHECK(projectedAgain[point] == doctest::Approx(projected[point]).epsilon(Tolerance));
    CHECK(projectedUniform[point] == doctest::Approx(3).epsilon(Tolerance));
    CHECK(projectedState[point] ==
          doctest::Approx(before[point] - 0.1 * projected[point]).epsilon(Tolerance));

    // each point on its own
    CHECK(unchanged[point] == slipRate[point]);
    CHECK(unchangedState[point] == before[point] + change[point]);

    if (slipRate[point] == 0) {
      const auto simulation = point % Cfg::NumSimulations;
      largestShare[simulation] =
          std::max(largestShare[simulation],
                   static_cast<double>(std::abs(projected[point])) / (simulation + 1));
    }
  }
  // points at rest take a share of the slip of the others
  for (const double share : largestShare) {
    CHECK(share > 0.05);
  }
}

} // namespace stateresampling

TEST_CASE("Friction laws resample their state by default" * doctest::test_suite("dynamicrupture")) {
  using namespace stateresampling;
  CHECK(dr::FrictionLawParameters<double>().resampleState);
  CHECK(dr::FrictionLawParameters<double>(DRParameters{}).resampleState);

  DRParameters parameters{};
  parameters.stateResampling = StateResampling::None;
  CHECK_FALSE(dr::FrictionLawParameters<double>(parameters).resampleState);
}

TEST_CASE_TEMPLATE_DEFINE("The state of a friction law with and without resampling" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StateWithResampling) {
  stateresampling::check<Cfg, stateresampling::RangeType::CPU>();
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
  // not in SYCL, whose barriers need a device, nor with icx (see StrengthFit.t.h)
  stateresampling::check<Cfg, stateresampling::RangeType::GPU>();
#endif
}

TEST_CASE_TEMPLATE_APPLY(StateWithResampling, DynamicRuptureConfigs);

} // namespace seissol::unit_test
