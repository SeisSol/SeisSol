// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/LinearSlipWeakening.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Kernels/Precision.h"
#include "Solver/MultipleSimulations.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>

namespace seissol::unit_test {

namespace resampletest {

using initializer::parameters::DRParameters;
using initializer::parameters::StateResampling;
using Points = std::array<real, dr::misc::NumPaddedPoints>;

constexpr std::size_t NumSims = multisim::NumSimulations;
constexpr std::size_t NumPoints = dr::misc::NumBoundaryGaussPoints * NumSims;
constexpr real Epsilon = 1e3 * std::numeric_limits<real>::epsilon();

/// A face that slips at the first half of its points, and rests at the others; each of the fused
/// simulations at a rate of its own.
inline Points partlySlipping() {
  Points values{};
  for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints / 2; ++point) {
    for (std::size_t sim = 0; sim < NumSims; ++sim) {
      values[point * NumSims + sim] = static_cast<real>(sim + 1);
    }
  }
  return values;
}

/// What linear slip weakening adds to the slip for a slip rate.
inline Points resampledSlipRate(StateResampling resampling, const Points& slipRate) {
  DRParameters parameters{};
  parameters.stateResampling = resampling;
  const dr::friction_law::cpu::NoSpecialization law(&parameters);

  alignas(Alignment) real input[dr::misc::NumPaddedPoints]{};
  alignas(Alignment) real output[dr::misc::NumPaddedPoints]{};
  std::copy(slipRate.begin(), slipRate.end(), std::begin(input));
  law.resampleSlipRate(output, input);

  Points result{};
  std::copy(std::begin(output), std::end(output), result.begin());
  return result;
}

/// Fast velocity weakening on one face, with its state variable in reach.
class FastLawWithState
    : public dr::friction_law::cpu::FastVelocityWeakeningLaw<dr::friction_law::cpu::NoTP> {
  public:
  explicit FastLawWithState(DRParameters* parameters)
      : dr::friction_law::cpu::FastVelocityWeakeningLaw<dr::friction_law::cpu::NoTP>(parameters) {
    this->stateVariable_ = &state;
  }

  alignas(Alignment) real state[dr::misc::NumPaddedPoints]{};
};

/// The state variable of fast velocity weakening after a step that takes it from one value to
/// another.
inline Points
    resampledState(StateResampling resampling, const Points& before, const Points& after) {
  DRParameters parameters{};
  parameters.stateResampling = resampling;
  FastLawWithState law(&parameters);
  std::copy(before.begin(), before.end(), std::begin(law.state));
  law.resampleStateVar(after, 0);

  Points result{};
  std::copy(std::begin(law.state), std::end(law.state), result.begin());
  return result;
}

} // namespace resampletest

TEST_CASE("Full resampling of the state is a projection which keeps constants") {
  using namespace resampletest;
  const auto once = resampledSlipRate(StateResampling::Full, partlySlipping());
  const auto twice = resampledSlipRate(StateResampling::Full, once);

  Points uniform{};
  std::fill_n(uniform.begin(), NumPoints, static_cast<real>(3));
  const auto uniformOnce = resampledSlipRate(StateResampling::Full, uniform);

  for (std::size_t i = 0; i < NumPoints; ++i) {
    CAPTURE(i);
    CHECK(twice[i] == AbsApprox(once[i]).epsilon(Epsilon).delta(Epsilon));
    CHECK(uniformOnce[i] == AbsApprox(static_cast<real>(3)).epsilon(Epsilon));
  }
}

TEST_CASE("Full resampling of the state gives points at rest a share of the slip of the others") {
  using namespace resampletest;
  const auto slipRate = partlySlipping();
  const auto once = resampledSlipRate(StateResampling::Full, slipRate);
  for (std::size_t sim = 0; sim < NumSims; ++sim) {
    real largest = 0;
    for (std::size_t i = sim; i < NumPoints; i += NumSims) {
      if (slipRate[i] == 0) {
        largest = std::max(largest, std::abs(once[i]));
      }
    }
    CAPTURE(sim);
    CHECK(largest > static_cast<real>(0.05) * static_cast<real>(sim + 1));
  }
}

TEST_CASE("Without resampling of the state each point keeps its own slip") {
  using namespace resampletest;
  const auto slipRate = partlySlipping();
  const auto once = resampledSlipRate(StateResampling::None, slipRate);
  for (std::size_t i = 0; i < NumPoints; ++i) {
    CAPTURE(i);
    CHECK(once[i] == slipRate[i]);
  }
}

TEST_CASE("Fast velocity weakening resamples its state variable as told") {
  using namespace resampletest;
  const auto slipRate = partlySlipping();
  Points before{};
  Points after{};
  for (std::size_t i = 0; i < NumPoints; ++i) {
    before[i] = static_cast<real>(0.4);
    after[i] = static_cast<real>(0.4) - static_cast<real>(0.1) * slipRate[i];
  }
  const auto none = resampledState(StateResampling::None, before, after);
  const auto full = resampledState(StateResampling::Full, before, after);
  const auto share = resampledSlipRate(StateResampling::Full, slipRate);
  for (std::size_t i = 0; i < NumPoints; ++i) {
    CAPTURE(i);
    CHECK(none[i] == after[i]);
    CHECK(full[i] ==
          AbsApprox(static_cast<real>(0.4) - static_cast<real>(0.1) * share[i]).epsilon(Epsilon));
  }
}

} // namespace seissol::unit_test
