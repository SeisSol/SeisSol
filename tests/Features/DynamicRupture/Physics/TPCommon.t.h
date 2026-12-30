// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "TestHelper.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace tptest {

namespace tp = seissol::dr::friction_law::tp;
namespace misc = seissol::dr::misc;

/// The grid is a runtime parameter now, so every property has to hold at whatever count the
/// parameter file names -- not only at the default.
inline const std::vector<std::size_t>& counts() {
  static const std::vector<std::size_t> Values = {
      2, 3, 8, 17, 32, misc::DefaultTpGridPoints, 100, 257};
  return Values;
}

/**
 * The peak of the standard normal density. The inverse transform of the Gaussian shear-zone
 * spectrum has to reproduce exactly this at z = 0.
 */
const double GaussianPeak = 1.0 / std::sqrt(2.0 * M_PI);

} // namespace tptest

// ---------------------------------------------------------------------------
// GridPoints
// ---------------------------------------------------------------------------

TEST_CASE("DR TPCommon GridPoints" * doctest::test_suite("dynamicrupture")) {
  using namespace tptest;

  SUBCASE("As long as the count says") {
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      const tp::GridPoints<double> gridPoints(count);
      CHECK(gridPoints.size() == count);
      CHECK(gridPoints.data().size() == count);
    }
  }

  SUBCASE("Strictly increasing and positive") {
    for (const std::size_t count : counts()) {
      const tp::GridPoints<double> gridPoints(count);
      for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(gridPoints[i] > 0.0);
        if (i > 0) {
          CHECK(gridPoints[i] > gridPoints[i - 1]);
        }
      }
    }
  }

  SUBCASE("A geometric progression of ratio exp(TpLogDz)") {
    // the logarithmic grid of Noda & Lapusta (2010), eq. (14). The quadrature weights in
    // InverseFourierCoefficients assume exactly this spacing.
    const double ratio = std::exp(misc::TpLogDz);
    for (const std::size_t count : counts()) {
      const tp::GridPoints<double> gridPoints(count);
      for (std::size_t i = 1; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(gridPoints[i] / gridPoints[i - 1] == doctest::Approx(ratio).epsilon(1e-14));
      }
    }
  }

  SUBCASE("Anchored at TpMaxWaveNumber, whatever the count") {
    // the count is a runtime parameter, so the grid has to end at the same wave number for every
    // one of them and simply resolve it more or less finely. A count baked into the exponent
    // instead would leave the largest wave number of a 32-point grid at 2e-3 and take every
    // derived quantity with it.
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      const tp::GridPoints<double> gridPoints(count);
      CHECK(gridPoints[count - 1] == doctest::Approx(misc::TpMaxWaveNumber));
      CHECK(gridPoints[0] ==
            doctest::Approx(misc::TpMaxWaveNumber *
                            std::exp(-misc::TpLogDz * static_cast<double>(count - 1))));
    }
  }

  SUBCASE("data() exposes the same values") {
    for (const std::size_t count : counts()) {
      const tp::GridPoints<double> gridPoints(count);
      const auto& values = gridPoints.data();
      for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(values[i] == gridPoints[i]);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// InverseFourierCoefficients
// ---------------------------------------------------------------------------

TEST_CASE("DR TPCommon InverseFourierCoefficients" * doctest::test_suite("dynamicrupture")) {
  using namespace tptest;
  const double norm = std::sqrt(2.0 / M_PI);

  SUBCASE("As long as the count says") {
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      CHECK(tp::InverseFourierCoefficients<double>(count).size() == count);
    }
  }

  SUBCASE("Interior weights are sqrt(2/pi) l_i TpLogDz") {
    // dl = l dlog(l) on a logarithmic grid, so the trapezoidal weight carries a factor l
    for (const std::size_t count : counts()) {
      const tp::GridPoints<double> gridPoints(count);
      const tp::InverseFourierCoefficients<double> coefficients(count);
      for (std::size_t i = 1; i + 1 < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(coefficients[i] == doctest::Approx(norm * gridPoints[i] * misc::TpLogDz));
      }
    }
  }

  SUBCASE("Boundary weights are special-cased") {
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      const tp::GridPoints<double> gridPoints(count);
      const tp::InverseFourierCoefficients<double> coefficients(count);
      CHECK(coefficients[0] == doctest::Approx(norm * gridPoints[0] * (1.0 + misc::TpLogDz)));
      if (count > 1) {
        CHECK(coefficients[count - 1] ==
              doctest::Approx(norm * gridPoints[count - 1] * 0.5 * misc::TpLogDz));
      }
    }
  }

  SUBCASE("All weights positive") {
    for (const std::size_t count : counts()) {
      const tp::InverseFourierCoefficients<double> coefficients(count);
      for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(coefficients[i] > 0.0);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// meanDecay
// ---------------------------------------------------------------------------

TEST_CASE("DR TPCommon a shear zone that takes in fluid at a constant rate" *
          doctest::test_suite("dynamicrupture")) {
  using namespace tptest;
  // With the profile exp(-y^2 / (2 w^2)) of the rate, the pressure in the middle falls to the share
  // (sqrt(1 + 2 x) - 1) / x of what it would without a flow, after the time t = x w^2 / alpha.
  for (const std::size_t count : {misc::DefaultTpGridPoints, 100U}) {
    CAPTURE(count);
    const tp::GridPoints<double> gridPoints(count);
    const tp::InverseFourierCoefficients<double> coefficients(count);
    for (const double x : {0.0, 1e-9, 1e-3, 0.1, 1.0, 10.0, 100.0}) {
      CAPTURE(x);
      double share = 0;
      for (std::size_t i = 0; i < count; ++i) {
        const double squared = gridPoints[i] * gridPoints[i];
        share += coefficients[i] * std::exp(-0.5 * squared) *
                 tp::meanDecay(x * squared, std::expm1(-x * squared));
      }
      CHECK(share == doctest::Approx(2 / (std::sqrt(1 + 2 * x) + 1)).epsilon(1e-6));
    }
  }
}

// ---------------------------------------------------------------------------
// GaussianHeatSource
// ---------------------------------------------------------------------------

TEST_CASE("DR TPCommon GaussianHeatSource" * doctest::test_suite("dynamicrupture")) {
  using namespace tptest;

  SUBCASE("As long as the count says") {
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      CHECK(tp::GaussianHeatSource<double>(count).size() == count);
    }
  }

  SUBCASE("Equals exp(-l^2/2) / sqrt(2 pi)") {
    for (const std::size_t count : counts()) {
      const tp::GridPoints<double> gridPoints(count);
      const tp::GaussianHeatSource<double> heatSource(count);
      for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        const double expected =
            std::exp(-0.5 * gridPoints[i] * gridPoints[i]) / std::sqrt(2.0 * M_PI);
        CHECK(heatSource[i] == doctest::Approx(expected));
      }
    }
  }

  SUBCASE("Decreasing, bounded by the Gaussian peak") {
    for (const std::size_t count : counts()) {
      const tp::GaussianHeatSource<double> heatSource(count);
      for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(count);
        CAPTURE(i);
        CHECK(heatSource[i] > 0.0);
        CHECK(heatSource[i] <= GaussianPeak);
        if (i > 0) {
          CHECK(heatSource[i] <= heatSource[i - 1]);
        }
      }
    }
  }

  SUBCASE("The far end has decayed by exp(-l^2/2) at TpMaxWaveNumber") {
    for (const std::size_t count : counts()) {
      CAPTURE(count);
      const tp::GaussianHeatSource<double> heatSource(count);
      CHECK(heatSource[count - 1] ==
            doctest::Approx(std::exp(-0.5 * misc::TpMaxWaveNumber * misc::TpMaxWaveNumber) *
                            GaussianPeak));
    }
  }

  SUBCASE("A fine grid starts at the peak") {
    // the smallest wave number of the default grid is 2e-7, so the spectrum is still flat there
    const tp::GaussianHeatSource<double> heatSource(misc::DefaultTpGridPoints);
    CHECK(heatSource[0] == doctest::Approx(GaussianPeak));
  }
}

// ---------------------------------------------------------------------------
// the discretisation as a whole
// ---------------------------------------------------------------------------

TEST_CASE("DR TPCommon inverse transform reproduces the Gaussian peak" *
          doctest::test_suite("dynamicrupture")) {
  using namespace tptest;
  // The weights implement the inverse cosine transform of Noda & Lapusta (2010),
  //     Theta(z) = sqrt(2/pi) int_0^inf Theta_hat(l) cos(l z) dl,
  // discretised on the logarithmic grid, dl = l TpLogDz. With the Gaussian shear-zone spectrum
  // Theta_hat(l) = exp(-l^2/2) / sqrt(2 pi) this evaluates at z = 0 to
  //     sum_i c_i h_i = 1 / sqrt(2 pi) = 0.39894228...
  //
  // This one number ties the grid, the quadrature weights and the heat source together, and it is
  // the sharpest check available on the discretisation: changing TpLogDz or TpMaxWaveNumber without
  // re-deriving the weights breaks it at once. It is also what says how many grid points a run
  // actually needs, which is now a parameter.
  const auto quadrature = [](std::size_t count) {
    const tp::InverseFourierCoefficients<double> coefficients(count);
    const tp::GaussianHeatSource<double> heatSource(count);
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
      sum += coefficients[i] * heatSource[i];
    }
    return sum;
  };

  SUBCASE("At the default count") {
    // measured with the current constants: 4.1e-9 relative
    CHECK(quadrature(misc::DefaultTpGridPoints) == doctest::Approx(GaussianPeak).epsilon(1e-7));
  }

  SUBCASE("Converging as the count grows") {
    // the grid ends at TpMaxWaveNumber for every count, so a larger count refines the spacing
    // rather than extending the range, and the quadrature has to improve monotonically far enough
    // to make a parameter worth having
    const double coarse = std::abs(quadrature(20) / GaussianPeak - 1.0);
    const double medium = std::abs(quadrature(40) / GaussianPeak - 1.0);
    const double fine = std::abs(quadrature(misc::DefaultTpGridPoints) / GaussianPeak - 1.0);
    CAPTURE(coarse);
    CAPTURE(medium);
    CAPTURE(fine);
    CHECK(medium < coarse);
    CHECK(fine < medium);
  }

  SUBCASE("A count too small to resolve the spectrum is visibly wrong") {
    // which is the other half of making it a parameter: the error has to be there to be seen
    CHECK(std::abs(quadrature(8) / GaussianPeak - 1.0) > 1e-3);
  }
}

TEST_CASE_TEMPLATE("DR TPCommon in working precision" * doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace tptest;
  // The tables are built in double and stored in the precision of the configuration they serve.
  // The pressurization divides the coefficients by the half width of the shear zone and multiplies
  // the heat source by tau V, so neither table may arrive as a subnormal.
  const auto count = static_cast<std::size_t>(misc::DefaultTpGridPoints);
  const tp::GridPoints<T> gridPoints(count);
  const tp::InverseFourierCoefficients<T> coefficients(count);
  const tp::GaussianHeatSource<T> heatSource(count);

  SUBCASE("No underflow or overflow in the stored tables") {
    for (std::size_t i = 0; i < count; ++i) {
      CAPTURE(i);
      CHECK(std::isnormal(gridPoints[i]));
      CHECK(std::isnormal(coefficients[i]));
      CHECK(std::isnormal(heatSource[i]));
    }
  }

  SUBCASE("The quadrature identity survives the narrowing") {
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
      sum += static_cast<double>(coefficients[i]) * static_cast<double>(heatSource[i]);
    }
    // measured: 4.1e-9 relative in double precision, 3.9e-9 in single precision
    CHECK(sum == doctest::Approx(GaussianPeak).epsilon(1e-5));
  }
}

// ---------------------------------------------------------------------------
// spectralStep
// ---------------------------------------------------------------------------

namespace tptest {

/// The two rates and the width of a step, and its tp::SpectralStep to 18 digits, from an evaluation
/// in 60 digits.
struct StepSample {
  double thermalRate{};
  double hydraulicRate{};
  double deltaT{};
  tp::SpectralStep<double> step{};
};

inline std::vector<StepSample> stepSamples() {
  // thermalRate, hydraulicRate, deltaT, and the thermalDecay, hydraulicDecay, thermalResponse and
  // hydraulicResponse of the step
  static const std::vector<std::array<double, 7>> Rows = {
      // the diffusivities of TPV105, and a shear zone of 5 mm: the wavenumbers 1, 0.01 and 10 over
      // its half width
      {0.04,
       16,
       5e-4,
       -1.99998000013333267e-5,
       -7.96808516293936966e-3,
       4.99995000033333167e-4,
       4.98000336023686487e-4},
      {4e-6,
       1.6e-3,
       5e-4,
       -1.999999998e-9,
       -7.99999680000085333e-7,
       4.999999995e-4,
       4.99999799500053467e-4},
      {4,
       1600,
       5e-4,
       -1.99800133266693324e-3,
       -5.50671035882778409e-1,
       4.99500333166733311e-4,
       3.43780096835909446e-4},
      // heat is conducted better than the fluid flows
      {16,
       0.04,
       5e-4,
       -7.96808516293936966e-3,
       -1.99998000013333267e-5,
       4.98005322683710604e-4,
       4.98000336023686487e-4},
      // equal rates, and nearly equal ones
      {16,
       16,
       5e-4,
       -7.96808516293936966e-3,
       -7.96808516293936966e-3,
       4.98005322683710604e-4,
       4.96015957418530315e-4},
      {1600,
       1600,
       5e-4,
       -5.50671035882778409e-1,
       -5.50671035882778409e-1,
       3.44169397426736505e-4,
       2.24664482058610796e-4},
      {16,
       16.000001,
       5e-4,
       -7.96808516293936966e-3,
       -7.96808565895532695e-3,
       4.98005322683710604e-4,
       4.96015957294526326e-4},
      {1.000000001,
       1,
       0.5,
       -3.93469340590631906e-1,
       -3.93469340287366576e-1,
       3.93469340197162566e-1,
       3.03265329780500379e-1},
      // no conduction, no flow, and neither
      {0, 16, 5e-4, 0, -7.96808516293936966e-3, 5e-4, 4.98005322683710604e-4},
      {16, 0, 5e-4, -7.96808516293936966e-3, 0, 4.98005322683710604e-4, 4.98005322683710604e-4},
      {0, 0, 5e-4, 0, 0, 5e-4, 5e-4},
      // a step that leaves nothing of the state
      {20,
       30,
       1,
       -9.99999997938846378e-1,
       -9.99999999999906424e-1,
       4.99999998969423189e-2,
       2.06106004620886943e-10},
  };
  std::vector<StepSample> samples;
  samples.reserve(Rows.size());
  for (const auto& row : Rows) {
    samples.push_back({.thermalRate = row[0],
                       .hydraulicRate = row[1],
                       .deltaT = row[2],
                       .step = {.thermalDecay = row[3],
                                .hydraulicDecay = row[4],
                                .thermalResponse = row[5],
                                .hydraulicResponse = row[6]}});
  }
  return samples;
}

/// The transforms of the temperature and of the pressure at one wavenumber, and their advance over
/// a step with the heating `heating`, as the solver does it.
template <typename RealT>
struct Mode {
  RealT theta{};
  RealT pressure{};

  void
      advance(const tp::SpectralStep<RealT>& step, RealT thermalRate, RealT heating, RealT lambda) {
    const RealT rate = heating - thermalRate * theta;
    theta += rate * step.thermalResponse;
    pressure += pressure * step.hydraulicDecay + lambda * rate * step.hydraulicResponse;
  }
};

} // namespace tptest

TEST_CASE_TEMPLATE("DR TPCommon spectralStep" * doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using namespace tptest;
  constexpr auto Eps = static_cast<double>(std::numeric_limits<RealT>::epsilon());

  SUBCASE("Against reference values") {
    for (const auto& sample : stepSamples()) {
      CAPTURE(sample.thermalRate);
      CAPTURE(sample.hydraulicRate);
      const auto step = tp::spectralStep(static_cast<RealT>(sample.thermalRate),
                                         static_cast<RealT>(sample.hydraulicRate),
                                         static_cast<RealT>(sample.deltaT));
      // the decays to their last digits, and the responses to those of the width of the step
      const auto deviation = [](RealT value, double expected) {
        return std::abs(static_cast<double>(value) - expected);
      };
      CHECK(deviation(step.thermalDecay, sample.step.thermalDecay) <=
            4 * Eps * std::abs(sample.step.thermalDecay));
      CHECK(deviation(step.hydraulicDecay, sample.step.hydraulicDecay) <=
            4 * Eps * std::abs(sample.step.hydraulicDecay));
      CHECK(deviation(step.thermalResponse, sample.step.thermalResponse) <=
            4 * Eps * sample.deltaT);
      CHECK(deviation(step.hydraulicResponse, sample.step.hydraulicResponse) <=
            4 * Eps * sample.deltaT);
    }
  }

  SUBCASE("A step is as good as many") {
    // the heating being constant, a step is exact whatever its width
    constexpr RealT Heating = 4;
    constexpr RealT Lambda = 1e5;
    constexpr std::size_t Parts = 64;
    for (const auto& sample : stepSamples()) {
      CAPTURE(sample.thermalRate);
      CAPTURE(sample.hydraulicRate);
      const auto thermalRate = static_cast<RealT>(sample.thermalRate);
      const auto hydraulicRate = static_cast<RealT>(sample.hydraulicRate);
      const auto deltaT = static_cast<RealT>(sample.deltaT);

      Mode<RealT> once{.theta = 0.1, .pressure = 2e3};
      once.advance(
          tp::spectralStep(thermalRate, hydraulicRate, deltaT), thermalRate, Heating, Lambda);
      Mode<RealT> often{.theta = 0.1, .pressure = 2e3};
      const auto part = tp::spectralStep(thermalRate, hydraulicRate, deltaT / Parts);
      for (std::size_t i = 0; i < Parts; ++i) {
        often.advance(part, thermalRate, Heating, Lambda);
      }
      CHECK(std::abs(often.theta - once.theta) <= Parts * Eps * 0.2);
      CHECK(std::abs(often.pressure - once.pressure) <= Parts * Eps * 2e4);
    }
  }

  SUBCASE("The steady state is one") {
    // where the conduction takes what the heating brings, neither of the two changes any more, also
    // not by the rounding of very many steps
    constexpr RealT ThermalRate = 16;
    constexpr RealT Heating = 4.7;
    constexpr RealT Lambda = 1e5;
    const auto step = tp::spectralStep<RealT>(ThermalRate, 1600, 5e-4);
    Mode<RealT> mode{.theta = Heating / ThermalRate, .pressure = 0};
    for (std::size_t i = 0; i < 100000; ++i) {
      mode.advance(step, ThermalRate, Heating, Lambda);
    }
    CHECK(std::abs(mode.theta * ThermalRate / Heating - 1) <= 4 * Eps);
    CHECK(std::abs(mode.pressure) <= 4 * Eps * Lambda * mode.theta);
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_T_H_
