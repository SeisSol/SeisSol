// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_RELAXATION_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_RELAXATION_T_H_

#include <doctest.h>

#include "WavePropagation/Output/AttenuationReport.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Relaxation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace relaxation {

using physics::FrequencyBand;
using physics::QualityFactor;
using physics::Relaxation;

/// two decades around 1 Hz
constexpr FrequencyBand Band{.central = 1.0, .ratio = 100.0};

/// M / M_U at the angular frequency `omega`, by the definition of the generalized Maxwell body.
inline std::complex<double> modulus(const Relaxation& relaxation, double omega) {
  std::complex<double> result = 1;
  for (std::size_t mech = 0; mech < relaxation.frequencies.size(); ++mech) {
    const double relaxing = relaxation.frequencies[mech];
    result -= relaxation.coefficients[mech] * relaxing / std::complex<double>(relaxing, omega);
  }
  return result;
}

inline model::ViscoElasticMaterial<3> solid() {
  model::ViscoElasticMaterial<3> material;
  material.rho = 2700.0;
  material.mu = 3.24e10;
  material.lambda = 3.24e10;
  return material;
}

} // namespace relaxation

TEST_CASE("The quality factor grows with a power of the frequency from the transition on" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  const auto hertz = [](double frequency) { return 2 * std::numbers::pi * frequency; };

  const QualityFactor quality{.quality = 50, .exponent = 0.6, .transition = 2};
  CHECK(quality.at(hertz(0.01)) == 50);
  CHECK(quality.at(hertz(1.99)) == 50);
  CHECK(quality.at(hertz(20)) == doctest::Approx(50 * std::pow(10, 0.6)).epsilon(1e-14));

  // and stays exactly the same without an exponent
  const QualityFactor constant{.quality = 50};
  CHECK(constant.at(hertz(1000)) == 50);
}

TEST_CASE("The frequencies of a band are equidistant in their logarithms" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  const auto frequencies = FrequencyBand{.central = 2, .ratio = 10000}.frequencies(5);
  REQUIRE(frequencies.size() == 5);
  for (std::size_t i = 0; i < 5; ++i) {
    CHECK(frequencies[i] ==
          doctest::Approx(2 * std::numbers::pi * 0.02 * std::pow(10, i)).epsilon(1e-13));
  }
  CHECK(FrequencyBand{.central = 2, .ratio = 10000}.frequencies(1) ==
        std::vector<double>{4 * std::numbers::pi});
}

TEST_CASE("The relaxation follows a quality factor that grows with the frequency" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  // the largest deviation in the band by the exponent, for three mechanisms (see
  // docs/attenuation.rst)
  for (const auto& expected : {std::pair{0.0, 0.051},
                               std::pair{0.2, 0.051},
                               std::pair{0.4, 0.069},
                               std::pair{0.6, 0.093},
                               std::pair{0.8, 0.146}}) {
    const QualityFactor target{.quality = 50, .exponent = expected.first, .transition = 1};
    CAPTURE(target.exponent);
    const auto fitted = Relaxation::fit(3, target, Band);
    REQUIRE(fitted.coefficients.size() == 3);
    CHECK(std::ranges::min(fitted.coefficients) > 0);

    const auto omegas = Band.frequencies(200);
    double largest = 0;
    for (const auto omega : omegas) {
      const auto complexModulus = modulus(fitted, omega);
      const double quality = complexModulus.real() / complexModulus.imag();
      CHECK(fitted.quality(omega) == doctest::Approx(quality).epsilon(1e-12));
      largest = std::max(largest, std::abs(quality / target.at(omega) - 1));
    }
    CHECK(largest < expected.second);
    CHECK(largest > 0.8 * expected.second);
    CHECK(fitted.deviation(target, omegas) == doctest::Approx(largest).epsilon(1e-10));
  }
}

TEST_CASE("No mechanism of a relaxation adds energy to the waves" * doctest::test_suite("model")) {
  using namespace relaxation;
  std::size_t idle = 0;
  for (const std::size_t mechanisms : {1, 2, 3, 5, 6, 8}) {
    for (const double ratio : {10.0, 100.0, 1000.0, 10000.0}) {
      for (const double exponent : {0.0, 0.4, 0.8, 1.0, 1.5}) {
        CAPTURE(mechanisms);
        CAPTURE(ratio);
        CAPTURE(exponent);
        const auto fitted = Relaxation::fit(
            mechanisms,
            {.quality = 20, .exponent = exponent, .transition = 1 / std::sqrt(ratio)},
            {.central = 1, .ratio = ratio});
        CHECK(std::ranges::min(fitted.coefficients) >= 0);
        CHECK(std::ranges::max(fitted.coefficients) > 0);
        idle += static_cast<std::size_t>(std::ranges::count(fitted.coefficients, 0.0));
      }
    }
  }
  CHECK(idle > 50);

  // It costs little of the fit where many mechanisms share a narrow band.
  const auto deviation = [](std::size_t mechanisms, const QualityFactor& target) {
    return Relaxation::fit(mechanisms, target, Band).deviation(target, Band.frequencies(200));
  };
  CHECK(deviation(8, {.quality = 50}) < 0.022);
  CHECK(deviation(6, {.quality = 50, .exponent = 0.6, .transition = 1}) < 0.086);
}

TEST_CASE("The unrelaxed modulus gives the waves the phase velocity of the given one" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  constexpr double Rho = 2700;
  constexpr double Modulus = 3.24e10;
  const auto fitted = Relaxation::fit(3, {.quality = 20, .exponent = 0.5, .transition = 0.5}, Band);
  for (const double frequency : {0.1, 1.0, 7.0}) {
    CAPTURE(frequency);
    const double omega = 2 * std::numbers::pi * frequency;
    const auto complexModulus = fitted.unrelaxedModulus(Modulus, omega) * modulus(fitted, omega);
    CHECK(1 / std::real(std::sqrt(Rho / complexModulus)) ==
          doctest::Approx(std::sqrt(Modulus / Rho)).epsilon(1e-12));
  }
}

TEST_CASE("A solid whose quality factors grow with the frequency relaxes with both of them" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  auto material = solid();
  material.qp = 80;
  material.qs = 40;
  material.qpExponent = 0.3;
  material.qsExponent = 0.6;
  material.qTransition = 0.8;
  physics::fitAttenuation(material, Band.central, Band.ratio);
  CHECK(material.attenuationWellPosed());

  const auto waves = material.attenuatedWaves();
  REQUIRE(waves.size() == 2);
  const auto omegas = Band.frequencies(100);
  // by the moduli and their defects, as the equations take them
  const std::array<double, 2> unrelaxed{material.lambda + 2 * material.mu, material.mu};
  for (const auto omega : omegas) {
    std::array<std::complex<double>, 2> moduli{unrelaxed[0], unrelaxed[1]};
    for (std::size_t mech = 0; mech < 3; ++mech) {
      const auto share = material.omega[mech] / std::complex<double>(material.omega[mech], omega);
      moduli[0] -= (material.getDeltaLambda(mech) + 2 * material.getDeltaMu(mech)) * share;
      moduli[1] -= material.getDeltaMu(mech) * share;
    }
    for (std::size_t kind = 0; kind < 2; ++kind) {
      const double quality = moduli[kind].real() / moduli[kind].imag();
      CHECK(waves[kind].relaxation.quality(omega) == doctest::Approx(quality).epsilon(1e-10));
      CHECK(quality == doctest::Approx(waves[kind].target.at(omega)).epsilon(0.12));
    }
  }
  CHECK(waves[0].target.at(omegas.back()) ==
        doctest::Approx(80 * std::pow(10 / 0.8, 0.3)).epsilon(1e-12));
  CHECK(waves[1].target.at(omegas.back()) ==
        doctest::Approx(40 * std::pow(10 / 0.8, 0.6)).epsilon(1e-12));
}

TEST_CASE("Waves without a quality factor lose nothing" * doctest::test_suite("model")) {
  using namespace relaxation;
  // as from a material file with the parameters of an elastic solid
  auto material = solid();
  const auto before = material;
  physics::fitAttenuation(material, Band.central, Band.ratio);
  CHECK(material.mu == before.mu);
  CHECK(material.lambda == before.lambda);
  for (std::size_t mech = 0; mech < 3; ++mech) {
    CHECK(material.omega[mech] > 0);
    CHECK(material.getDeltaMu(mech) == 0);
    CHECK(material.getDeltaBulk(mech) == 0);
  }
  CHECK(material.attenuationWellPosed());

  // a mechanism that gives energy back is none
  material.theta[1][2] = 1e8;
  material.theta[1][0] = material.theta[1][1] + material.theta[1][2];
  CHECK_FALSE(material.attenuationWellPosed());
}

TEST_CASE("The mean material of a cell has the mean attenuation" * doctest::test_suite("model")) {
  using namespace relaxation;
  std::vector<model::ViscoElasticMaterial<3>> samples(2, solid());
  samples[0].qp = 60;
  samples[0].qs = 30;
  samples[0].qpExponent = 0.2;
  samples[0].qsExponent = 0.4;
  samples[0].qTransition = 1;
  samples[1].qp = 100;
  samples[1].qs = 50;
  samples[1].qpExponent = 0.6;
  samples[1].qsExponent = 0.8;
  samples[1].qTransition = 3;
  samples[0].mechanisms.values.fill(0.01);
  samples[1].mechanisms.values.fill(0.05);
  // (the weights add up to the volume of the reference tetrahedron)
  const std::vector<double> weights{0.75 / 6, 0.25 / 6};
  const auto mean = model::ViscoElasticMaterial<3>::averaged(
      weights, [&](std::size_t point) -> const auto& { return samples[point]; });
  CHECK(mean.qp == doctest::Approx(70));
  CHECK(mean.qs == doctest::Approx(35));
  CHECK(mean.qpExponent == doctest::Approx(0.3));
  CHECK(mean.qsExponent == doctest::Approx(0.5));
  CHECK(mean.qTransition == doctest::Approx(1.5));
  for (const auto value : mean.mechanisms.values) {
    CHECK(value == doctest::Approx(0.02));
  }

  // nor does a mean come up with mechanisms that the material file does not give
  for (auto& sample : samples) {
    sample.mechanisms = {};
  }
  CHECK_FALSE(
      model::ViscoElasticMaterial<3>::averaged(weights, [&](std::size_t point) -> const auto& {
        return samples[point];
      }).mechanisms.given());
}

TEST_CASE("The report names the largest deviation of the attenuation" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  std::vector<model::ViscoElasticMaterial<3>> materials(5, solid());
  for (auto& material : materials) {
    material.qp = 100;
    material.qs = 50;
  }
  materials[3].qsExponent = 0.8;
  const auto deviationIn = [](auto fitted, const FrequencyBand& band) {
    for (auto& material : fitted) {
      physics::fitAttenuation(material, band.central, band.ratio);
    }
    // of two material files, the first one of which has no quality factors
    const std::vector files{std::vector(3, solid()), fitted};
    const auto summary = physics::summarizeAttenuation(files, band);
    for (const auto& range : summary.ranges) {
      CHECK(range.lowest > range.highest);
    }
    return summary.deviation;
  };
  CHECK(deviationIn(materials, Band) == doctest::Approx(0.145).epsilon(0.05));
  materials[3].qsExponent = 0;
  CHECK(deviationIn(materials, Band) == doctest::Approx(0.05).epsilon(0.05));
  // three mechanisms are too few for three decades
  CHECK(deviationIn(materials, {.central = 1, .ratio = 1000}) ==
        doctest::Approx(0.38).epsilon(0.05));

  const std::vector<std::vector<model::ViscoElasticMaterial<3>>> lossless{{solid(), solid()}};
  CHECK(physics::summarizeAttenuation(lossless, Band).deviation < 0);
}

TEST_CASE("The mechanisms of a material file take the place of a fit" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  auto fitted = solid();
  fitted.qp = 80;
  fitted.qs = 40;
  fitted.qpExponent = 0.3;
  fitted.qsExponent = 0.6;

  // what the fit finds, in the order of the names in the file
  auto given = solid();
  CHECK_FALSE(given.mechanisms.given());
  const auto names = decltype(given.mechanisms)::names();
  CHECK(names == std::vector<std::string>{"relaxation_frequency_1",
                                          "relaxation_frequency_2",
                                          "relaxation_frequency_3",
                                          "Yp_1",
                                          "Yp_2",
                                          "Yp_3",
                                          "Ys_1",
                                          "Ys_2",
                                          "Ys_3"});
  const std::array fits{Relaxation::fit(3, fitted.qualityFactorP(), Band),
                        Relaxation::fit(3, fitted.qualityFactorS(), Band)};
  for (std::size_t kind = 0; kind < 2; ++kind) {
    std::ranges::copy(fits[kind].coefficients, given.mechanisms.values.begin() + 3 * (1 + kind));
  }
  CHECK(given.mechanisms.given());
  CHECK(std::isinf(given.maximumTimestep()));

  physics::fitAttenuation(fitted, Band.central, Band.ratio);
  const auto checkEqual = [&fitted](const model::ViscoElasticMaterial<3>& material) {
    CHECK(material.lambda == doctest::Approx(fitted.lambda).epsilon(1e-14));
    CHECK(material.mu == doctest::Approx(fitted.mu).epsilon(1e-14));
    for (std::size_t mech = 0; mech < 3; ++mech) {
      CHECK(material.omega[mech] == doctest::Approx(fitted.omega[mech]).epsilon(1e-14));
      for (std::size_t i = 0; i < 3; ++i) {
        CHECK(material.theta[mech][i] == doctest::Approx(fitted.theta[mech][i]).epsilon(1e-14));
      }
    }
  };
  auto atFittedFrequencies = given;
  physics::fitAttenuation(atFittedFrequencies, Band.central, Band.ratio);
  checkEqual(atFittedFrequencies);

  // with their frequencies, the mechanisms do not depend on the band of the fit any more; but the
  // moduli are still those at its center
  const std::array frequencies{0.1, 1.0, 10.0};
  std::ranges::copy(frequencies, given.mechanisms.values.begin());
  CHECK(given.maximumTimestep() == doctest::Approx(0.25 / 10));
  physics::fitAttenuation(given, Band.central, 3);
  checkEqual(given);

  // without quality factors to compare to, the report names those that follow
  const std::vector<std::vector<model::ViscoElasticMaterial<3>>> materials{
      {solid(), given, solid()}};
  const auto summary = physics::summarizeAttenuation(materials, Band);
  CHECK(summary.deviation < 0);
  const auto omegas = Band.frequencies(200);
  const std::array targets{fitted.qualityFactorP(), fitted.qualityFactorS()};
  for (std::size_t kind = 0; kind < 2; ++kind) {
    CHECK(summary.ranges[kind].lowest ==
          doctest::Approx(targets[kind].at(omegas.front())).epsilon(0.1));
    CHECK(summary.ranges[kind].highest ==
          doctest::Approx(targets[kind].at(omegas.back())).epsilon(0.1));
  }
}

TEST_CASE("The mechanisms of a fluid in a material file take the place of a fit" *
          doctest::test_suite("model")) {
  using namespace relaxation;
  model::ViscoAcousticMaterial<2> fitted;
  fitted.rho = 1000;
  fitted.lambda = 2.25e9;
  fitted.qp = 30;
  auto given = fitted;
  given.qp = std::numeric_limits<double>::infinity();
  CHECK(
      decltype(given.mechanisms)::names() ==
      std::vector<std::string>{"relaxation_frequency_1", "relaxation_frequency_2", "Yp_1", "Yp_2"});
  std::ranges::copy(Relaxation::fit(2, fitted.qualityFactorP(), Band).coefficients,
                    given.mechanisms.values.begin() + 2);
  physics::fitAttenuation(fitted, Band.central, Band.ratio);
  physics::fitAttenuation(given, Band.central, Band.ratio);
  CHECK(given.lambda == doctest::Approx(fitted.lambda).epsilon(1e-14));
  CHECK(given.getDeltaBulk(0) > 0);
  for (std::size_t mech = 0; mech < 2; ++mech) {
    CHECK(given.omega[mech] == doctest::Approx(fitted.omega[mech]).epsilon(1e-14));
    CHECK(given.getDeltaBulk(mech) == doctest::Approx(fitted.getDeltaBulk(mech)).epsilon(1e-14));
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_RELAXATION_T_H_
