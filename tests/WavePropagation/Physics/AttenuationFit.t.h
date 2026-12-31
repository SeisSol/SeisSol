// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/viscoacoustic/Attenuation.h"
#include "WavePropagation/Physics/viscoelastic/Attenuation.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <cmath>
#include <complex>
#include <cstddef>

namespace seissol::unit_test {

namespace attenuationfit {

constexpr double FreqCentral = 1.0;
constexpr double FreqRatio = 100.0;
/// Frequencies inside the fitted band. A fit with a handful of mechanisms
/// ripples around the target across the band, so the tolerance is generous;
/// it is still tight enough to catch a wrong sign, a wrong modulus, or a
/// factor.
constexpr double Frequencies[] = {0.1, 0.3, 1.0, 3.0, 10.0};
constexpr double Tolerance = 0.1;

/// The quality factor the fitted parameters actually produce at `frequency`,
/// from the standard relaxation sum: M(w) = M_u - sum_l dM_l w_l / (w_l + i w).
template <typename MaterialT, typename Unrelaxed, typename Defect>
double fittedQ(const MaterialT& material, double frequency, Unrelaxed unrelaxed, Defect defect) {
  const double angular = 2 * M_PI * frequency;
  std::complex<double> modulus(unrelaxed(material), 0.0);
  for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
    modulus -= defect(material, mech) * material.omega[mech] /
               std::complex<double>(material.omega[mech], angular);
  }
  return std::abs(modulus.real() / modulus.imag());
}

} // namespace attenuationfit

TEST_CASE("Attenuation fit reproduces the requested Q" * doctest::test_suite("model")) {
  using namespace attenuationfit;

  SUBCASE("viscoelastic, both wave types") {
    model::ViscoElasticMaterial<3> material;
    material.rho = 2700.0;
    material.mu = 2.0e10;
    material.lambda = 3.0e10;
    material.qp = 60.0;
    material.qs = 30.0;
    const double requestedP = material.qp;
    const double requestedS = material.qs;

    physics::fitAttenuation(material, FreqCentral, FreqRatio);

    for (const double frequency : Frequencies) {
      const double qp = fittedQ(
          material,
          frequency,
          [](const auto& m) { return m.lambda + 2 * m.mu; },
          [](const auto& m, std::size_t l) { return m.getDeltaLambda(l) + 2 * m.getDeltaMu(l); });
      const double qs = fittedQ(
          material,
          frequency,
          [](const auto& m) { return m.mu; },
          [](const auto& m, std::size_t l) { return m.getDeltaMu(l); });
      CHECK(qp == doctest::Approx(requestedP).epsilon(Tolerance));
      CHECK(qs == doctest::Approx(requestedS).epsilon(Tolerance));
    }
  }

  SUBCASE("viscoacoustic, the one wave type there is") {
    model::ViscoAcousticMaterial<3> material;
    material.rho = 1000.0;
    material.lambda = 2.2e9;
    material.qp = 40.0;
    const double requested = material.qp;

    physics::fitAttenuation(material, FreqCentral, FreqRatio);

    for (const double frequency : Frequencies) {
      // lambda is the bulk modulus here, so the bulk defect is the whole
      // defect; dividing it by three, as the accessor once did, shows up as a
      // Q three times too large.
      const double q = fittedQ(
          material,
          frequency,
          [](const auto& m) { return m.lambda; },
          [](const auto& m, std::size_t l) { return m.getDeltaBulk(l); });
      CHECK(q == doctest::Approx(requested).epsilon(Tolerance));
    }
  }
}

TEST_CASE("A compression gains energy if the P waves lose too little for the S waves" *
          doctest::test_suite("model")) {
  using namespace attenuationfit;

  for (const double ratio : {1.5, 1.732, 2.0, 4.0}) {
    for (const double qs : {40.0, 120.0, 1500.0}) {
      const auto wellPosed = [&](double share) {
        model::ViscoElasticMaterial<3> material;
        material.rho = 2700.0;
        material.mu = 2.0e10;
        material.lambda = (ratio * ratio - 2.0) * material.mu;
        material.qs = qs;
        CHECK(material.losslessCompressionQp() ==
              doctest::Approx(0.75 * ratio * ratio * qs).epsilon(1e-12));
        material.qp = share * material.losslessCompressionQp();
        physics::fitAttenuation(material, FreqCentral, FreqRatio);
        return material.attenuationWellPosed();
      };
      CAPTURE(ratio);
      CAPTURE(qs);
      CHECK(wellPosed(0.95));
      CHECK_FALSE(wellPosed(1.05));
    }
  }
}

TEST_CASE("Attenuation fit leaves a well posed material" * doctest::test_suite("model")) {
  using namespace attenuationfit;

  SUBCASE("viscoelastic") {
    model::ViscoElasticMaterial<3> material;
    material.rho = 2700.0;
    material.mu = 2.0e10;
    material.lambda = 3.0e10;
    material.qp = 60.0;
    material.qs = 30.0;
    physics::fitAttenuation(material, FreqCentral, FreqRatio);

    // The relaxed moduli are what a static load sees, so they have to be
    // positive and below the unrelaxed ones.
    CHECK(material.getMuRelaxed() > 0.0);
    CHECK(material.getMuRelaxed() < material.mu);
    CHECK(material.getBulkRelaxed() > 0.0);
    CHECK(material.attenuationWellPosed());
  }

  SUBCASE("a fluid among viscoelastic cells, with losses and without") {
    for (const double quality : {40.0, 1e12}) {
      model::ViscoElasticMaterial<3> material;
      material.rho = 1000.0;
      material.mu = 0.0;
      material.lambda = 2.2e9;
      material.qp = quality;
      material.qs = quality;
      physics::fitAttenuation(material, FreqCentral, FreqRatio);

      CAPTURE(quality);
      CHECK(material.mu == 0.0);
      CHECK(material.getMuRelaxed() == 0.0);
      CHECK(material.getBulkRelaxed() > 0.0);
      CHECK(material.attenuationWellPosed());
    }
  }

  SUBCASE("viscoacoustic") {
    model::ViscoAcousticMaterial<3> material;
    material.rho = 1000.0;
    material.lambda = 2.2e9;
    material.qp = 40.0;
    physics::fitAttenuation(material, FreqCentral, FreqRatio);

    CHECK(material.getBulkRelaxed() > 0.0);
    CHECK(material.getBulkRelaxed() < material.lambda);
    CHECK(material.attenuationWellPosed());
  }
}

TEST_CASE("A run without attenuation has no relaxing moduli" * doctest::test_suite("model")) {
  using namespace attenuationfit;

  initializer::parameters::WavePropagationParameters parameters;
  parameters.freqCentral = FreqCentral;
  parameters.freqRatio = FreqRatio;

  const auto relaxation = [](const auto& material) {
    double sum = 0;
    for (const auto& mechanism : material.theta) {
      for (const auto entry : mechanism) {
        sum += std::abs(entry);
      }
    }
    return sum;
  };

  SUBCASE("viscoelastic") {
    model::ViscoElasticMaterial<3> material;
    material.rho = 2700.0;
    material.mu = 2.0e10;
    material.lambda = 3.0e10;
    material.qp = 60.0;
    material.qs = 30.0;
    auto elastic = material;

    material.initialize(parameters);
    CHECK(relaxation(material) > 0.0);

    parameters.attenuation = false;
    elastic.initialize(parameters);
    CHECK(relaxation(elastic) == 0.0);
    // the moduli that the file gives, not those of a fit at the central frequency
    CHECK(elastic.mu == 2.0e10);
    CHECK(elastic.lambda == 3.0e10);
    CHECK(elastic.getMuRelaxed() == elastic.mu);
  }

  SUBCASE("viscoacoustic") {
    model::ViscoAcousticMaterial<3> material;
    material.rho = 1000.0;
    material.lambda = 2.2e9;
    material.qp = 40.0;
    auto elastic = material;

    material.initialize(parameters);
    CHECK(relaxation(material) > 0.0);

    parameters.attenuation = false;
    elastic.initialize(parameters);
    CHECK(relaxation(elastic) == 0.0);
    CHECK(elastic.lambda == 2.2e9);
    CHECK(elastic.getBulkRelaxed() == elastic.lambda);
  }
}

} // namespace seissol::unit_test
