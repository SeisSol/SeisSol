// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Equations/anisotropic/Model/Datastructures.h"
#include "Equations/elastic/Model/Datastructures.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace anisotropictest {

using VoigtMatrix = Eigen::Matrix<double, 6, 6>;

/// A medium with the density @p rho and the stiffness @p c in Voigt's notation.
inline model::AnisotropicMaterial mediumOf(const VoigtMatrix& c, double rho = 1) {
  std::vector<double> values{rho};
  for (int i = 0; i < 6; ++i) {
    for (int j = i; j < 6; ++j) {
      values.push_back(c(i, j));
    }
  }
  return model::AnisotropicMaterial(values);
}

/// The stiffness of an orthotropic medium, whose axes are those of the coordinates.
inline VoigtMatrix
    orthotropic(const std::array<double, 6>& diagonal, double c12, double c13, double c23) {
  VoigtMatrix c = VoigtMatrix::Zero();
  for (int i = 0; i < 6; ++i) {
    c(i, i) = diagonal[i];
  }
  c(0, 1) = c(1, 0) = c12;
  c(0, 2) = c(2, 0) = c13;
  c(1, 2) = c(2, 1) = c23;
  return c;
}

/// The stiffness @p c of the medium after the rotation @p r of it.
inline VoigtMatrix rotated(const VoigtMatrix& c, const Eigen::Matrix3d& r) {
  // how the components of a stress in Voigt's notation change (Bond's matrix)
  constexpr std::array<std::array<int, 2>, 6> Index{
      {{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}}};
  VoigtMatrix bond;
  for (int a = 0; a < 6; ++a) {
    for (int b = 0; b < 6; ++b) {
      const auto [i, j] = Index[a];
      const auto [k, l] = Index[b];
      bond(a, b) = r(i, k) * r(j, l) + (k != l ? r(i, l) * r(j, k) : 0);
    }
  }
  return bond * c * bond.transpose();
}

/// Some rotation, for each @p seed another one.
inline Eigen::Matrix3d someRotation(int seed) {
  return (Eigen::AngleAxisd(0.7 + seed, Eigen::Vector3d::UnitZ()) *
          Eigen::AngleAxisd(0.4 + 1.3 * seed, Eigen::Vector3d::UnitX()) *
          Eigen::AngleAxisd(0.2 + 2.1 * seed, Eigen::Vector3d::UnitZ()))
      .toRotationMatrix();
}

} // namespace anisotropictest

using seissol::model::AnisotropicMaterial;
using seissol::model::ElasticMaterial;
using seissol::model::MaterialType;

TEST_CASE("AnisotropicMaterial default construction" * doctest::test_suite("equations")) {
  AnisotropicMaterial m;
  CHECK(m.rho == 0.0);
  CHECK(m.c11 == 0.0);
}

TEST_CASE("AnisotropicMaterial static properties" * doctest::test_suite("equations")) {
  CHECK(AnisotropicMaterial::NumQuantities == 9);
  CHECK(AnisotropicMaterial::Type == MaterialType::Anisotropic);
  CHECK(AnisotropicMaterial::Text == "anisotropic");
  CHECK(AnisotropicMaterial::Parameters == 22);
}

TEST_CASE("AnisotropicMaterial from ElasticMaterial" * doctest::test_suite("equations")) {
  const double rho = 2700.0;
  const double mu = 3.24e10;
  const double lambda = 3.24e10;
  ElasticMaterial em({rho, mu, lambda});
  AnisotropicMaterial am(em);

  SUBCASE("Density preserved") { CHECK(am.rho == doctest::Approx(rho)); }

  SUBCASE("Isotropic diagonal: c_ii = lambda+2*mu") {
    CHECK(am.c11 == doctest::Approx(lambda + 2 * mu));
    CHECK(am.c22 == doctest::Approx(lambda + 2 * mu));
    CHECK(am.c33 == doctest::Approx(lambda + 2 * mu));
  }

  SUBCASE("Off-diagonal normal: c_ij = lambda") {
    CHECK(am.c12 == doctest::Approx(lambda));
    CHECK(am.c13 == doctest::Approx(lambda));
    CHECK(am.c23 == doctest::Approx(lambda));
  }

  SUBCASE("Shear: c_44=c_55=c_66 = mu") {
    CHECK(am.c44 == doctest::Approx(mu));
    CHECK(am.c55 == doctest::Approx(mu));
    CHECK(am.c66 == doctest::Approx(mu));
  }

  SUBCASE("Cross terms zero") {
    CHECK(am.c14 == doctest::Approx(0.0));
    CHECK(am.c15 == doctest::Approx(0.0));
    CHECK(am.c16 == doctest::Approx(0.0));
    CHECK(am.c45 == doctest::Approx(0.0));
    CHECK(am.c56 == doctest::Approx(0.0));
  }
}

TEST_CASE("AnisotropicMaterial averaged properties match elastic" *
          doctest::test_suite("equations")) {
  const double rho = 2700.0;
  const double mu = 3.24e10;
  const double lambda = 3.24e10;
  ElasticMaterial em({rho, mu, lambda});
  AnisotropicMaterial am(em);

  CHECK(am.getMuBar() == doctest::Approx(mu));
  CHECK(am.getLambdaBar() == doctest::Approx(lambda));
  CHECK(am.getPWaveSpeed() == doctest::Approx(em.getPWaveSpeed()));
  CHECK(am.getSWaveSpeed() == doctest::Approx(em.getSWaveSpeed()));
}

TEST_CASE("AnisotropicMaterial getMaterialType" * doctest::test_suite("equations")) {
  AnisotropicMaterial m;
  CHECK(m.getMaterialType() == MaterialType::Anisotropic);
}

TEST_CASE("AnisotropicMaterial getMaxWaveSpeed isotropic case" * doctest::test_suite("equations")) {
  ElasticMaterial em({2700.0, 3.24e10, 3.24e10});
  AnisotropicMaterial am(em);
  double vmax = am.getMaxWaveSpeed();
  CHECK(vmax == doctest::Approx(em.getPWaveSpeed()).epsilon(1e-14));
  CHECK(vmax > 0.0);
}

TEST_CASE("AnisotropicMaterial getMaxWaveSpeed in any orientation of the medium" *
          doctest::test_suite("equations")) {
  using namespace anisotropictest;

  // the largest value of rho v^2, for media of which it is known in closed form
  VoigtMatrix c;
  double expected = 0;
  SUBCASE("layers, fastest along them") {
    // shale
    c = orthotropic({66.6, 66.6, 39.9, 10.9, 10.9, 23.45}, 19.7, 39.4, 39.4);
    expected = 66.6;
  }
  SUBCASE("layers, fastest at an angle to them") {
    // along the unit vector (sin x, 0, cos x), it is
    //   c11 sin^4 x + c33 cos^4 x + 2 (c13 + 2 c55) sin^2 x cos^2 x
    c = orthotropic({40, 40, 30, 25, 25, 12}, 16, 5, 5);
    const double mixed = 5 + 2 * 25;
    expected = (mixed * mixed - 40 * 30) / (2 * mixed - 40 - 30);
    REQUIRE(expected > 40);
  }
  SUBCASE("a cubic crystal, fastest along the diagonals of the cube") {
    // gold
    c = orthotropic({192.9, 192.9, 192.9, 41.5, 41.5, 41.5}, 163.8, 163.8, 163.8);
    expected = (192.9 + 2 * 163.8 + 4 * 41.5) / 3;
    REQUIRE(expected > 192.9);
  }
  SUBCASE("fibers in a soft medium") {
    c = orthotropic({100, 1, 1, 0.3, 0.4, 0.4}, 0.3, 0.3, 0.3);
    expected = 100;
  }

  constexpr double Rho = 2.5;
  CHECK(mediumOf(c, Rho).getMaxWaveSpeed() ==
        doctest::Approx(std::sqrt(expected / Rho)).epsilon(1e-10));
  for (int seed = 0; seed < 20; ++seed) {
    CAPTURE(seed);
    CHECK(mediumOf(rotated(c, someRotation(seed)), Rho).getMaxWaveSpeed() ==
          doctest::Approx(std::sqrt(expected / Rho)).epsilon(1e-10));
  }
}

TEST_CASE("AnisotropicMaterial getMaxWaveSpeed is the largest speed of all waves" *
          doctest::test_suite("equations")) {
  using namespace anisotropictest;

  // the largest eigenvalue of the Christoffel matrix for many directions, all of which cover half
  // of the sphere such that no point of it is farther than `Distance` from the next one
  constexpr std::size_t Directions = 1000;
  constexpr double Distance = 0.08;
  const auto sampled = [](const VoigtMatrix& c) {
    double largest = 0;
    for (std::size_t i = 0; i < Directions; ++i) {
      const double z = (i + 0.5) / Directions;
      const double angle = std::numbers::pi * (3 - std::sqrt(5.0)) * i;
      const double x = std::sqrt(1 - z * z) * std::cos(angle);
      const double y = std::sqrt(1 - z * z) * std::sin(angle);
      Eigen::Matrix<double, 3, 6> project;
      project << x, 0, 0, 0, z, y, 0, y, 0, z, 0, x, 0, 0, z, y, x, 0;
      const Eigen::Matrix3d christoffel = project * c * project.transpose();
      const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(christoffel,
                                                                  Eigen::EigenvaluesOnly);
      largest = std::max(largest, solver.eigenvalues()(2));
    }
    return std::sqrt(largest);
  };

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(6);
  std::normal_distribution<double> normal;
  for (int medium = 0; medium < 60; ++medium) {
    CAPTURE(medium);
    // positive semi-definite, of the rank 1 to 6
    const int rank = 1 + medium % 6;
    Eigen::Matrix<double, 6, Eigen::Dynamic> factor(6, rank);
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < rank; ++j) {
        factor(i, j) = normal(generator);
      }
    }
    const VoigtMatrix c = factor * factor.transpose();

    const double speed = mediumOf(c).getMaxWaveSpeed();
    const double lower = sampled(c);
    CHECK(speed >= lower * (1 - 1e-6));
    // of the polarization of the fastest wave, another direction has the part cos(angle) at least
    CHECK(speed * std::cos(Distance) <= lower);
  }
}

TEST_CASE("AnisotropicMaterial getMaxWaveSpeed without a stiffness" *
          doctest::test_suite("equations")) {
  AnisotropicMaterial medium;
  medium.rho = 1;
  CHECK(medium.getMaxWaveSpeed() == 0);
}

} // namespace seissol::unit_test
