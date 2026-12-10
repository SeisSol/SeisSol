// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Functions.h"

#include "Core/Numerical/StableSum.h"

#include <array>
#include <cstddef>
#include <cstdint>

namespace seissol::functions {

uint64_t rangeProduct(uint64_t from, uint64_t to) {
  uint64_t product = 1;
  for (; from <= to; ++from) {
    product *= from;
  }
  return product;
}

double jacobiP(unsigned n, unsigned a, unsigned b, double x) {
  if (n == 0) {
    return 1.0;
  }
  double pm2 = 0.0;
  double pm1 = 1.0;
  double pm = 0.5 * a - 0.5 * b + (1.0 + 0.5 * (a + b)) * x;
  const double a2B2 = static_cast<double>(a * a) - static_cast<double>(b * b);
  for (unsigned m = 2; m <= n; ++m) {
    pm2 = pm1;
    pm1 = pm;
    pm = ((2.0 * m + a + b - 1.0) * (a2B2 + (2.0 * m + a + b) * (2.0 * m + a + b - 2.0) * x) * pm1 -
          2.0 * (m + a - 1.0) * (m + b - 1.0) * (2.0 * m + a + b) * pm2) /
         (2.0 * m * (m + a + b) * (2.0 * m + a + b - 2.0));
  }
  return pm;
}

double jacobiPDerivative(unsigned n, unsigned a, unsigned b, double x) {
  return (n == 0) ? 0.0 : 0.5 * (n + a + b + 1.0) * jacobiP(n - 1, a + 1, b + 1, x);
}

std::array<double, 5> singularityFreeJacobiPFactors(unsigned m, unsigned a, unsigned b) {
  const double c0 = 2.0 * m + a + b;
  const double c1 = c0 - 1.0;
  const double c2 = static_cast<double>(a * a) - static_cast<double>(b * b);
  const double c3 = c0 * (c0 - 2.0);
  const double c4 = 2.0 * (m + a - 1.0) * (m + b - 1.0) * c0;
  const double c5 = 2.0 * m * (m + a + b) * (c0 - 2.0);
  return {c1, c2, c3, c4, c5};
}

double singularityFreeJacobiPRecursion(
    double x, double y, const std::array<double, 5>& cm, double pm1, double pm2) {
  return (cm[0] * (cm[1] * y + cm[2] * x) * pm1 - cm[3] * y * y * pm2) / cm[4];
}

double singularityFreeJacobiP(unsigned n, unsigned a, unsigned b, double x, double y) {
  if (n == 0) {
    return 1.0;
  }
  double pm2 = 0.0;
  double pm1 = 1.0;
  double pm = (0.5 * a - 0.5 * b) * y + (1.0 + 0.5 * (a + b)) * x;
  for (unsigned m = 2; m <= n; ++m) {
    pm2 = pm1;
    pm1 = pm;
    const auto c = singularityFreeJacobiPFactors(m, a, b);
    pm = singularityFreeJacobiPRecursion(x, y, c, pm1, pm2);
  }
  return pm;
}

std::array<double, 3>
    singularityFreeJacobiPAndDerivatives(unsigned n, unsigned a, unsigned b, double x, double y) {
  if (n == 0) {
    return {1.0, 0.0, 0.0};
  }
  double pm2 = 0.0;
  double ddxPm2 = 0.0;
  double ddyPm2 = 0.0;
  double pm1 = 1.0;
  double ddxPm1 = 0.0;
  double ddyPm1 = 0.0;
  double pm = singularityFreeJacobiP(1, a, b, x, y);
  double ddxPm = 1.0 + 0.5 * (a + b);
  double ddyPm = 0.5 * (static_cast<double>(a) - static_cast<double>(b));
  for (unsigned m = 2; m <= n; ++m) {
    pm2 = pm1;
    pm1 = pm;
    ddxPm2 = ddxPm1;
    ddxPm1 = ddxPm;
    ddyPm2 = ddyPm1;
    ddyPm1 = ddyPm;
    auto c = singularityFreeJacobiPFactors(m, a, b);
    pm = singularityFreeJacobiPRecursion(x, y, c, pm1, pm2);
    ddxPm = (c[0] * (c[2] * pm1 + (c[1] * y + c[2] * x) * ddxPm1) - c[3] * y * y * ddxPm2) / c[4];
    ddyPm = (c[0] * (c[1] * pm1 + (c[1] * y + c[2] * x) * ddyPm1) -
             c[3] * (2.0 * y * pm2 + y * y * ddyPm2)) /
            c[4];
  }
  return {pm, ddxPm, ddyPm};
}

double triDubinerP(const std::array<unsigned, 2>& i, const std::array<double, 2>& xi) {
  const double rNum = 2.0 * xi[0] - 1.0 + xi[1];
  const double s = 2.0 * xi[1] - 1.0;
  const double theta = 1.0 - xi[1];

  const double ti = singularityFreeJacobiP(i[0], 0, 0, rNum, theta);
  const double tij = singularityFreeJacobiP(i[1], 2 * i[0] + 1, 0, s, 1.0);

  return ti * tij;
}

std::array<double, 2> gradTriDubinerP(const std::array<unsigned, 2>& i,
                                      const std::array<double, 2>& xi) {
  const double rNum = 2.0 * xi[0] - 1.0 + xi[1];
  const double s = 2.0 * xi[1] - 1.0;
  const double theta = 1.0 - xi[1];

  auto ti = singularityFreeJacobiPAndDerivatives(i[0], 0, 0, rNum, theta);
  auto tij = singularityFreeJacobiPAndDerivatives(i[1], 2 * i[0] + 1, 0, s, 1.0);

  const auto ddalpha = [&](double drNum, double dtheta, double dt) {
    return (ti[1] * drNum + ti[2] * dtheta) * tij[0] + ti[0] * tij[1] * dt;
  };

  return {ddalpha(2.0, 0.0, 0.0), ddalpha(1.0, -1.0, 2.0)};
}

double tetraDubinerP(const std::array<unsigned, 3>& i, const std::array<double, 3>& xi) {
  const double rNum = 2.0 * xi[0] - 1.0 + xi[1] + xi[2];
  const double sNum = 2.0 * xi[1] - 1.0 + xi[2];
  const double t = 2.0 * xi[2] - 1.0;
  const double sigmatheta = 1.0 - xi[1] - xi[2];
  const double theta = 1.0 - xi[2];

  const double ti = singularityFreeJacobiP(i[0], 0, 0, rNum, sigmatheta);
  const double tij = singularityFreeJacobiP(i[1], 2 * i[0] + 1, 0, sNum, theta);
  const double tijk = singularityFreeJacobiP(i[2], 2 * i[0] + 2 * i[1] + 2, 0, t, 1.0);

  return ti * tij * tijk;
}

std::array<double, 3> gradTetraDubinerP(const std::array<unsigned, 3>& i,
                                        const std::array<double, 3>& xi) {
  const double rNum = 2.0 * xi[0] - 1.0 + xi[1] + xi[2];
  const double sNum = 2.0 * xi[1] - 1.0 + xi[2];
  const double t = 2.0 * xi[2] - 1.0;
  const double sigmatheta = 1.0 - xi[1] - xi[2];
  const double theta = 1.0 - xi[2];

  auto ti = singularityFreeJacobiPAndDerivatives(i[0], 0, 0, rNum, sigmatheta);
  auto tij = singularityFreeJacobiPAndDerivatives(i[1], 2 * i[0] + 1, 0, sNum, theta);
  auto tijk = singularityFreeJacobiPAndDerivatives(i[2], 2 * i[0] + 2 * i[1] + 2, 0, t, 1.0);

  const auto ddalpha =
      [&](double drNum, double dsigmatheta, double dsNum, double dtheta, double dt) {
        return (ti[1] * drNum + ti[2] * dsigmatheta) * tij[0] * tijk[0] +
               ti[0] * (tij[1] * dsNum + tij[2] * dtheta) * tijk[0] +
               ti[0] * tij[0] * (tijk[1] * dt);
      };

  return {ddalpha(2.0, 0.0, 0.0, 0.0, 0.0),
          ddalpha(1.0, -1.0, 2.0, 0.0, 0.0),
          ddalpha(1.0, -1.0, 1.0, -1.0, 2.0)};
}

double shiftedLegendre(int n, double x, int d) {
  // cf. https://en.wikipedia.org/wiki/Legendre_polynomials#Shifted_Legendre_polynomials
  double xp = 1;
  double coeff = 1;
  numerical::StableAccumulator<double> y;
  for (int i = 0; i < -d; ++i) {
    xp *= x;
  }
  for (int k = 0; k <= n; ++k) {
    if (k >= d) {
      double dcoeff = 1;
      for (int i = 0; i < -d; ++i) {
        dcoeff /= (k + i + 1);
      }
      for (int i = 0; i < d; ++i) {
        dcoeff *= (k - i);
      }
      if ((n + k) % 2 == 0) {
        y += xp * coeff * dcoeff;
      } else {
        y -= xp * coeff * dcoeff;
      }

      xp *= x;
    }

    coeff *= (n - k) * (n + k + 1);
    coeff /= (k + 1) * (k + 1);
  }
  return y.result();
}

template <>
double dubinerP<1U>(const std::array<unsigned, 1U>& i, const std::array<double, 1U>& xi) {
  return jacobiP(i[0], 0, 0, 2.0 * xi[0] - 1.0);
}
template <>
double dubinerP<2U>(const std::array<unsigned, 2U>& i, const std::array<double, 2U>& xi) {
  return triDubinerP(i, xi);
}
template <>
double dubinerP<3U>(const std::array<unsigned, 3U>& i, const std::array<double, 3U>& xi) {
  return tetraDubinerP(i, xi);
}

template <>
std::array<double, 1U> gradDubinerP<1U>(const std::array<unsigned, 1U>& i,
                                        const std::array<double, 1U>& xi) {
  return {2.0 * jacobiPDerivative(i[0], 0, 0, 2.0 * xi[0] - 1.0)};
}
template <>
std::array<double, 2U> gradDubinerP<2U>(const std::array<unsigned, 2U>& i,
                                        const std::array<double, 2U>& xi) {
  return gradTriDubinerP(i, xi);
}
template <>
std::array<double, 3U> gradDubinerP<3U>(const std::array<unsigned, 3U>& i,
                                        const std::array<double, 3U>& xi) {
  return gradTetraDubinerP(i, xi);
}

template <>
double dubinerNormSquared<1U>(const std::array<unsigned, 1U>& i) {
  return 1.0 / (2.0 * i[0] + 1.0);
}
template <>
double dubinerNormSquared<2U>(const std::array<unsigned, 2U>& i) {
  return 1.0 / (2.0 * (2.0 * i[0] + 1.0) * (i[0] + i[1] + 1.0));
}
template <>
double dubinerNormSquared<3U>(const std::array<unsigned, 3U>& i) {
  return 1.0 /
         (2.0 * (2.0 * i[0] + 1.0) * (i[0] + i[1] + 1.0) * (2.0 * (i[0] + i[1] + i[2]) + 3.0));
}

namespace {
template <std::size_t D>
double
    bernstein(unsigned degree, const std::array<unsigned, D>& i, const std::array<double, D>& xi) {
  // the exponent and the barycentric coordinate of the vertex at the origin; a multi-index past
  // the degree stands for a polynomial that is zero
  unsigned rest = degree;
  double origin = 1.0;
  for (std::size_t k = 0; k < D; ++k) {
    if (i[k] > rest) {
      return 0.0;
    }
    rest -= i[k];
    origin -= xi[k];
  }
  // the multinomial coefficient, a product of binomials that stays an integer at every step
  std::uint64_t coefficient = 1;
  unsigned taken = rest;
  for (std::size_t k = 0; k < D; ++k) {
    for (unsigned j = 1; j <= i[k]; ++j) {
      coefficient = coefficient * (taken + j) / j;
    }
    taken += i[k];
  }
  auto value = static_cast<double>(coefficient);
  for (unsigned j = 0; j < rest; ++j) {
    value *= origin;
  }
  for (std::size_t k = 0; k < D; ++k) {
    for (unsigned j = 0; j < i[k]; ++j) {
      value *= xi[k];
    }
  }
  return value;
}

template <std::size_t D>
std::array<double, D> gradBernstein(unsigned degree,
                                    const std::array<unsigned, D>& i,
                                    const std::array<double, D>& xi) {
  std::array<double, D> gradient{};
  if (degree == 0) {
    return gradient;
  }
  // the term of the vertex at the origin, which every direction has, since its barycentric
  // coordinate is l_0 = 1 - xi_1 - ... - xi_D
  const double origin = bernstein<D>(degree - 1, i, xi);
  for (std::size_t k = 0; k < D; ++k) {
    double own = 0.0;
    if (i[k] > 0) {
      auto lower = i;
      --lower[k];
      own = bernstein<D>(degree - 1, lower, xi);
    }
    gradient[k] = degree * (own - origin);
  }
  return gradient;
}
} // namespace

template <>
double bernsteinP<1U>(unsigned degree,
                      const std::array<unsigned, 1U>& i,
                      const std::array<double, 1U>& xi) {
  return bernstein<1U>(degree, i, xi);
}
template <>
double bernsteinP<2U>(unsigned degree,
                      const std::array<unsigned, 2U>& i,
                      const std::array<double, 2U>& xi) {
  return bernstein<2U>(degree, i, xi);
}
template <>
double bernsteinP<3U>(unsigned degree,
                      const std::array<unsigned, 3U>& i,
                      const std::array<double, 3U>& xi) {
  return bernstein<3U>(degree, i, xi);
}

template <>
std::array<double, 1U> gradBernsteinP<1U>(unsigned degree,
                                          const std::array<unsigned, 1U>& i,
                                          const std::array<double, 1U>& xi) {
  return gradBernstein<1U>(degree, i, xi);
}
template <>
std::array<double, 2U> gradBernsteinP<2U>(unsigned degree,
                                          const std::array<unsigned, 2U>& i,
                                          const std::array<double, 2U>& xi) {
  return gradBernstein<2U>(degree, i, xi);
}
template <>
std::array<double, 3U> gradBernsteinP<3U>(unsigned degree,
                                          const std::array<unsigned, 3U>& i,
                                          const std::array<double, 3U>& xi) {
  return gradBernstein<3U>(degree, i, xi);
}

template <>
std::array<double, 1U> antigradDubinerP<1U>(const std::array<unsigned, 1U>& i,
                                            const std::array<double, 1U>& xi) {
  return {shiftedLegendre(i[0], xi[0], -1)};
}

} // namespace seissol::functions
