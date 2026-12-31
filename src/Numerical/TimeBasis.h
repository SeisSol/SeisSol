// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_NUMERICAL_TIMEBASIS_H_
#define SEISSOL_SRC_NUMERICAL_TIMEBASIS_H_

#include "Functions.h"

#include <cmath>
#include <cstddef>
#include <vector>
namespace seissol::numerical {

/**
  A time step of a cell, as the time bases take it.

  The neighbors of the cell read its time derivatives (or its space-time predictor) as well, and
  describe the step themselves. The length of the last step before a synchronization point follows
  from the times of the one who computes it, and may differ in the last bits from the length that
  the cell itself has seen. The full length is the same number for all.
*/
struct TimeStep {
  /// the length of the step
  double length{0};

  /// the length that the steps of the cell have when no synchronization point cuts them off; it
  /// belongs to the time cluster of the cell
  double fullLength{0};
};

/*
Abstracted time basis class. Provides coefficient vectors for integration, point evaluation and
derivatives.
*/
template <typename RealT>
class TimeBasis {
  public:
  virtual ~TimeBasis() = default;
  [[nodiscard]] virtual std::vector<RealT> derivative(double position,
                                                      const TimeStep& step) const = 0;
  [[nodiscard]] virtual std::vector<RealT> point(double position, const TimeStep& step) const = 0;
  [[nodiscard]] virtual std::vector<RealT>
      integrate(double start, double end, const TimeStep& step) const = 0;

  /*
    Provides a vector of multiple point evaluations.
  */
  [[nodiscard]] std::vector<RealT> collocate(const std::vector<double>& points,
                                             const TimeStep& step) const {
    std::vector<RealT> data;
    for (const auto& point : points) {
      const auto local = this->point(point, step);
      data.insert(data.end(), local.begin(), local.end());
    }
    return data;
  }
};

/*
A time basis in the form

f_i(x) = (x / u)^i / i! ,

where u is a unit of time close to the length of the time steps, see unit(). So the coefficient of
f_i is u^i times the i-th time derivative.

(in seconds, the i-th derivative grows with (wave speed / cell size)^i, and in small cells it leaves
the range of single precision: from 200 m on downwards for the order 12, and from 4 cm on for the
order 6)

Used in the Cauchy-Kovalevskaya kernels.

*/
template <typename RealT>
class MonomialBasis : public TimeBasis<RealT> {
  public:
  ~MonomialBasis() override = default;
  explicit MonomialBasis(std::size_t order) : order_(order) {}

  /**
    The unit of time for the derivatives of a time step: the power of two next to its full length.
    As a power of two, it only shifts exponents, and the results are the same to the last bit as in
    seconds.

    All who read the derivatives need the very same unit; hence the full length, and not the length
    of the step itself (see TimeStep).

    Steps without a length have the unit one.
  */
  [[nodiscard]] static double unit(const TimeStep& step) {
    if (!(step.fullLength > 0)) {
      return 1;
    }
    int exponent = 0;
    const double mantissa = std::frexp(step.fullLength, &exponent); // in [0.5, 1)
    return std::ldexp(1.0, mantissa * mantissa < 0.5 ? exponent - 1 : exponent);
  }

  [[nodiscard]] std::vector<RealT> derivative(double position,
                                              const TimeStep& step) const override {
    const double tau = position / unit(step);
    std::vector<RealT> coeffs(order_);
    coeffs[0] = 0;
    double coeffCache = 1 / unit(step);
    for (std::size_t i = 1; i < order_; ++i) {
      coeffs[i] = coeffCache;
      coeffCache *= tau / i;
    }
    return coeffs;
  }

  [[nodiscard]] std::vector<RealT> point(double position, const TimeStep& step) const override {
    const double tau = position / unit(step);
    std::vector<RealT> coeffs(order_);
    coeffs[0] = 1;
    double coeffCache = 1;
    for (std::size_t i = 1; i < order_; ++i) {
      coeffCache *= tau / i;
      coeffs[i] = coeffCache;
    }
    return coeffs;
  }

  [[nodiscard]] std::vector<RealT>
      integrate(double start, double end, const TimeStep& step) const override {
    const double tauS = start / unit(step);
    const double tauE = end / unit(step);
    std::vector<RealT> coeffs(order_);
    double coeffStart = start;
    double coeffEnd = end;
    for (std::size_t i = 0; i < order_; ++i) {
      coeffs[i] = coeffEnd - coeffStart;
      coeffStart *= tauS / (i + 2);
      coeffEnd *= tauE / (i + 2);
    }
    return coeffs;
  }

  private:
  std::size_t order_;
};

/**
Legendre polynomial time basis.

Used in the Space-Time Predictor kernels.
*/
template <typename RealT>
class LegendreBasis : public TimeBasis<RealT> {
  public:
  ~LegendreBasis() override = default;
  explicit LegendreBasis(std::size_t order) : order_(order) {}

  [[nodiscard]] std::vector<RealT> derivative(double position,
                                              const TimeStep& step) const override {
    const double tau = position / step.length;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      data[i] = seissol::functions::shiftedLegendre(i, tau, 1) / step.length;
    }
    return data;
  }

  [[nodiscard]] std::vector<RealT> point(double position, const TimeStep& step) const override {
    const double tau = position / step.length;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      data[i] = seissol::functions::shiftedLegendre(i, tau, 0);
    }
    return data;
  }

  [[nodiscard]] std::vector<RealT>
      integrate(double start, double end, const TimeStep& step) const override {
    const double tauS = start / step.length;
    const double tauE = end / step.length;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      // apply integral transform with x |-> (x * step.length)

      const auto fE = seissol::functions::shiftedLegendre(i, tauE, -1);
      const auto fS = seissol::functions::shiftedLegendre(i, tauS, -1);
      data[i] = step.length * (fE - fS);
    }
    return data;
  }

  private:
  std::size_t order_;
};

} // namespace seissol::numerical
#endif // SEISSOL_SRC_NUMERICAL_TIMEBASIS_H_
