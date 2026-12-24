// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOEFFICIENTS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOEFFICIENTS_H_

#include <array>
#include <cassert>
#include <cstddef>
#include <vector>

namespace seissol::kernels {

/**
 * The coefficients of one operation in time -- an integration over an interval, an evaluation at a
 * point, a derivative there -- in the time basis of a solver whose expansion in time is the one of
 * its state: one per function of the basis.
 *
 * What a solver takes for such an operation is a property of the solver (its TimeBasis, see
 * SolverOf<Cfg>): the linear solvers take these, a solver that keeps more expansions than the one
 * of its state takes a type of its own with all of them. The code that forms coefficients and hands
 * them to the kernels of a configuration takes the type of its solver as it is
 * (kernels::TimeCoefficients<Cfg>).
 */
template <typename RealT, std::size_t Order>
struct StateCoefficients {
  std::array<RealT, Order> state{};

  [[nodiscard]] const RealT* data() const { return state.data(); }
  [[nodiscard]] RealT* data() { return state.data(); }
};

/**
 * The coefficients of the sum of the operations `coefficients`, each taken with its weight in
 * `weights`: with evaluations at points in time, that of a quadrature over them.
 */
template <typename RealT, std::size_t Order>
[[nodiscard]] StateCoefficients<RealT, Order>
    weightedSum(const std::vector<StateCoefficients<RealT, Order>>& coefficients,
                const std::vector<double>& weights) {
  assert(coefficients.size() == weights.size());
  StateCoefficients<RealT, Order> sum;
  for (std::size_t i = 0; i < Order; ++i) {
    double value = 0;
    for (std::size_t operation = 0; operation < weights.size(); ++operation) {
      value += weights[operation] * coefficients[operation].state[i];
    }
    sum.state[i] = static_cast<RealT>(value);
  }
  return sum;
}

/**
 * The time basis of a solver whose expansion in time is the one of its state, in the basis `BasisT`
 * of Core/Numerical/TimeBasis.h (the monomial one of the Cauchy-Kovalevskaya kernels, the Legendre
 * one of the space-time predictor), of the order `Order`: the coefficients of its operations, as
 * StateCoefficients, and what the predictor of a step takes (Step: the integral over the step).
 */
template <typename BasisT, typename RealT, std::size_t Order>
class StateTimeBasis {
  public:
  using Coefficients = StateCoefficients<RealT, Order>;
  /// What the predictor of a step takes: the coefficients that integrate over the whole step.
  using Step = Coefficients;

  /// The coefficients of the integral from `start` to `end` in a step of the width `timestep`.
  [[nodiscard]] Coefficients integrate(double start, double end, double timestep) const {
    return from(basis_.integrate(start, end, timestep));
  }

  /// The coefficients of the evaluation at `position` in a step of the width `timestep`.
  [[nodiscard]] Coefficients point(double position, double timestep) const {
    return from(basis_.point(position, timestep));
  }

  /// The coefficients of the derivative at `position` in a step of the width `timestep`.
  [[nodiscard]] Coefficients derivative(double position, double timestep) const {
    return from(basis_.derivative(position, timestep));
  }

  /// The evaluations at the points `points` of a step of the width `timestep`, one after the other.
  [[nodiscard]] std::vector<Coefficients> collocate(const std::vector<double>& points,
                                                    double timestep) const {
    std::vector<Coefficients> coefficients;
    coefficients.reserve(points.size());
    for (const auto position : points) {
      coefficients.push_back(point(position, timestep));
    }
    return coefficients;
  }

  /// What the predictor of a step of the width `timestep` takes.
  [[nodiscard]] Step step(double timestep) const { return integrate(0, timestep, timestep); }

  private:
  template <typename VectorT>
  static Coefficients from(const VectorT& values) {
    Coefficients coefficients;
    for (std::size_t i = 0; i < Order; ++i) {
      coefficients.state[i] = values[i];
    }
    return coefficients;
  }

  BasisT basis_{Order};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOEFFICIENTS_H_
