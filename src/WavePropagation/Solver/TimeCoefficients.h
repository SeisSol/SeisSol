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
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::kernels {

/**
 * The coefficients of one operation in time -- an integration over an interval, an evaluation at a
 * point, a derivative there -- in the time basis of a solver whose expansion in time is the one of
 * its state: one per function of the basis.
 *
 * What a solver takes for such an operation is a property of the solver (its TimeBasis, see
 * SolverOf<Cfg>): the linear solvers take these, a solver that keeps more expansions than the one
 * of its state takes a type of its own with all of them (CompoundCoefficients). The code that forms
 * coefficients and hands them to the kernels of a configuration takes the type of its solver as it
 * is (kernels::TimeCoefficients<Cfg>).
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
template <typename CoefficientsT>
[[nodiscard]] CoefficientsT weightedSum(const std::vector<CoefficientsT>& coefficients,
                                        const std::vector<double>& weights) {
  assert(coefficients.size() == weights.size());
  CoefficientsT sum;
  // for every expansion that the solver keeps
  const auto add = [&](auto expansion) {
    auto& ofSum = sum.*expansion;
    for (std::size_t i = 0; i < ofSum.size(); ++i) {
      double value = 0;
      for (std::size_t operation = 0; operation < weights.size(); ++operation) {
        value += weights[operation] * (coefficients[operation].*expansion)[i];
      }
      ofSum[i] = static_cast<std::remove_reference_t<decltype(ofSum[i])>>(value);
    }
  };
  add(&CoefficientsT::state);
  if constexpr (requires { sum.extra; }) {
    add(&CoefficientsT::extra);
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

/**
 * The coefficients of one operation in time for every expansion a solver keeps, where it keeps a
 * second one besides the one of its state.
 *
 * A solver that transports only its state keeps one expansion. A solver that transports more keeps
 * the second in another basis: the coefficients of the state fall out of a recursion, the rest have
 * to be won from samples, and the basis that is well conditioned for winning them is not the one
 * the recursion produces. Which set belongs to which basis is therefore a property of the solver,
 * and the two travel together because the choice between coefficient sets -- the whole step or a
 * subinterval of it -- is one choice over a pair.
 */
template <typename RealT, std::size_t Order>
struct CompoundCoefficients {
  std::array<RealT, Order> state{};
  std::array<RealT, Order> extra{};
};

/**
 * A quadrature over one step in time: where to sample it, with what weight, and the coefficients
 * that read every expansion at each node. A solver whose flux is nonlinear in the state cannot
 * integrate that flux in closed form and samples it instead, so the three belong together; the time
 * basis fills them (CompoundTimeBasis::quadrature), in the order of these members.
 */
template <typename RealT, std::size_t Order>
struct TimeQuadrature {
  std::vector<double> nodes;
  std::vector<double> weights;
  std::vector<CompoundCoefficients<RealT, Order>> coefficients;
};

/// What the predictor of a step of a solver with two expansions takes: the coefficients that
/// integrate both over the whole step, and the rule it samples its flux over the step with (the
/// quadrature with the ends of the step, CompoundTimeBasis::quadratureWithEndpoints).
template <typename RealT, std::size_t Order>
struct CompoundStep {
  CompoundCoefficients<RealT, Order> integral;
  TimeQuadrature<RealT, Order> quadrature;
};

/**
 * The time basis of a solver that keeps a second expansion besides the one of its state: the state
 * in `StateBasisT`, the rest in `ExtraBasisT` (bases of Core/Numerical/TimeBasis.h), of the order
 * `Order`. Every operation reads both (CompoundCoefficients); where the two bases coincide the work
 * is done once. The predictor of a step takes the integral over the step and the quadrature with
 * the ends of the step (CompoundStep).
 */
template <typename StateBasisT, typename ExtraBasisT, typename RealT, std::size_t Order>
class CompoundTimeBasis {
  public:
  using Coefficients = CompoundCoefficients<RealT, Order>;
  using Quadrature = TimeQuadrature<RealT, Order>;
  using Step = CompoundStep<RealT, Order>;

  /// The coefficients of the integral from `start` to `end` in a step of the width `timestep`.
  [[nodiscard]] Coefficients integrate(double start, double end, double timestep) const {
    return both([&](const auto& basis) { return basis.integrate(start, end, timestep); });
  }

  /// The coefficients of the evaluation at `position` in a step of the width `timestep`.
  [[nodiscard]] Coefficients point(double position, double timestep) const {
    return both([&](const auto& basis) { return basis.point(position, timestep); });
  }

  /// The coefficients of the derivative at `position` in a step of the width `timestep`.
  [[nodiscard]] Coefficients derivative(double position, double timestep) const {
    return both([&](const auto& basis) { return basis.derivative(position, timestep); });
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

  /**
   * A quadrature over one step: where to sample it, with what weight, and the coefficients that
   * read every expansion at each of its nodes. Which nodes a rule has is a question about the step
   * rather than about a basis, so either basis answers that part alike; the one of the state does.
   */
  [[nodiscard]] Quadrature quadrature(double timestep) const {
    return atNodes(state_.quadrature(timestep), timestep);
  }

  /// As quadrature, with the ends of the step among the nodes.
  [[nodiscard]] Quadrature quadratureWithEndpoints(double timestep) const {
    return atNodes(state_.quadratureWithEndpoints(timestep), timestep);
  }

  /// What the predictor of a step of the width `timestep` takes.
  [[nodiscard]] Step step(double timestep) const {
    return Step{integrate(0, timestep, timestep), quadratureWithEndpoints(timestep)};
  }

  private:
  /// A rule, with every expansion evaluated at each of its nodes.
  [[nodiscard]] Quadrature atNodes(std::pair<std::vector<double>, std::vector<double>> rule,
                                   double timestep) const {
    Quadrature result{std::move(rule.first), std::move(rule.second), {}};
    result.coefficients = collocate(result.nodes, timestep);
    return result;
  }

  template <typename Operation>
  [[nodiscard]] Coefficients both(const Operation& operation) const {
    Coefficients coefficients{};
    const auto state = operation(state_);
    for (std::size_t i = 0; i < Order; ++i) {
      coefficients.state[i] = state[i];
    }
    if constexpr (std::is_same_v<StateBasisT, ExtraBasisT>) {
      coefficients.extra = coefficients.state;
    } else {
      const auto extra = operation(extra_);
      for (std::size_t i = 0; i < Order; ++i) {
        coefficients.extra[i] = extra[i];
      }
    }
    return coefficients;
  }

  StateBasisT state_{Order};
  ExtraBasisT extra_{Order};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOEFFICIENTS_H_
