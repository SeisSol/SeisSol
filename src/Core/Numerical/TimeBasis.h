// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_NUMERICAL_TIMEBASIS_H_
#define SEISSOL_SRC_CORE_NUMERICAL_TIMEBASIS_H_

#include "Functions.h"
#include "Quadrature.h"

#include <cstddef>
#include <utility>
#include <vector>
namespace seissol::numerical {

/**
 * The basis in time by which a solver predicts its cells. It provides coefficients, one per basis
 * function, by which the kernels sum up the prediction to its value or derivative at a time, or to
 * its integral over an interval. Times count from the start of the prediction, whose time step is
 * `timestep`.
 */
template <typename RealT>
class TimeBasis {
  public:
  explicit TimeBasis(std::size_t order) : order_(order) {}
  virtual ~TimeBasis() = default;

  [[nodiscard]] std::size_t order() const { return order_; }

  [[nodiscard]] virtual std::vector<RealT> derivative(double position, double timestep) const = 0;
  [[nodiscard]] virtual std::vector<RealT> point(double position, double timestep) const = 0;
  [[nodiscard]] virtual std::vector<RealT>
      integrate(double start, double end, double timestep) const = 0;

  /*
    Nodes and weights of a quadrature rule over one timestep, as (nodes,
    weights). Gauss-Legendre with as many nodes as the basis has functions,
    which integrates a polynomial of degree 2n-1 exactly.

    A solver whose flux is nonlinear in the state cannot integrate it in
    closed form and samples it instead. Where it samples is a question about
    the timestep rather than about the basis, so the rule lives here and not in
    the kernel that happens to need it first; the coefficients that read an
    expansion at its nodes are paired with it one level up.
  */
  [[nodiscard]] std::pair<std::vector<double>, std::vector<double>>
      quadrature(double timestep) const {
    std::vector<double> reference(order_);
    std::vector<double> referenceWeights(order_);
    seissol::quadrature::gaussJacobi(
        reference.data(), referenceWeights.data(), static_cast<unsigned>(order_), 0, 0);

    // The rule comes back over [-1, 1] and in descending order. Time runs
    // forwards here: a predictor that carries an internal variable from one
    // node to the next needs them that way round.
    std::vector<double> nodes(order_);
    std::vector<double> weights(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      const std::size_t source = order_ - 1 - i;
      nodes[i] = 0.5 * (reference[source] + 1.0) * timestep;
      weights[i] = 0.5 * referenceWeights[source] * timestep;
    }
    return {nodes, weights};
  }

  /*
    The same, with the ends of the timestep among the nodes: Gauss-Lobatto
    with one node more than the basis has functions.

    A rule whose nodes are all interior leaves the interval from the start of
    the step to its first node unsampled, which a predictor carrying an
    internal variable across the nodes cannot account for. Lobatto has the
    ends, so the chain of nodes covers the step without a gap and the first
    node is the state itself.

    n Lobatto nodes integrate a polynomial of degree 2n-3 exactly, so n =
    order + 1 matches what order Gauss-Legendre nodes do -- the endpoints cost
    one node, not accuracy.
  */
  [[nodiscard]] std::pair<std::vector<double>, std::vector<double>>
      quadratureWithEndpoints(double timestep) const {
    const std::size_t points = order_ + 1;
    std::vector<double> nodes(points);
    std::vector<double> weights(points);

    // The interior nodes are the roots of the derivative of the Legendre
    // polynomial of degree points-1, which are the Gauss-Jacobi nodes for
    // a = b = 1; the weights follow from that polynomial at the nodes.
    if (points > 2) {
      std::vector<double> interior(points - 2);
      std::vector<double> unused(points - 2);
      seissol::quadrature::gaussJacobi(
          interior.data(), unused.data(), static_cast<unsigned>(points - 2), 1, 1);
      for (std::size_t i = 0; i < points - 2; ++i) {
        nodes[i + 1] = interior[points - 3 - i];
      }
    }
    nodes[0] = -1.0;
    nodes[points - 1] = 1.0;

    const double scale = 2.0 / static_cast<double>(points * (points - 1));
    for (std::size_t i = 0; i < points; ++i) {
      const double legendre =
          seissol::functions::jacobiP(static_cast<unsigned>(points - 1), 0, 0, nodes[i]);
      weights[i] = scale / (legendre * legendre);
      // map [-1, 1] onto the timestep, keeping the order
      weights[i] *= 0.5 * timestep;
      nodes[i] = 0.5 * (nodes[i] + 1.0) * timestep;
    }
    return {nodes, weights};
  }

  private:
  std::size_t order_;
};

/**
 * The time basis \f$ f_i(x) = x^i / i! \f$, whose factors are the derivatives of a cell in time;
 * independent of the time step.
 *
 * Used in the Cauchy-Kovalevskaya kernels.
 */
template <typename RealT>
class MonomialBasis : public TimeBasis<RealT> {
  public:
  ~MonomialBasis() override = default;
  explicit MonomialBasis(std::size_t order) : TimeBasis<RealT>(order), order_(order) {}

  [[nodiscard]] std::vector<RealT> derivative(double position, double /*timestep*/) const override {
    std::vector<RealT> coeffs(order_);
    coeffs[0] = 0;
    if (coeffs.size() > 1) {
      coeffs[1] = 1;
      double coeffCache = 1;
      for (std::size_t i = 1; i + 1 < order_; ++i) {
        coeffCache *= position / i;
        coeffs[i + 1] = coeffCache;
      }
    }
    return coeffs;
  }

  [[nodiscard]] std::vector<RealT> point(double position, double /*timestep*/) const override {
    std::vector<RealT> coeffs(order_);
    coeffs[0] = 1;
    double coeffCache = 1;
    for (std::size_t i = 1; i < order_; ++i) {
      coeffCache *= position / i;
      coeffs[i] = coeffCache;
    }
    return coeffs;
  }

  [[nodiscard]] std::vector<RealT>
      integrate(double start, double end, double /*timestep*/) const override {
    std::vector<RealT> coeffs(order_);
    double coeffStart = start;
    double coeffEnd = end;
    for (std::size_t i = 0; i < order_; ++i) {
      coeffs[i] = coeffEnd - coeffStart;
      coeffStart *= start / (i + 2);
      coeffEnd *= end / (i + 2);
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
  explicit LegendreBasis(std::size_t order) : TimeBasis<RealT>(order), order_(order) {}

  [[nodiscard]] std::vector<RealT> derivative(double position, double timestep) const override {
    const double tau = position / timestep;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      data[i] = seissol::functions::shiftedLegendre(i, tau, 1) / timestep;
    }
    return data;
  }

  [[nodiscard]] std::vector<RealT> point(double position, double timestep) const override {
    const double tau = position / timestep;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      data[i] = seissol::functions::shiftedLegendre(i, tau, 0);
    }
    return data;
  }

  [[nodiscard]] std::vector<RealT>
      integrate(double start, double end, double timestep) const override {
    const double tauS = start / timestep;
    const double tauE = end / timestep;
    std::vector<RealT> data(order_);
    for (std::size_t i = 0; i < order_; ++i) {
      // apply integral transform with x |-> (x * timestep)

      const auto fE = seissol::functions::shiftedLegendre(i, tauE, -1);
      const auto fS = seissol::functions::shiftedLegendre(i, tauS, -1);
      data[i] = timestep * (fE - fS);
    }
    return data;
  }

  private:
  std::size_t order_;
};

} // namespace seissol::numerical
#endif // SEISSOL_SRC_CORE_NUMERICAL_TIMEBASIS_H_
