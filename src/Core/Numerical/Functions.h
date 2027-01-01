// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_FUNCTIONS_H_
#define SEISSOL_SRC_CORE_NUMERICAL_FUNCTIONS_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Typedefs.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace seissol::functions {

/**
 * @brief Computes \f$ \prod_{i=from}^{to} i \f$. Returns 1 if from > to.
 */
uint64_t rangeProduct(uint64_t from, uint64_t to);

/**
 * @brief Factorial operation
 *
 * @param n
 *
 * @return n!
 */
inline uint64_t factorial(uint64_t n) { return rangeProduct(1, n); }

/**
 * @brief Evaluates Jacobi polynomial P_{n}^{(a,b)}(x).
 */
double jacobiP(unsigned n, unsigned a, unsigned b, double x);

/**
 * @brief Evaluates derivative of Jacobi polynomial.
 */
double jacobiPDerivative(unsigned n, unsigned a, unsigned b, double x);

/**
 * @brief Factors in recursion formulas used by singularityFreeJacobiP functions.
 */
std::array<double, 5> singularityFreeJacobiPFactors(unsigned m, unsigned a, unsigned b);

/**
 * @brief Computes jacobiP(n, a, b, x/y) * y^n.
 *
 * @param x, y The point to evaluate at
 * @param cm Output of singularityFreeJacobiPFactors(n, a, b)
 * @param pm1 jacobiP(n-1, a, b, x/y) * y^{n-1}
 * @param pm2 jacobiP(n-2, a, b, x/y) * y^{n-2}
 *
 */
double singularityFreeJacobiPRecursion(
    double x, double y, const std::array<double, 5>& cm, double pm1, double pm2);

/**
 * @brief Computes jacobiP(n, a, b, x/y) * y^n.
 *
 * Works for y = 0.
 */
double singularityFreeJacobiP(unsigned n, unsigned a, unsigned b, double x, double y);

/**
 * @brief Singularity free Jacobi polynomial evaluation with derivatives.
 *
 * Computes K_{a,b}^n(x,y) = jacobiP(n, a, b, x/y) * y^n, dK_{a,b}^n/dx, and dK_{a,b}^n/dy.
 *
 * return {K, dKdx, dKdy}
 */
std::array<double, 3>
    singularityFreeJacobiPAndDerivatives(unsigned n, unsigned a, unsigned b, double x, double y);

/**
 * @brief Evaluate Dubiner basis on reference triangle
 *
 * Reference triangle is (0,0), (1,0), (0,1).
 *
 * @param i multi-index specifying the polynomial degree
 * @param xi point in reference triangle
 *
 * @return Function value at xi
 */
double triDubinerP(const std::array<unsigned, 2>& i, const std::array<double, 2>& xi);

/**
 * @brief Gradient of Dubiner basis on triangle
 *
 * See triDubinerP.
 *
 * @return Gradient at xi
 */
std::array<double, 2> gradTriDubinerP(const std::array<unsigned, 2>& i,
                                      const std::array<double, 2>& xi);

/**
 * @brief Evaluate Dubiner basis on reference tetrahedron
 *
 * Reference tetrahedron is (0,0,0), (1,0,0), (0,1,0), (0,0,1).
 *
 * Singularity-free variant inspired by
 * R. C. Kirby, "Singularity-free evaluation of collapsed-coordinate orthogonal polynomials",
 * ACM TOMS 37.1, Article 5, doi: 10.1145/1644001.1644006
 *
 * @param i multi-index specifying the polynomial degree
 * @param xi point in reference tetrahedron
 *
 * @return Function value at xi
 */
double tetraDubinerP(const std::array<unsigned, 3>& i, const std::array<double, 3>& xi);

/**
 * @brief Gradient of Dubiner basis on tetrahedron
 *
 * See tetraDubinerP.
 *
 * @return Gradient at xi
 */
std::array<double, 3> gradTetraDubinerP(const std::array<unsigned, 3>& i,
                                        const std::array<double, 3>& xi);

/**
 * @brief Evaluate derivative d of the shifted Legendre basis function f_n at position x. (domain:
 * [0, 1])
 *
 * See https://en.wikipedia.org/wiki/Legendre_polynomials#Shifted_Legendre_polynomials for a
 * definition and the lowest-most functions.
 *
 * @param n The index of the Legendre basis function.
 * @param x The point to evaluate at.
 * @param d The (anti)derivative to evaluate. I.e. d = 1 yields the derivative value; d = 0 the
 * value of f_n itself; and d = -1 the antiderivative for integral computations.
 * @return Value of f_n^{(d)}(x) .
 */
double shiftedLegendre(int n, double x, int d);

/**
 * @brief Templated Dubiner basis for D=1,2,3.
 *
 * Reference element is given by vertices
 * D = 1: (0), (1)
 * D = 2: (0,0), (1,0), (0,1)
 * D = 3: (0,0,0), (1,0,0), (0,1,0), (0,0,1)
 */
template <std::size_t D>
double dubinerP(const std::array<unsigned, D>& i, const std::array<double, D>& xi);

/**
 * @brief Templated gradient for D=1,2,3.
 */
template <std::size_t D>
std::array<double, D> gradDubinerP(const std::array<unsigned, D>& i,
                                   const std::array<double, D>& xi);

/**
 * @brief The squared L2 norm of a Dubiner function on its reference element, for D=1,2,3.
 */
template <std::size_t D>
double dubinerNormSquared(const std::array<unsigned, D>& i);

/**
 * @brief Evaluates a Bernstein polynomial on the reference element of dubinerP, for D=1,2,3.
 *
 * The polynomial of degree @p degree with the multi-index (a_0, i_1, ..., i_D), where
 * a_0 = degree - i_1 - ... - i_D: degree! / (a_0! i_1! ... i_D!) l_0^a_0 l_1^i_1 ... l_D^i_D with
 * the barycentric coordinates l_0 = 1 - xi_1 - ... - xi_D and l_k = xi_k of the point.
 */
template <std::size_t D>
double
    bernsteinP(unsigned degree, const std::array<unsigned, D>& i, const std::array<double, D>& xi);

/**
 * @brief Gradient of a Bernstein polynomial, see bernsteinP: in direction k,
 * degree (B_(i - e_k) - B_i) with the polynomials of one degree less, where a negative entry of
 * the multi-index stands for zero.
 */
template <std::size_t D>
std::array<double, D> gradBernsteinP(unsigned degree,
                                     const std::array<unsigned, D>& i,
                                     const std::array<double, D>& xi);

/**
 * @brief The function with the multi-index @p i of a basis, of degree @p degree , for D=1,2,3.
 *
 * The functions are those of SeisSol/matrices (basis_functions.generator): the Dubiner functions
 * (dubinerP), the same divided by their norm (dubinerNormSquared), or the Bernstein polynomials
 * of the degree (bernsteinP). The Dubiner functions do not depend on the degree.
 */
template <BasisType B, std::size_t D>
double basisP(unsigned degree, const std::array<unsigned, D>& i, const std::array<double, D>& xi) {
  if constexpr (B == BasisType::Bernstein) {
    return bernsteinP<D>(degree, i, xi);
  } else if constexpr (B == BasisType::DubinerNormalized) {
    return dubinerP<D>(i, xi) / std::sqrt(dubinerNormSquared<D>(i));
  } else {
    return dubinerP<D>(i, xi);
  }
}

/**
 * @brief Gradient of basisP.
 */
template <BasisType B, std::size_t D>
std::array<double, D>
    gradBasisP(unsigned degree, const std::array<unsigned, D>& i, const std::array<double, D>& xi) {
  if constexpr (B == BasisType::Bernstein) {
    return gradBernsteinP<D>(degree, i, xi);
  } else if constexpr (B == BasisType::DubinerNormalized) {
    auto gradient = gradDubinerP<D>(i, xi);
    const double norm = std::sqrt(dubinerNormSquared<D>(i));
    for (auto& entry : gradient) {
      entry /= norm;
    }
    return gradient;
  } else {
    return gradDubinerP<D>(i, xi);
  }
}

/**
 * @brief The antiderivative of the Dubiner basis for D=1 that is zero at 0, for integrals.
 *
 * NYI (since not needed yet) for D=2,3.
 *
 * Reference element is given by vertices
 * D = 1: (0), (1)
 */
template <std::size_t D>
std::array<double, D> antigradDubinerP(const std::array<unsigned, D>& i,
                                       const std::array<double, D>& xi);

} // namespace seissol::functions

#endif // SEISSOL_SRC_CORE_NUMERICAL_FUNCTIONS_H_
