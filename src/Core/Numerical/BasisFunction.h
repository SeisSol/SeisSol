// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_NUMERICAL_BASISFUNCTION_H_
#define SEISSOL_SRC_CORE_NUMERICAL_BASISFUNCTION_H_

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Functions.h"
#include "GeneratedCode/init.h"
#include "Transformation.h"

#include <Eigen/Dense>
#include <cmath>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::basis_function {

//------------------------------------------------------------------------------

/**
 * Functor to sample the basis functions of the build (BuildBasis) of a degree for a given point
 * in the reference tetrahedron.
 * @tparam T the type to calculate internally.
 */
template <class T>
class BasisFunctionGenerator {
  private:
  std::uint32_t degree_;
  T xi_, eta_, zeta_;

  /**
   * Function to sample the Jacobi Polynomial P_n^(a,b) at the point x.
   * Source : https://github.com/pjabardo/Jacobi.jl/blob/master/src/jac_poly.jl
   */
  static T sampleJacobiPolynomial(T x, std::uint32_t n, std::uint32_t a, std::uint32_t b) {
    return seissol::functions::jacobiP(n, a, b, x);
  }

  public:
  /**
   * Constructs a BasisFunctionGenerator which fixes it to a degree and to a specific point in the
   * reference tetrahedron.
   * @param degree The degree of the basis; the Dubiner functions do not depend on it.
   * @param eta The eta coordinate in the reference terahedron.
   * @param zeta The zeta coordinate in the reference terahedron.
   * @param xi The xi coordinate in the reference terahedron.
   */
  BasisFunctionGenerator(std::uint32_t degree, T xi, T eta, T zeta)
      : degree_(degree), xi_(xi), eta_(eta), zeta_(zeta) {}

  /**
   * Allows functor style call. Samples the basis function with the multi-index (i, j, k), see
   * functions::basisP. The Dubiner functions follow the calculation method from the paper
   * "Seismic Wave Simulation for Complex Rheologies on Unstructured Meshes" by Josep de la Puente.
   * @param i Polynomial index information
   * @param j Polynomial index information
   * @param k Polynomial index information
   */
  T operator()(std::uint32_t i, std::uint32_t j, std::uint32_t k) const {
    return static_cast<T>(functions::basisP<BuildBasis, 3>(degree_, {i, j, k}, {xi_, eta_, zeta_}));
  }
};
//------------------------------------------------------------------------------

/**
 * Functor to sample the derivatives of the basis functions of the build (BuildBasis) of a
 * degree for a given point in the reference tetrahedron.
 * @tparam T the type to calculate internally.
 */
template <class T>
class BasisFunctionDerivativeGenerator {
  private:
  std::uint32_t degree_;
  T xi_, eta_, zeta_;

  public:
  /**
   * Constructs a BasisFunctionDerivativeGenerator which fixes it to a degree and to a specific
   * point in the reference tetrahedron.
   * @param degree The degree of the basis; the Dubiner functions do not depend on it.
   * @param eta The eta coordinate in the reference terahedron.
   * @param zeta The zeta coordinate in the reference terahedron.
   * @param xi The xi coordinate in the reference terahedron.
   */
  BasisFunctionDerivativeGenerator(std::uint32_t degree, T xi, T eta, T zeta)
      : degree_(degree), xi_(xi), eta_(eta), zeta_(zeta) {}

  /**
   * Allows functor style call.
   * @param i Polynomial index information
   * @param j Polynomial index information
   * @param k Polynomial index information
   */
  std::array<T, 3> operator()(std::uint32_t i, std::uint32_t j, std::uint32_t k) const {
    std::array<double, 3> gradEvaluated =
        functions::gradBasisP<BuildBasis, 3>(degree_, {i, j, k}, {xi_, eta_, zeta_});
    return {static_cast<T>(gradEvaluated[0]),
            static_cast<T>(gradEvaluated[1]),
            static_cast<T>(gradEvaluated[2])};
  }
};

inline std::uint32_t basisFunctionsForOrder(std::uint32_t order) {
  return (order * (order + 1) * (order + 2)) / 6;
}

/// the degree of the polynomials of an order, the one a basis of that order has
inline std::uint32_t degreeOfOrder(std::uint32_t order) { return order > 0 ? order - 1 : 0; }

/// The coefficient of the function `function` of the basis of the build (BuildBasis) in the
/// function one, of any order: the first function is the constant one in the Dubiner basis and a
/// multiple of it in the normalized one, and the Bernstein polynomials of a degree sum to one.
inline double constantCoefficient(std::uint32_t function) {
  if constexpr (BuildBasis == BasisType::Bernstein) {
    return 1.0;
  } else if constexpr (BuildBasis == BasisType::DubinerNormalized) {
    return function == 0 ? std::sqrt(functions::dubinerNormSquared<3>({0, 0, 0})) : 0.0;
  } else {
    return function == 0 ? 1.0 : 0.0;
  }
}

/**
 * The basis functions of a cell, sampled at one point of the reference tetrahedron.
 * @tparam T denotes the type to calculate internally.
 */
template <class T>
class SampledBasisFunctions {
  private:
  static_assert(std::is_arithmetic_v<T>, "Type T for SampledBasisFunctions must be arithmetic.");

  /** The basis function samples */
  std::vector<T> data_;

  public:
  SampledBasisFunctions() = default;
  /**
   * Constructor to generate the sampled basis functions of given order
   * and at a given point in the reference tetrahedron.
   * @param order The order of the computation. It determines how many Basis
   * functions are generated. @see basisFunctionsForOrder
   * @param eta The eta coordinate in the reference tetrahedron.
   * @param zeta The zeta coordinate in the reference tetrahedron.
   * @param xi The xi coordinate in the reference tetrahedron.
   */
  SampledBasisFunctions(std::uint32_t order, T xi, T eta, T zeta)
      : data_(basisFunctionsForOrder(order)) {
    const BasisFunctionGenerator<T> gen(degreeOfOrder(order), xi, eta, zeta);

    std::uint32_t i = 0;
    for (std::uint32_t ord = 0; ord < order; ord++) {
      for (std::uint32_t k = 0; k <= ord; k++) {
        for (std::uint32_t j = 0; j <= ord - k; j++) {
          data_[i++] = gen(ord - j - k, j, k);
        }
      }
    }
  }

  /**
   * Function to evaluate the samples by multiplying the sampled Basis
   * function with its coefficient and summing up the products.
   * res = c0 * bf0 + c1 * bf1 + ... + cn * bfn
   * @param coeffIter the const iterator to read the coefficients
   */
  template <class ConstIterator>
  T evalWithCoeffs(ConstIterator coeffIter) const {
    return std::inner_product(data_.begin(), data_.end(), coeffIter, static_cast<T>(0));
  }

  /**
   * Returns the amount of Basis functions this class represents.
   */
  [[nodiscard]] auto size() const { return data_.size(); }

  /**
   * Returns the basis function vector directly.
   */
  [[nodiscard]] const std::vector<T>& data() const { return data_; }
};

//------------------------------------------------------------------------------

/**
 * The derivatives of the basis functions of a cell along the three axes, sampled at one point of
 * the reference tetrahedron.
 * @tparam T denotes the type to calculate internally.
 */
template <class T>
class SampledBasisFunctionDerivatives {
  private:
  static_assert(std::is_arithmetic_v<T>, "Type T for SampledBasisFunctions must be arithmetic.");

  /**
   * The basis function derivative samples w.r.t. the three spatial dimension
   * Use DenseTensorView to access data
   */
  std::vector<T> data_;

  public:
  SampledBasisFunctionDerivatives() = default;
  /**
   * Constructor to generate the sampled derivatives of the basis functions of given
   * order and at a given point in the reference tetrahedron.
   * @param order The order of the computation. It determines how many Basis
   * functions are generated. @see basisFunctionsForOrder
   * @param eta The eta coordinate in the reference tetrahedron.
   * @param zeta The zeta coordinate in the reference tetrahedron.
   * @param xi The xi coordinate in the reference tetrahedron.
   */
  SampledBasisFunctionDerivatives(std::uint32_t order, T xi, T eta, T zeta)
      : data_(3 * basisFunctionsForOrder(order)) {
    const BasisFunctionDerivativeGenerator<T> gen(degreeOfOrder(order), xi, eta, zeta);
    const auto funs = basisFunctionsForOrder(order);

    std::uint32_t i = 0;
    for (std::uint32_t ord = 0; ord < order; ord++) {
      for (std::uint32_t k = 0; k <= ord; k++) {
        for (std::uint32_t j = 0; j <= ord - k; j++) {
          const auto derivatives = gen(ord - j - k, j, k);
          for (std::uint32_t direction = 0; direction < 3; direction++) {
            data_[i + funs * direction] = derivatives[direction];
          }
          i++;
        }
      }
    }
  }

  /**
   * After a call to the constructor data contains the sampled derivatives
   * w.r.t. xi, eta, zeta on the reference tetrahedron. Use this function, once,
   * to transform them to derivatives w.r.t. x, y, z in the physical tetrahedron
   * of `transform`, at the point (xi, eta, zeta) of the constructor.
   */
  void transformToGlobalCoordinates(const seissol::geometry::CellTransform& transform,
                                    T xi,
                                    T eta,
                                    T zeta) {
    const Eigen::Vector3d vec(xi, eta, zeta);
    const Eigen::Matrix3d grad = transform.refToSpaceJacobianInverse(vec);
    std::vector<T> oldData = data_;
    const auto funs = data_.size() / 3;

    for (size_t i = 0; i < funs; ++i) {
      for (size_t direction = 0; direction < 3; ++direction) {
        // dpsi / di = dphi / dxi * dxi / di + dphi / deta * deta / di + dphi / dzeta * dzeta / di
        data_[i + funs * direction] = oldData[i + 0 * funs] * grad(0, direction) +
                                      oldData[i + 1 * funs] * grad(1, direction) +
                                      oldData[i + 2 * funs] * grad(2, direction);
      }
    }
  }

  /**
   * Returns the number of samples, i.e. three for each basis function.
   */
  [[nodiscard]] auto size() const { return data_.size(); }

  /**
   * Returns the basis function vectors directly.
   * The layout is: [valuesDX..., valuesDY..., valuesDZ...]; i.e. all values for one derivative
   * direction before another starts.
   */
  [[nodiscard]] const std::vector<T>& data() const { return data_; }
};

//==============================================================================

/// Evaluates the Legendre polynomials on [0, 1] at the point `tau`, each by its degree.
template <class T>
class TimeBasisFunctionGenerator {
  private:
  T tau_;

  static T sampleJacobiPolynomial(T x, std::uint32_t n) {
    return seissol::functions::jacobiP(n, 0, 0, x);
  }

  public:
  explicit TimeBasisFunctionGenerator(T tau) : tau_(tau) {}

  T operator()(std::uint32_t i) const { return functions::dubinerP<1>({i}, {tau_}); }
};

/// The Legendre polynomials on [0, 1] with a degree below `order`, sampled at the point `tau`.
template <class T>
class SampledTimeBasisFunctions {
  private:
  static_assert(std::is_arithmetic_v<T>,
                "Type T for SampledTimeBasisFunctions must be arithmetic.");

  std::vector<T> data_;

  public:
  SampledTimeBasisFunctions(std::uint32_t order, T tau) : data_(order) {
    TimeBasisFunctionGenerator<T> gen(tau);

    for (std::uint32_t ord = 0; ord < order; ord++) {
      data_[ord] = gen(ord);
    }
  }

  template <class ConstIterator>
  T evalWithCoeffs(ConstIterator coeffIter) const {
    return std::inner_product(data_.begin(), data_.end(), coeffIter, static_cast<T>(0));
  }

  [[nodiscard]] auto size() const { return data_.size(); }

  [[nodiscard]] const std::vector<T>& data() const { return data_; }
};

/// The basis of the build (BuildBasis) on the reference triangle, the one of a face, of degree
/// `numPoly`, in the order of its matrices.
namespace face {
inline void evaluatePolynomials(double* phis, double xi, double eta, std::int32_t numPoly) {
  assert(numPoly > 0);
  const auto degree = static_cast<std::uint32_t>(numPoly);
  std::uint32_t idx = 0;
  for (std::uint32_t d = 0; std::cmp_less_equal(d, numPoly); ++d) {
    for (std::uint32_t j = 0; j <= d; ++j) {
      phis[idx++] = seissol::functions::basisP<BuildBasis, 2>(degree, {d - j, j}, {xi, eta});
    }
  }
}

inline void evaluateGradPolynomials(double* phis, double xi, double eta, std::int32_t numPoly) {
  assert(numPoly > 0);
  const auto degree = static_cast<std::uint32_t>(numPoly);
  std::uint32_t idx = 0;
  for (std::uint32_t d = 0; std::cmp_less_equal(d, numPoly); ++d) {
    for (std::uint32_t j = 0; j <= d; ++j) {
      const auto grad =
          seissol::functions::gradBasisP<BuildBasis, 2>(degree, {d - j, j}, {xi, eta});
      for (const auto& g : grad) {
        phis[idx++] = g;
      }
    }
  }
}
} // namespace face

} // namespace seissol::basis_function

#endif // SEISSOL_SRC_CORE_NUMERICAL_BASISFUNCTION_H_
