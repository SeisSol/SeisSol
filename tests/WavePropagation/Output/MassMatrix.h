// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_MASSMATRIX_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_MASSMATRIX_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>
#include <vector>

namespace seissol::unit_test {

/// The integrals of the products of two basis functions over the reference tetrahedron, in double
/// precision.
template <typename Cfg>
class MassMatrix {
  public:
  MassMatrix() {
    const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(Cfg::ConvergenceOrder + 1);
    for (std::size_t point = 0; point < points.size(); ++point) {
      const auto& [xi, eta, zeta] = points[point];
      const basis_function::SampledBasisFunctions<double> basis(
          Cfg::ConvergenceOrder, xi, eta, zeta);
      REQUIRE(basis.size() == Count);
      for (std::size_t k = 0; k < Count; ++k) {
        for (std::size_t l = 0; l < Count; ++l) {
          values_[k * Count + l] += weights[point] * basis.data()[k] * basis.data()[l];
        }
      }
    }
  }

  static constexpr std::size_t Count = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];

  double operator()(std::size_t k, std::size_t l) const { return values_[k * Count + l]; }

  private:
  std::vector<double> values_ = std::vector<double>(Count * Count);
};

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_MASSMATRIX_H_
