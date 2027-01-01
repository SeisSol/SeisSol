// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_REFERENCESUM_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_REFERENCESUM_H_

// For the tests of the kernels of the output. These compute in double precision in every
// configuration, from what the solver stores in the precision of the configuration.

#include <doctest.h>

#include <cmath>
#include <random>
#include <type_traits>

namespace seissol::unit_test {

/// What a kernel of the output has to compute, summed up by the test in double precision, together
/// with the sum of the magnitudes of the terms: it is what the rounding errors scale with.
class ReferenceSum {
  public:
  void add(double term) {
    value_ += term;
    magnitude_ += std::abs(term);
  }

  /// To compare the result of the kernel to. The tolerance lies far above the rounding errors of a
  /// kernel in double precision, and far below the ones of a kernel with any step in single
  /// precision.
  [[nodiscard]] doctest::Approx approx() const {
    return doctest::Approx(value_).epsilon(1e-12).scale(magnitude_);
  }

  private:
  double value_{0};
  double magnitude_{0};
};

/// Sets all entries of a tensor to numbers between -1 and 1.
template <typename ViewT>
void fillRandom(ViewT view, std::mt19937& generator) {
  std::uniform_real_distribution<double> distribution(-1, 1);
  view.forall([&](const auto* /*entry*/, auto& value) {
    value = static_cast<std::decay_t<decltype(value)>>(distribution(generator));
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_OUTPUT_REFERENCESUM_H_
