// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_MODEL_IMPEDANCELAYOUT_T_H_
#define SEISSOL_TESTS_MODEL_IMPEDANCELAYOUT_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Impedance.h" // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"

#include <cstddef>

namespace seissol::unit_test {

/**
 * The quantity indices of ImpedanceCompute decide which rows initializeDynamicRuptureMatrices fills
 * in the traction averaging matrices. The code generator defines the same layout again, in
 * extractTractions / extractVelocities (and in tractionMatrixSpp, which the pattern tests of the
 * traction averaging matrices tie to TractionIndices). If they disagreed, the averaging matrices
 * and the Riemann solver would not agree on which quantities are tractions; in a release build
 * nothing else would notice.
 *
 * Where the impedance belongs to the node, the material has no ImpedanceCompute: the friction solve
 * forms the matrices from the state of the node, and no averaging matrix is filled from a layout.
 */
template <typename MaterialT>
void checkInterfaceQuantities() {
  if constexpr (MaterialT::SupportsDR && !seissol::dr::NodalImpedance) {
    using ImpedanceCompute = seissol::model::ImpedanceCompute<MaterialT>;

    const auto check = [](const auto* values,
                          const auto& shape,
                          const auto& start,
                          const auto& stop,
                          const auto& indices) {
      REQUIRE(shape[0] == ImpedanceCompute::Dim);
      // (the anelastic solver extracts from the elastic quantities only, so this may be less than
      // MaterialT::NumQuantities)
      const std::size_t quantities = shape[1];
      // the generated matrix only stores its bounding box, column major
      const std::size_t rows = stop[0] - start[0];
      for (std::size_t row = 0; row < ImpedanceCompute::Dim; ++row) {
        REQUIRE(indices[row] < quantities);
        for (std::size_t quantity = 0; quantity < quantities; ++quantity) {
          const bool inBox =
              row >= start[0] && row < stop[0] && quantity >= start[1] && quantity < stop[1];
          const double value =
              inBox ? values[(row - start[0]) + rows * (quantity - start[1])] : 0.0;
          CHECK(value == (quantity == indices[row] ? 1.0 : 0.0));
        }
      }
    };

    check(init::extractTractions::Values,
          tensor::extractTractions::Shape,
          init::extractTractions::Start,
          init::extractTractions::Stop,
          ImpedanceCompute::TractionIndices);
    check(init::extractVelocities::Values,
          tensor::extractVelocities::Shape,
          init::extractVelocities::Start,
          init::extractVelocities::Stop,
          ImpedanceCompute::VelocityIndices);
  }
}

TEST_CASE("Interface quantities of the impedance match the generated extraction matrices" *
          doctest::skip(!model::MaterialT::SupportsDR || seissol::dr::NodalImpedance) *
          doctest::test_suite("dynamicrupture")) {
  checkInterfaceQuantities<model::MaterialT>();
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_MODEL_IMPEDANCELAYOUT_T_H_
