// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/TensorTraits.h"

#include <cstddef>

namespace seissol::unit_test {

namespace tensortraits {

/// The unknowns of a cell at three functions of time in single precision, as the generated code
/// lays them out by the rule of TensorForge (DEVICE_LAYOUT_RULE): ten functions in space, whose
/// columns take twelve reals each, 13 quantities, and at the end twelve reals that hold nothing.
struct Predictor {
  static constexpr unsigned Size = 480;
  static constexpr unsigned Stop[] = {12, 13, 3};
  static constexpr unsigned Stride[] = {1, 12, 156};
  static constexpr std::size_t size() { return Size; }
};

} // namespace tensortraits

TEST_CASE("Tensor traits: what a configuration lacks has no size" * doctest::test_suite("common")) {
  using tensortraits::Predictor;
  CHECK(kernels::size<Predictor>() == 480);
  CHECK(kernels::size<void>() == 0);
  CHECK(kernels::familySize<void>() == 0);
  CHECK(kernels::familyMembers<void>() == 0);
}

TEST_CASE("Tensor traits: the distance of two parts is not a share of the size" *
          doctest::test_suite("common")) {
  using tensortraits::Predictor;
  constexpr std::size_t Parts = Predictor::Stop[2];
  CHECK(kernels::LastStride<Predictor> == 156);
  // the padding behind the last part would move the others
  CHECK(Predictor::size() / Parts == 160);
}

} // namespace seissol::unit_test
