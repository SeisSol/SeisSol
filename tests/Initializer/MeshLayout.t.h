// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Initializer/InitProcedure/Internal/MeshLayout.h"

#include <array>
#include <cstdint>

namespace seissol::unit_test {

namespace meshlayouttest {
// a box in which a coordinate equals its quantized value
constexpr double MortonTop =
    static_cast<double>((std::uint64_t{1} << initializer::internal::MortonBits) - 1);
constexpr std::array<double, 3> MortonLo{0.0, 0.0, 0.0};
constexpr std::array<double, 3> MortonHi{MortonTop, MortonTop, MortonTop};

inline std::uint64_t mortonKeyInBox(double x, double y, double z) {
  return initializer::internal::mortonKey({x, y, z}, MortonLo, MortonHi);
}
} // namespace meshlayouttest

TEST_CASE("A Morton key interleaves the bits with x lowest" * doctest::test_suite("initializer")) {
  using namespace meshlayouttest;
  CHECK(mortonKeyInBox(0, 0, 0) == 0U);
  CHECK(mortonKeyInBox(1, 0, 0) == 1U);
  CHECK(mortonKeyInBox(0, 1, 0) == 2U);
  CHECK(mortonKeyInBox(0, 0, 1) == 4U);
  CHECK(mortonKeyInBox(2, 0, 0) == 8U);
  CHECK(mortonKeyInBox(3, 3, 3) == 63U);
  CHECK(mortonKeyInBox(MortonTop, MortonTop, MortonTop) == (std::uint64_t{1} << 63) - 1);
}

TEST_CASE("A Morton key clamps to its box, and a flat axis adds nothing" *
          doctest::test_suite("initializer")) {
  using namespace meshlayouttest;
  CHECK(mortonKeyInBox(-5, 0, 0) == 0U);
  CHECK(mortonKeyInBox(2 * MortonTop, 0, 0) == mortonKeyInBox(MortonTop, 0, 0));
  const std::array<double, 3> flatHi{MortonTop, MortonTop, 0.0};
  CHECK(initializer::internal::mortonKey({1, 0, 7}, MortonLo, flatHi) == 1U);
}

TEST_CASE("Morton keys follow a coordinate along an axis" * doctest::test_suite("initializer")) {
  using namespace meshlayouttest;
  std::uint64_t previous = 0;
  for (int x = 1; x < 64; ++x) {
    const auto current = mortonKeyInBox(x, 0, 0);
    CHECK(current > previous);
    previous = current;
  }
}

} // namespace seissol::unit_test
