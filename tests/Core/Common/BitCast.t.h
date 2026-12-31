// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/BitCast.h"

#include <cstdint>

namespace seissol::unit_test {

TEST_CASE("bitCast keeps the bits" * doctest::test_suite("common")) {
  using common::bitCast;
  CHECK(bitCast<std::uint64_t>(1.0) == 0x3ff0000000000000);
  CHECK(bitCast<std::uint64_t>(-0.0) == 0x8000000000000000);
  CHECK(bitCast<std::uint32_t>(-2.0F) == 0xc0000000);
  CHECK(bitCast<double>(bitCast<std::uint64_t>(-1.5e-300)) == -1.5e-300);
}

} // namespace seissol::unit_test
