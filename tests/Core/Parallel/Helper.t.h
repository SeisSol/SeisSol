// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Parallel/Helper.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <utils/env.h>

namespace seissol::unit_test {

TEST_CASE("A setting says from how many cells of a layer on something is done" *
          doctest::test_suite("parallel")) {
  utils::Env env("SEISSOL_");
  // (nobody sets a variable of this name, so that the default is what gets read)
  const auto read = [&](const std::string& setting) {
    return cellThreshold(env, "SETTING_OF_A_UNIT_TEST", setting);
  };
  CHECK(read("auto") == std::nullopt);
  CHECK(read("off") == std::numeric_limits<std::size_t>::max());
  CHECK(read("0") == std::size_t{0});
  CHECK(read("16385") == std::size_t{16385});
}

} // namespace seissol::unit_test
