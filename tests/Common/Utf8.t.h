// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Utf8.h"

#include <string>

namespace seissol::unit_test {

TEST_CASE("A character of a text as a message shows it" * doctest::test_suite("common")) {
  // of one byte up to four; the minus sign of a text, not that of a program
  CHECK(characterAt("a $", 2) == "$");
  CHECK(characterAt("x \xe2\x88\x92 1", 2) == "\xe2\x88\x92");
  CHECK(characterAt("\xc3\xa4", 0) == "\xc3\xa4");
  CHECK(characterAt("\xf0\x9f\x8c\x8d.", 0) == "\xf0\x9f\x8c\x8d");
  // a byte inside of one, one of another encoding, and one that ends too early
  CHECK(characterAt("\xc3\xa4", 1) == "\\xa4");
  CHECK(characterAt("\xe4 = 1", 0) == "\\xe4");
  CHECK(characterAt("\xe2\x88", 0) == "\\xe2");
  // what UTF-8 does not allow: a longer sequence than needed, half a pair of UTF-16, and beyond the
  // last character
  CHECK(characterAt("\xc0\xaf", 0) == "\\xc0");
  CHECK(characterAt("\xe0\x80\xaf", 0) == "\\xe0");
  CHECK(characterAt("\xed\xa0\x80", 0) == "\\xed");
  CHECK(characterAt("\xf4\x90\x80\x80", 0) == "\\xf4");
  CHECK(characterAt("\xff", 0) == "\\xff");
  // control characters, and the end of the text
  CHECK(characterAt("\x07", 0) == "\\x07");
  CHECK(characterAt("\x7f", 0) == "\\x7f");
  CHECK(characterAt("a", 1) == "\\x00");
}

} // namespace seissol::unit_test
