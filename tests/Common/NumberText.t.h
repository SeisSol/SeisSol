// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Bits.h"
#include "Common/FromChars.h"
#include "Common/NumberText.h"
#include "Expr/SubnormalNumbers.h"

#include <charconv>
#include <cstdint>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

namespace seissol::unit_test {

TEST_SUITE("common") {
  TEST_CASE("a number as text: the shortest, rounded, and in full") {
    constexpr double Infinity = std::numeric_limits<double>::infinity();
    constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

    CHECK(shortestText(0.1) == "0.1");
    CHECK(shortestText(1e20) == "1e+20");
    CHECK(shortestText(-0.0) == "-0");
    CHECK(shortestText(1.0 / 3.0) == "0.3333333333333333");
    CHECK(shortestText(-Infinity) == "-inf");
    CHECK(shortestText(NaN) == "nan");

    CHECK(roundedText(1.0 / 3.0, 6) == "0.333333");
    CHECK(roundedText(0.1, 17) == "0.10000000000000001");
    CHECK(roundedText(123456789.0, 6) == "1.23457e+08");
    CHECK(roundedText(123456789.0, 15) == "123456789");
    CHECK(roundedText(-0.0, 15) == "-0");
    CHECK(roundedText(Infinity, 6) == "inf");

    CHECK(hexText(1.5) == "0x1.8p+0");
    CHECK(hexText(-0.1) == "-0x1.999999999999ap-4");
    CHECK(hexText(0.0) == "0x0p+0");
    CHECK(hexText(-0.0) == "-0x0p+0");
    CHECK(hexText(Infinity) == "inf");
    CHECK(hexText(-Infinity) == "-inf");
    CHECK(hexText(NaN) == "nan");

    CHECK(hexDigits(0) == "0000000000000000");
    CHECK(hexDigits(0xab54a98ceb1f0ad2ULL) == "ab54a98ceb1f0ad2");
    CHECK(hexDigits(std::uint64_t{1} << 32U) == "0000000100000000");
  }

  // (also the subnormal ones, which a program that icpx or nvc++ builds takes for zero)
  TEST_CASE_FIXTURE(expr::SubnormalNumbers, "the texts of a number read back as it") {
    const auto read = [](const std::string& text, std::chars_format format) {
      double value = 0.0;
      const auto* end = text.data() + text.size();
      const auto result = fromChars(text.data(), end, value, format);
      CHECK(result.ptr == end);
      return value;
    };
    const std::vector<double> values{1.0,
                                     0.1,
                                     std::numbers::pi,
                                     6.02214076e23,
                                     std::numeric_limits<double>::max(),
                                     std::numeric_limits<double>::min(),
                                     std::numeric_limits<double>::min() / 8.0,
                                     std::numeric_limits<double>::denorm_min()};
    for (const double value : values) {
      CAPTURE(value);
      CHECK(sameBits(read(shortestText(value), std::chars_format::general), value));
      CHECK(sameBits(read(roundedText(value, 17), std::chars_format::general), value));
      // (without the prefix)
      CHECK(sameBits(read(hexText(value).substr(2), std::chars_format::hex), value));
    }
  }

  TEST_CASE("the bits of numbers tell those apart that == does not") {
    constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
    CHECK(bitsOf(1.0F) == 0x3f800000U);
    CHECK(bitsOf(-2.0) == 0xc000000000000000ULL);

    CHECK(sameBits(0.5, 0.5));
    CHECK_FALSE(sameBits(0.0, -0.0));
    CHECK_FALSE(sameBits(0.0F, -0.0F));
    CHECK(sameBits(NaN, NaN));
    CHECK_FALSE(sameBits(NaN, -NaN));

    const std::vector<double> list{0.0, NaN};
    CHECK(sameBits(list, {0.0, NaN}));
    CHECK_FALSE(sameBits(list, {-0.0, NaN}));
    CHECK_FALSE(sameBits(list, {0.0}));
    CHECK(sameBits(std::vector<double>(), {}));
  }
}

} // namespace seissol::unit_test
