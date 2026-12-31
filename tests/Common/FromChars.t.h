// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/FromChars.h"

#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <system_error>
#include <tuple>
#include <vector>

namespace seissol::unit_test {

inline std::uint64_t bitsOfNumber(double value) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

TEST_CASE("fromChars reads a number as std::from_chars does" * doctest::test_suite("common")) {
  constexpr double Infinity = std::numeric_limits<double>::infinity();
  constexpr auto General = std::chars_format::general;
  constexpr auto Hex = std::chars_format::hex;
  constexpr auto Ok = std::errc();
  constexpr auto Invalid = std::errc::invalid_argument;
  constexpr auto Range = std::errc::result_out_of_range;
  // the text, its format, the number (7 is what stood in the variable before), how much of the text
  // that is, and the error
  const std::vector<std::tuple<std::string, std::chars_format, double, std::size_t, std::errc>>
      cases = {
          {"1", General, 1.0, 1, Ok},
          {"-2.5e3", General, -2500.0, 6, Ok},
          {".5", General, 0.5, 2, Ok},
          {"1.", General, 1.0, 2, Ok},
          {"0.1", General, 0.1, 3, Ok},
          {"-0", General, -0.0, 2, Ok},
          {"1,5", General, 1.0, 1, Ok},
          {"1e", General, 1.0, 1, Ok},
          {"1e+", General, 1.0, 1, Ok},
          {"3x", General, 3.0, 1, Ok},
          {"0x10", General, 0.0, 1, Ok},
          {"-0X1p3", General, -0.0, 2, Ok},
          {"9007199254740993", General, 9007199254740992.0, 16, Ok},
          {"9007199254740993.00000000000000000001", General, 9007199254740994.0, 37, Ok},
          {"2.2250738585072011e-308", General, 0x0.fffffffffffffp-1022, 23, Ok},
          {"4.9406564584124654e-324", General, 0x1p-1074, 23, Ok},
          {"1.7976931348623157e308", General, std::numeric_limits<double>::max(), 22, Ok},
          {"1e309", General, 7.0, 5, Range},
          {"-1e400", General, 7.0, 6, Range},
          {"1e-400", General, 7.0, 6, Range},
          {"inf", General, Infinity, 3, Ok},
          {"-infinity", General, -Infinity, 9, Ok},
          {"", General, 7.0, 0, Invalid},
          {"-", General, 7.0, 0, Invalid},
          {"+1", General, 7.0, 0, Invalid},
          {"-+1", General, 7.0, 0, Invalid},
          {"--1", General, 7.0, 0, Invalid},
          {" 1", General, 7.0, 0, Invalid},
          {"- 1", General, 7.0, 0, Invalid},
          {"e5", General, 7.0, 0, Invalid},
          {".", General, 7.0, 0, Invalid},
          {"x", General, 7.0, 0, Invalid},
          {"1.8p1", Hex, 3.0, 5, Ok},
          {"ff", Hex, 255.0, 2, Ok},
          {"-A.8", Hex, -10.5, 4, Ok},
          {"1p-1074", Hex, 0x1p-1074, 7, Ok},
          {"1.00000000000008p0", Hex, 1.0, 18, Ok},
          {"1.00000000000008001p0", Hex, 0x1.0000000000001p0, 21, Ok},
          {"0x1", Hex, 0.0, 1, Ok},
          {"g", Hex, 7.0, 0, Invalid},
          {"", Hex, 7.0, 0, Invalid},
          {"-", Hex, 7.0, 0, Invalid},
          {"+1", Hex, 7.0, 0, Invalid},
  };
  for (const auto& [text, format, number, read, error] : cases) {
    CAPTURE(text);
    for (const auto function : {&fromChars, &fromCharsByStrtod}) {
      double value = 7.0;
      const auto result = function(text.data(), text.data() + text.size(), value, format);
      CHECK(result.ec == error);
      CHECK(result.ptr == text.data() + read);
      CHECK(bitsOfNumber(value) == bitsOfNumber(number));
    }
  }
}

TEST_CASE("both ways of fromChars round to the same number" * doctest::test_suite("common")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937_64 random(11);
  std::array<char, 64> text{};
  std::size_t different = 0;
  for (int i = 0; i < 100000; ++i) {
    // the bits of any number, but of no infinity and no NaN
    const std::uint64_t pattern = random();
    if ((pattern >> 52U & 0x7ffU) == 0x7ffU) {
      continue;
    }
    double number = 0;
    std::memcpy(&number, &pattern, sizeof(number));
    const bool hex = i % 4 == 0;
    char* first = text.data();
    const char* last =
        hex ? std::to_chars(first, first + text.size(), number, std::chars_format::hex).ptr
            : std::to_chars(first,
                            first + text.size(),
                            number,
                            std::chars_format::scientific,
                            static_cast<int>(random() % 20))
                  .ptr;
    const auto format = hex ? std::chars_format::hex : std::chars_format::general;
    double one = 7.0;
    double other = 7.0;
    const auto a = fromChars(first, last, one, format);
    const auto b = fromCharsByStrtod(first, last, other, format);
    const bool same =
        a.ptr == last && b.ptr == last && a.ec == b.ec && bitsOfNumber(one) == bitsOfNumber(other);
    different += same ? 0 : 1;
  }
  CHECK(different == 0);
}

} // namespace seissol::unit_test
