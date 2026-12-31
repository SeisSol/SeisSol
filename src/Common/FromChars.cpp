// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Common/FromChars.h"

#include <cctype>
#include <cerrno>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <locale.h> // NOLINT(modernize-deprecated-headers)
#include <stdlib.h> // NOLINT(modernize-deprecated-headers)
#include <string>
#include <system_error>
#ifdef __APPLE__
#include <xlocale.h>
#endif

namespace seissol {

std::from_chars_result
    fromChars(const char* first, const char* last, double& value, std::chars_format format) {
// (defined where the library has these functions for all floating-point numbers)
#ifdef __cpp_lib_to_chars
  return std::from_chars(first, last, value, format);
#else
  return fromCharsByStrtod(first, last, value, format);
#endif
}

std::from_chars_result fromCharsByStrtod(const char* first,
                                         const char* last,
                                         double& value,
                                         std::chars_format format) {
  std::string text(first, last);
  const std::size_t sign = text.starts_with('-') ? 1 : 0;
  // strtod skips white space, takes a plus sign, and tells hexadecimal numbers by their prefix;
  // std::from_chars does none of this
  const auto at = [&](std::size_t i) {
    return i < text.size() ? static_cast<unsigned char>(text[i]) : '\0';
  };
  if (std::isspace(at(sign)) != 0 || at(sign) == '+') {
    return {.ptr = first, .ec = std::errc::invalid_argument};
  }
  std::size_t prefix = 0;
  if (format == std::chars_format::hex) {
    text.insert(sign, "0x");
    prefix = 2;
  } else if (at(sign) == '0' && (at(sign + 1) == 'x' || at(sign + 1) == 'X')) {
    text.resize(sign + 1);
  }

  static const locale_t CLocale = newlocale(LC_ALL_MASK, "C", locale_t{});
  char* stop = nullptr;
  const int before = errno;
  errno = 0;
  const double number = strtod_l(text.c_str(), &stop, CLocale);
  const bool outOfRange = errno == ERANGE;
  errno = before;
  const auto read = static_cast<std::size_t>(stop - text.c_str());
  if (read <= sign + prefix) {
    return {.ptr = first, .ec = std::errc::invalid_argument};
  }
  const char* end = first + (read - prefix);
  // beyond the range are an infinity and zero, not the subnormal numbers, though strtod may say so
  // of them; told by the bits, as they may count for zero here (see expr::SubnormalNumbers)
  std::uint64_t magnitude = 0;
  std::memcpy(&magnitude, &number, sizeof(magnitude));
  magnitude <<= 1U;
  constexpr std::uint64_t Infinity = std::uint64_t{0x7ff} << 53U;
  if (outOfRange && (magnitude == 0 || magnitude == Infinity)) {
    return {.ptr = end, .ec = std::errc::result_out_of_range};
  }
  value = number;
  return {.ptr = end, .ec = std::errc()};
}

} // namespace seissol
