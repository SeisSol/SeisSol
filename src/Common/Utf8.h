// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_COMMON_UTF8_H_
#define SEISSOL_SRC_COMMON_UTF8_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>

namespace seissol {

/// The character of `text` that begins at the byte `at`, as a message shows it: all bytes of one
/// beyond ASCII, so that the message is UTF-8 as well. A control character, and a byte that begins
/// no character, as in a file of another encoding, by its number: `\xe4`.
inline std::string characterAt(const std::string& text, std::size_t at) {
  const auto byte = [&](std::size_t i) -> std::uint32_t {
    return i < text.size() ? static_cast<unsigned char>(text[i]) : 0U;
  };
  const std::uint32_t first = byte(at);
  // the first byte has as many leading ones as the character has bytes, but for ASCII
  const std::size_t length = first < 0x80U                     ? 1
                             : first >= 0xC0U && first < 0xE0U ? 2
                             : first >= 0xE0U && first < 0xF0U ? 3
                             : first >= 0xF0U && first < 0xF8U ? 4
                                                               : 0;
  bool valid = length > 0;
  std::uint32_t code = length > 1 ? first & (0x7FU >> length) : first;
  for (std::size_t k = 1; k < length; ++k) {
    valid = valid && (byte(at + k) & 0xC0U) == 0x80U;
    code = (code << 6U) | (byte(at + k) & 0x3FU);
  }
  // none that a shorter sequence encodes, no surrogate, and none beyond the last one
  constexpr std::array<std::uint32_t, 5> Least{0x0U, 0x20U, 0x80U, 0x800U, 0x10000U};
  valid = valid && code >= Least[length] && code != 0x7FU && (code < 0xD800U || code > 0xDFFFU) &&
          code <= 0x10FFFFU;
  if (valid) {
    return text.substr(at, length);
  }
  std::array<char, 8> number{};
  std::snprintf(number.data(), number.size(), "\\x%02x", static_cast<unsigned>(first));
  return number.data();
}

} // namespace seissol

#endif // SEISSOL_SRC_COMMON_UTF8_H_
