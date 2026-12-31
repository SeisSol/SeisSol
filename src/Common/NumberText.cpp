// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Common/NumberText.h"

#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <string>

namespace seissol {

namespace {

/// What std::to_chars() writes for these arguments, at most 64 characters.
template <typename... Args>
std::string written(Args... args) {
  std::array<char, 64> buffer{};
  const auto result = std::to_chars(buffer.data(), buffer.data() + buffer.size(), args...);
  return {buffer.data(), result.ptr};
}

} // namespace

std::string shortestText(double value) { return written(value); }

std::string roundedText(double value, int digits) {
  return written(value, std::chars_format::general, digits);
}

std::string hexText(double value) {
  // std::to_chars() writes no prefix
  const std::string sign = std::signbit(value) ? "-" : "";
  return sign + (std::isfinite(value) ? "0x" : "") +
         written(std::abs(value), std::chars_format::hex);
}

std::string hexDigits(std::uint64_t value) {
  const std::string digits = written(value, 16);
  return std::string(16 - digits.size(), '0') + digits;
}

} // namespace seissol
