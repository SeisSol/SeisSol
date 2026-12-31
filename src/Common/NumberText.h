// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_COMMON_NUMBERTEXT_H_
#define SEISSOL_SRC_COMMON_NUMBERTEXT_H_

#include <cstdint>
#include <string>

// Numbers as text, whatever the locale. What is not finite is inf, -inf, nan, or -nan. Where the
// processor takes subnormal numbers for zero, they are written as such: see expr::SubnormalNumbers.

namespace seissol {

/// The fewest decimal digits that read back as `value`.
[[nodiscard]] std::string shortestText(double value);

/// `value` rounded to `digits` decimal digits, as printf writes it by %.<digits>g.
[[nodiscard]] std::string roundedText(double value, int digits);

/// `value` in full, in hexadecimal digits: 0x1.8p+1. That is what printf writes by %a, but that a
/// library may write a subnormal number otherwise.
[[nodiscard]] std::string hexText(double value);

/// The 16 hexadecimal digits of `value`, such as those of a hash.
[[nodiscard]] std::string hexDigits(std::uint64_t value);

} // namespace seissol

#endif // SEISSOL_SRC_COMMON_NUMBERTEXT_H_
