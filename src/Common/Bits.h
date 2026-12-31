// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_COMMON_BITS_H_
#define SEISSOL_SRC_COMMON_BITS_H_

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace seissol {

/// The bits of `value`, a number in binary32 or binary64 (as std::bit_cast gives them, which NVHPC
/// 24 does not have).
template <typename T>
[[nodiscard]] auto bitsOf(T value) {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
  std::conditional_t<std::is_same_v<T, float>, std::uint32_t, std::uint64_t> bits = 0;
  static_assert(sizeof(bits) == sizeof(value));
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

/// Whether two numbers have the same bits: -0.0 and 0.0 do not, a NaN and itself do.
template <typename T>
[[nodiscard]] bool sameBits(T a, T b) {
  return bitsOf(a) == bitsOf(b);
}

/// Whether two lists have the same length and the same bits.
template <typename T>
[[nodiscard]] bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
  return std::equal(
      a.begin(), a.end(), b.begin(), b.end(), [](T x, T y) { return sameBits(x, y); });
}

} // namespace seissol

#endif // SEISSOL_SRC_COMMON_BITS_H_
