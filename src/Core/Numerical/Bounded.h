// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_BOUNDED_H_
#define SEISSOL_SRC_CORE_NUMERICAL_BOUNDED_H_

#include "Core/Common/BitCast.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace seissol::numerical {

/**
 * Whether the absolute value of each of the `count` numbers at `data` is below `bound`, a positive
 * number; that of a NaN is not. With infinity as the bound, it says whether they are all finite.
 *
 * It compares the bits, in a loop that the compilers turn into vector instructions. So it is much
 * faster than one number after the other, and it finds a NaN even if the compiler takes for granted
 * that there are none.
 */
template <typename T>
[[nodiscard]] bool allBounded(const T* data, std::size_t count, T bound) {
  static_assert(std::numeric_limits<T>::is_iec559 && (sizeof(T) == 4 || sizeof(T) == 8));
  using Bits = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
  // Without that of the sign, the bits of the numbers, read as integers, are in the order of the
  // absolute values; those of infinity come after all others, and those of the NaNs after these.
  // The sum carries over into the bit of the sign unless they are below those of the bound.
  constexpr auto Sign = static_cast<Bits>(Bits{1} << (sizeof(T) * 8 - 1));
  constexpr auto Magnitude = static_cast<Bits>(Sign - 1);
  const auto toSign = static_cast<Bits>(Sign - common::bitCast<Bits>(bound));
  Bits carried = 0;
#pragma omp simd reduction(| : carried)
  for (std::size_t i = 0; i < count; ++i) {
    carried |= (common::bitCast<Bits>(data[i]) & Magnitude) + toSign;
  }
  return (carried & Sign) == 0;
}

} // namespace seissol::numerical

#endif // SEISSOL_SRC_CORE_NUMERICAL_BOUNDED_H_
