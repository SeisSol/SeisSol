// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_BITCAST_H_
#define SEISSOL_SRC_CORE_COMMON_BITCAST_H_

#include <cstring>
#include <type_traits>

namespace seissol::common {

/**
 * The bits of `from` as a value of the type `To`, which has the same size: std::bit_cast for every
 * compiler, as NVHPC (24.9) does not know that one. The compilers turn it into nothing.
 */
template <typename To, typename From>
[[nodiscard]] To bitCast(const From& from) {
  static_assert(sizeof(To) == sizeof(From));
  static_assert(std::is_trivially_copyable_v<To> && std::is_trivially_copyable_v<From>);
  To to{};
  std::memcpy(&to, &from, sizeof(To));
  return to;
}

} // namespace seissol::common

#endif // SEISSOL_SRC_CORE_COMMON_BITCAST_H_
