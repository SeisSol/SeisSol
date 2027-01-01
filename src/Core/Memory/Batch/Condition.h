// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MEMORY_BATCH_CONDITION_H_
#define SEISSOL_SRC_CORE_MEMORY_BATCH_CONDITION_H_

#include "EncodedConstants.h"

#include <cstddef>
#include <type_traits>

namespace seissol::recording {
template <typename T>
constexpr bool isEncodedConstant() {
  return std::is_same_v<FaceKinds, T> || std::is_same_v<FaceId, T> ||
         std::is_same_v<FaceRelations, T> || std::is_same_v<DrFaceRelations, T> ||
         std::is_same_v<ComputationKind, T>;
}

/// The enumerations of encoded constants, which the operators below combine.
template <typename T>
concept EncodedConstantC = isEncodedConstant<T>();

} // namespace seissol::recording

/// The bits of both constants. What comes out is a number: it cannot be negated any more.
template <seissol::recording::EncodedConstantC T>
size_t operator||(const T& lhs, const T& rhs) {
  return (static_cast<size_t>(lhs) | static_cast<size_t>(rhs));
}

/// The bits of a constant.
template <seissol::recording::EncodedConstantC T>
constexpr size_t operator*(const T& condition) {
  return static_cast<size_t>(condition);
}

/// All bits that the constant does not have, of those that the enumeration uses.
template <seissol::recording::EncodedConstantC T>
size_t operator!(const T& condition) {
  const size_t highBitsMask = ~((~static_cast<size_t>(0)) << static_cast<size_t>(T::Count));
  return highBitsMask & (~static_cast<size_t>(condition));
}

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_CONDITION_H_
