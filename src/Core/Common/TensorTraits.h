// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_TENSORTRAITS_H_
#define SEISSOL_SRC_CORE_COMMON_TENSORTRAITS_H_

#include "Alignment.h"

#include <cstddef>
#include <iterator>
#include <utility>
#include <yateto.h>

/**
 * The traits of the generated tensors: their sizes, and those of their families. A tensor that a
 * configuration lacks is void in its generated code (as the code generator of yateto for several
 * configurations writes it); it has none of the traits, so its size is zero. This is the one place
 * that knows that convention.
 */
namespace seissol::kernels {

/**
 * Check if a type has a .size(...) member; Type is what it returns, or std::size_t without one.
 */
template <typename T, typename... Args>
struct HasSize {
  static constexpr bool Value = false;
  using Type = std::size_t;
};

template <typename T, typename... Args>
  requires requires { std::declval<T>().size(std::declval<Args>()...); }
struct HasSize<T, Args...> {
  static constexpr bool Value = true;
  using Type = decltype(std::declval<T>().size(std::declval<Args>()...));
};

/**
 * returns T::size() if T has size function and 0 otherwise.
 */
template <class T, typename... Args>
constexpr auto size(Args... args) -> HasSize<T, Args...>::Type {
  if constexpr (HasSize<T, Args...>::Value) {
    return T::size(args...);
  } else {
    return static_cast<HasSize<T, Args...>::Type>(0);
  }
}

/// Whether the configuration has the family of tensors `T`: a family has the sizes of its members
/// in an array `Size`, which yateto adds up. (Not for a single tensor, whose `Size` is a number.)
template <typename T>
struct IsFamilyInternal {
  static constexpr bool Value = requires { T::Size; };
};

template <class T>
constexpr auto familyMembers() -> std::size_t {
  if constexpr (IsFamilyInternal<T>::Value) {
    return yateto::numFamilyMembers<T>();
  } else {
    return static_cast<std::size_t>(0);
  }
}

template <class T>
constexpr auto familySize(std::size_t alignedReals = 1) -> std::size_t {
  if constexpr (IsFamilyInternal<T>::Value) {
    return yateto::computeFamilySize<T>(alignedReals);
  } else {
    return static_cast<std::size_t>(0);
  }
}

/// How many reals apart two neighbors of the last index of a tensor lie, e.g. two quantities of a
/// cell; `InitT` is the struct of the tensor in init::. It is not the size of the tensor divided by
/// the extent of that index: the size may be padded as a whole as well (DEVICE_LAYOUT_RULE).
template <typename InitT>
inline constexpr std::size_t LastStride = InitT::Stride[std::size(InitT::Stride) - 1];

/// What an array starts on that the data of a cell keeps for the `size` reals of a tensor, or of a
/// family: the generated kernels take one that is a whole number of vectors to start aligned (those
/// for an NVIDIA GPU copy it in blocks of 16 bytes). Without the tensor, the array only holds the
/// place of one (zeroGuard()), and no gap is left in front of it.
template <typename RealT>
constexpr auto operandAlignment(std::size_t size) -> std::size_t {
  return size > 0 ? Alignment : alignof(RealT);
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_CORE_COMMON_TENSORTRAITS_H_
