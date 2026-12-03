// SPDX-FileCopyrightText: 2014 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_KERNELS_COMMON_H_
#define SEISSOL_SRC_CORE_KERNELS_COMMON_H_

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "Kernels/Precision.h"

#include <algorithm>
#include <cassert>
#include <type_traits>
#include <utility>

// TODO: once we use C++20, remove the SFINAE usage.

/**
 * Generate the following functions (needs a macro, since it's qualifier dependent)
 *
 * has_NAME<T>::value -> true if class T has member NAME and false otherwise
 *
 * set_NAME<T>(kernel, ptr) -> sets kernel.NAME = ptr if class T has member NAME and does nothing
 * otherwise
 *
 * get_static_ptr_NAME<T>() returns &T::NAME[0] if class T has member NAME and nullptr otherwise
 *
 * get_ptr_NAME<T>(T& obj) returns &obj.NAME[0] if class T has member NAME and nullptr
 * otherwise
 */
#define GENERATE_HAS_MEMBER(NAME)                                                                  \
  namespace {                                                                                      \
  using namespace seissol::kernels;                                                                \
  template <typename T, typename = void>                                                           \
  struct has_##NAME {                                                                              \
    static constexpr bool value = false;                                                           \
  };                                                                                               \
  template <typename T>                                                                            \
  struct has_##NAME<T, decltype(std::declval<T>().NAME, void())> {                                 \
    static constexpr bool value = true;                                                            \
  };                                                                                               \
  template <typename T, typename PtrT>                                                             \
  void set_##NAME(T& kernel, PtrT&& ptr) {                                                         \
    if constexpr (has_##NAME<T>::value) {                                                          \
      kernel.NAME = std::forward<PtrT>(ptr);                                                       \
    }                                                                                              \
  }                                                                                                \
  template <typename T>                                                                            \
  constexpr auto get_static_ptr_##NAME() {                                                         \
    if constexpr (has_##NAME<T>::value) {                                                          \
      return &T::NAME[0];                                                                          \
    } else {                                                                                       \
      return nullptr;                                                                              \
    }                                                                                              \
  }                                                                                                \
  template <typename T>                                                                            \
  constexpr auto get_ptr_##NAME(T& obj) {                                                          \
    if constexpr (has_##NAME<T>::value) {                                                          \
      return &obj.NAME[0];                                                                         \
    } else {                                                                                       \
      return nullptr;                                                                              \
    }                                                                                              \
  }                                                                                                \
  template <typename T>                                                                            \
  constexpr auto get_offset_##NAME() -> size_t {                                                   \
    if constexpr (has_##NAME<T>::value) {                                                          \
      return offsetof(T, NAME);                                                                    \
    } else {                                                                                       \
      return 0;                                                                                    \
    }                                                                                              \
  }                                                                                                \
  } // namespace

namespace seissol {
namespace kernels {
/**
 * Gets the number of basis functions for the given convergence order.
 *
 * @param convergenceOrder convergence order.
 * @return number of basis funcitons.
 **/
constexpr std::size_t getNumberOfBasisFunctions(std::size_t convergenceOrder = ConvergenceOrder) {
  return convergenceOrder * (convergenceOrder + 1) * (convergenceOrder + 2) / 6;
}

/**
 * Gets the number of aligned reals, i.e. the number padded to the size of the alignment.
 *
 * @param alignment alignment in bytes.
 * @return aligned number of reals.
 **/
template <typename RealT = real>
constexpr std::size_t getNumberOfAlignedReals(std::size_t numberOfReals,
                                              std::size_t alignment = Vectorsize) {
  // in principle, we could simplify this formula by substituting alignment = alignment /
  // sizeof(real). However, this will cause errors, if alignment is not dividable by sizeof(real)
  // which could happen e.g. if alignment < sizeof(real), or if we have real == long double (if
  // there is ever such a use case, and if the alignment then still makes much sense).
  return (numberOfReals * sizeof(RealT) +
          (alignment - (numberOfReals * sizeof(RealT)) % alignment) % alignment) /
         sizeof(RealT);
}

/**
 * Get the # of basis functions aligned to the given boundaries.
 *
 * @param convergenceOrder convergence order.
 * @param alignment alignment in bytes.
 * @return aligned number of basis functions.
 **/
template <typename RealT = real>
constexpr std::size_t
    getNumberOfAlignedBasisFunctions(std::size_t convergenceOrder = ConvergenceOrder,
                                     std::size_t alignment = Vectorsize) {
  // return (numberOfBasisFunctions(O) * REAL_BYTES + (ALIGNMENT - (numberOfBasisFunctions(O) *
  // REAL_BYTES) % ALIGNMENT) % ALIGNMENT) / REAL_BYTES
  const auto numberOfBasisFunctions = getNumberOfBasisFunctions(convergenceOrder);
  return getNumberOfAlignedReals<RealT>(numberOfBasisFunctions, alignment);
}

/**
  Helper for HasSizeInternal (to allow an arbitrary number of parameters)
 */
template <typename T, typename... Ts>
using HasSizeExists = decltype(std::declval<T>().size(std::declval<Ts>()...), void());

/**
  Helper for HasSizeInternal (to allow an arbitrary number of parameters)
 */
template <typename T, typename... Ts>
using HasSizeSizeT = decltype(std::declval<T>().size(std::declval<Ts>()...));

/**
  Helper struct for HasSize (interface wrapper).
 */
template <typename T, typename Void, typename... Ts>
struct HasSizeHelper {
  static constexpr bool Value = false;
  using Type = std::size_t;
};

template <typename T, typename... Ts>
struct HasSizeHelper<T, HasSizeExists<T, Ts...>, Ts...> {
  static constexpr bool Value = true;
  using Type = HasSizeSizeT<T, Ts...>;
};

/**
 * Check if a type has a .size(...) member.
 */
template <typename T, typename... Args>
struct HasSize {
  using Helper = HasSizeHelper<T, void, Args...>;

  static constexpr bool Value = Helper::Value;
  using Type = typename Helper::Type;
};

/**
 * returns T::size() if T has size function and 0 otherwise.
 */
template <class T, typename... Args>
constexpr auto size(Args... args) -> typename HasSize<T, Args...>::Type {
  if constexpr (HasSize<T, Args...>::Value) {
    return T::size(args...);
  } else {
    return static_cast<typename HasSize<T, Args...>::Type>(0);
  }
}

template <typename T, typename = void>
struct IsFamilyInternal {
  static constexpr bool Value = false;
};

// A generated family is recognised by its Size array, which is what yateto
// reads to add the members up. Its Container is a class template, so naming it
// without arguments never matched and every family measured as empty.
template <typename T>
struct IsFamilyInternal<T, std::void_t<decltype(T::Size)>> {
  static constexpr bool Value = true;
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

} // namespace kernels

constexpr bool isDeviceOn() { return HardwareSupport == BuildType::Gpu; }
} // namespace seissol

#endif // SEISSOL_SRC_CORE_KERNELS_COMMON_H_
