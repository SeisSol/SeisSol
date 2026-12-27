// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_
#define SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_

#include <type_traits>

namespace seissol {
// (the variadic pattern matching/type unpacking is partially inspired by
// https://stackoverflow.com/questions/66944744/syntax-to-unpack-tuple-on-parameter-pack-and-variadic-template
// )

/// Applies `ElementTransform` to each type of a list: `List<A, B>` becomes
/// `List<ElementTransform<A>, ElementTransform<B>>`, the member `Result` (see TransformVariadicT).
template <template <typename> typename ElementTransform, typename OriginalT>
struct TransformVariadic {};

template <template <typename> typename ElementTransform,
          template <typename...> typename VariadicT,
          typename... Args>
struct TransformVariadic<ElementTransform, VariadicT<Args...>> {
  using Result = VariadicT<ElementTransform<Args>...>;
};

/**
  Transforms the underlying type of a variadic type. E.g.

  OriginalT<T1, T2, T3> becomes
  OriginalT<ElementTransform<T1>, ElementTransform<T2>, ElementTransform<T3>>
 */
template <template <typename> typename ElementTransform, typename OriginalT>
using TransformVariadicT = TransformVariadic<ElementTransform, OriginalT>::Result;

/// Gives the types of a list to another template: `List<A, B>` becomes `TargetT<A, B>`, the member
/// `Result` (see ChangeVariadicT).
template <template <typename...> typename TargetT, typename OriginalT>
struct ChangeVariadic {};

template <template <typename...> typename TargetT,
          template <typename...> typename VariadicT,
          typename... Args>
struct ChangeVariadic<TargetT, VariadicT<Args...>> {
  using Result = TargetT<Args...>;
};

/**
  Transforms the underlying type of a variadic type. E.g.

  OriginalT<T1, T2, T3> becomes
  TargetT<T1, T2, T3>
 */
template <template <typename...> typename TargetT, typename OriginalT>
using ChangeVariadicT = ChangeVariadic<TargetT, OriginalT>::Result;

/// Leaves of each type of a list its last occurrence only: `List<A, B, A>` becomes `List<B, A>`,
/// the member `Result` (see RemoveDuplicateVariadicT).
template <typename OriginalT>
struct RemoveDuplicateVariadic {};

template <template <typename...> typename VariadicT, typename... Args>
struct RemoveDuplicateVariadic<VariadicT<Args...>> {
  template <typename Head, typename... Rest>
  constexpr static bool containsHead() {
    return (false || ... || std::is_same_v<Head, Rest>);
  }
  template <typename Head, typename T>
  struct VariadicPrepend {};
  template <typename Head, typename... Rest>
  struct VariadicPrepend<Head, VariadicT<Rest...>> {
    using Result = VariadicT<Head, Rest...>;
  };
  template <typename Head, typename... Rest>
  struct Intermediate {
    using PreResult = Intermediate<Rest...>::Result;
    using Result = std::conditional_t<containsHead<Head, Rest...>(),
                                      PreResult,
                                      typename VariadicPrepend<Head, PreResult>::Result>;
  };
  template <typename Head>
  struct Intermediate<Head> {
    using Result = VariadicT<Head>;
  };

  using Result = Intermediate<Args...>::Result;
};

/**
  Removes duplicate types in a variadic type list; the last one of each stays.

  E.g.
  ContainerT<T1, T2, T3, T2, T3, T4, T1> becomes
  ContainerT<T2, T3, T4, T1>
 */
template <typename OriginalT>
using RemoveDuplicateVariadicT = RemoveDuplicateVariadic<OriginalT>::Result;

/// A list of types and nothing else, for the templates of this header.
template <typename... Args>
struct VariadicContainer {};

/// Joins two lists of the same template: `List<A>` and `List<B, C>` become `List<A, B, C>`, the
/// member `Type` (see ConcatVariadicT).
template <typename T1, typename T2>
struct ConcatVariadic {};

template <template <typename...> typename VariadicT, typename... Args1, typename... Args2>
struct ConcatVariadic<VariadicT<Args1...>, VariadicT<Args2...>> {
  using Type = VariadicT<Args1..., Args2...>;
};

/**
  Concatenates two variadic type lists. E.g.

  ContainerT<T1, T2> and ContainerT<T3, T4> makes
  ContainerT<T1, T2, T3, T4>
 */
template <typename T1, typename T2>
using ConcatVariadicT = ConcatVariadic<T1, T2>::Type;

/// Puts the type `PreT` in front of a list: `List<A, B>` becomes `List<PreT, A, B>`, the member
/// `Type` (see PrependVariadicT).
template <typename PreT, typename T>
struct PrependVariadic {};

template <typename PreT, template <typename...> typename VariadicT, typename... Args>
struct PrependVariadic<PreT, VariadicT<Args...>> {
  using Type = VariadicT<PreT, Args...>;
};

/**
  Adds a type to the variadic type list at the left side (front).

  E.g.
  ContainerT<T1, T2> and Tn will make
  ContainerT<Tn, T1, T2>
 */
template <typename PreT, typename T>
using PrependVariadicT = PrependVariadic<PreT, T>::Type;

/// Puts the type `PostT` at the end of a list: `List<A, B>` becomes `List<A, B, PostT>`, the member
/// `Type` (see AppendVariadicT).
template <typename PostT, typename T>
struct AppendVariadic {};

template <typename PostT, template <typename...> typename VariadicT, typename... Args>
struct AppendVariadic<PostT, VariadicT<Args...>> {
  using Type = VariadicT<Args..., PostT>;
};

/**
  Adds a type to the variadic type list at the right side (back).

  E.g.
  ContainerT<T1, T2> and Tn will make
  ContainerT<T1, T2, Tn>
 */
template <typename PostT, typename T>
using AppendVariadicT = AppendVariadic<PostT, T>::Type;

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_
