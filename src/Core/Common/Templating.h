// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_
#define SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_

namespace seissol {
// (the variadic pattern matching/type unpacking is partially inspired by
// https://stackoverflow.com/questions/66944744/syntax-to-unpack-tuple-on-parameter-pack-and-variadic-template
// )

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

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_TEMPLATING_H_
