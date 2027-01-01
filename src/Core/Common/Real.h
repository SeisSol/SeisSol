// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_COMMON_REAL_H_
#define SEISSOL_SRC_CORE_COMMON_REAL_H_

#include <cstddef>
#include <cstdlib>
#include <string_view>
namespace seissol {

/// The precision a configuration computes in: single (F32) or double (F64).
enum class RealType { F32, F64 };

/// Turns a RealType into the type of C++ with this precision, as the member `Type`; see RealT.
template <RealType P>
struct RealTypeWrapper {};

template <>
struct RealTypeWrapper<RealType::F32> {
  using Type = float;
};

template <>
struct RealTypeWrapper<RealType::F64> {
  using Type = double;
};

template <RealType P>
using RealT = RealTypeWrapper<P>::Type;

/// The type of the reals a configuration computes in.
template <typename Cfg>
using Real = RealT<Cfg::Precision>;

constexpr std::size_t sizeOfRealType(RealType type) {
  switch (type) {
  case seissol::RealType::F32:
    return 4;
  case seissol::RealType::F64:
    return 8;
  default:
    std::abort();
  }
}

constexpr std::string_view stringRealType(RealType type) {
  switch (type) {
  case seissol::RealType::F32:
    return "f32";
  case seissol::RealType::F64:
    return "f64";
  default:
    std::abort();
  }
}

} // namespace seissol
#endif // SEISSOL_SRC_CORE_COMMON_REAL_H_
