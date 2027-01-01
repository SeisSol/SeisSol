// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_STRENGTHFIT_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_STRENGTHFIT_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"

#include <cstdint>
#include <optional>

namespace seissol::dr::friction_law {

/**
 * The polynomial over a face of the fault from which the strength takes the normal stress of the
 * waves, unless it takes the one at each point (see misc::StrengthNormalStress for why it should
 * not always do so).
 *
 * It is the average or the linear function that has the least squares from the values at the
 * quadrature points, and is given by its values at the corners of the face; strengthFitMatrices()
 * in codegen/kernels/dynamic_rupture.py describes the matrices. It serves the strength alone: the
 * traction that both cells get stays the one at the point.
 */
template <typename Cfg>
struct StrengthFit {
  using real = Real<Cfg>;

  /// the corners (0, 0), (1, 0) and (0, 1) of the reference face
  static constexpr std::uint32_t NumCorners = tensor::strengthFit<Cfg>::Shape[0][0];

  /// A fit of one simulation, by its values at the corners.
  struct Corners {
    real values[NumCorners]{};
  };

  /// the values at the corners from those at the points, by columns; null without a fit
  const real* matrix{nullptr};
  /// the weights of the corners in the value at each point, by columns
  const real* cornerWeights{nullptr};

  [[nodiscard]] SEISSOL_HOSTDEVICE bool exists() const { return matrix != nullptr; }

  /// The fit of one of the fused simulations, to the values at the points of the face.
  [[nodiscard]] SEISSOL_HOSTDEVICE Corners corners(const real* values,
                                                   std::uint32_t simulation) const {
    Corners corners{};
    for (std::uint32_t point = 0; point < misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      const real value = values[point * Cfg::NumSimulations + simulation];
      for (std::uint32_t corner = 0; corner < NumCorners; ++corner) {
        corners.values[corner] += matrix[point * NumCorners + corner] * value;
      }
    }
    return corners;
  }

  /// The fit at a quadrature point. The entries that only pad the arrays of a face take the value
  /// at the first point.
  [[nodiscard]] SEISSOL_HOSTDEVICE real evaluate(const Corners& corners,
                                                 std::uint32_t point) const {
    const std::uint32_t at = point < misc::NumBoundaryGaussPoints<Cfg> ? point : 0;
    real value = 0;
    for (std::uint32_t corner = 0; corner < NumCorners; ++corner) {
      value += cornerWeights[at * NumCorners + corner] * corners.values[corner];
    }
    return value;
  }
};

/// The degree of the fit that the strength takes with the given choice; none if it takes the value
/// at the point, with this choice or in this configuration (see CanFitNormalStress).
template <typename Cfg>
constexpr std::optional<std::uint32_t> strengthFitDegree(misc::StrengthNormalStress choice) {
  if (!CanFitNormalStress<Cfg>) {
    return std::nullopt;
  }
  switch (choice) {
  case misc::StrengthNormalStress::Point:
  case misc::StrengthNormalStress::Corrected:
    return std::nullopt;
  case misc::StrengthNormalStress::Average:
    return 0;
  case misc::StrengthNormalStress::Linear:
    return 1;
  }
  return std::nullopt;
}

/// The fit that the strength takes with the given choice, and the exponent of the further weight of
/// the points; on the host.
template <typename Cfg>
StrengthFit<Cfg> strengthFit(misc::StrengthNormalStress choice, std::uint32_t weightExponent) {
  const auto degree = strengthFitDegree<Cfg>(choice);
  if (!degree.has_value()) {
    return {};
  }
  const auto index = tensor::strengthFit<Cfg>::index(degree.value(), weightExponent);
  return {.matrix = init::strengthFit<Cfg>::Values[index],
          .cornerWeights = init::faceCornerWeights<Cfg>::Values};
}

/// The same with the matrices of `globalData`, which are on the host or on the device.
template <typename Cfg>
StrengthFit<Cfg> strengthFit(const GlobalData<Cfg>& globalData,
                             misc::StrengthNormalStress choice,
                             std::uint32_t weightExponent) {
  const auto degree = strengthFitDegree<Cfg>(choice);
  if (!degree.has_value()) {
    return {};
  }
  return {.matrix =
              (globalData.*init::strengthFit<Cfg>::PoolMember)(degree.value(), weightExponent),
          .cornerWeights = globalData.*init::faceCornerWeights<Cfg>::PoolMember};
}

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_STRENGTHFIT_H_
