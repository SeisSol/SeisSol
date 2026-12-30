// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NORMALSTRESS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NORMALSTRESS_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/PrakashClifton.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

/**
 * How the strength of a law of rate and state follows from its friction coefficient and the
 * effective normal stress on the fault: as their product, with the normal stress taken at once
 * (ImmediateNormalStress) or with the delay of the regularization after Prakash and Clifton
 * (RegularizedNormalStress), or as what the flow of the shear zone leaves of that (ViscousFlow).
 * All of them supply
 *   LimitsFriction, whether the strength may be less than the product, see ViscousFlow,
 *   StepValues<Type>, what they keep of the points of the range during a sub-step,
 *   copyStorageToLocal(data, layerData, place),
 *   prepare(ctx, timeIndex, slipRate, values), which takes the slip rate at the start of the
 *     sub-step,
 *   at(values, pointIndex, normalStress), the normal stress of the strength under the effective one
 *     `normalStress`,
 *   at(values, pointIndex, stick, pressureSlope, slipRate, mu), the same at a trial slip rate, with
 *     the pressure of the shear heating resolved, for the arguments of rs::effectiveNormalStress;
 *     not if LimitsFriction is set, as the strength is no product then,
 *   isOpen(values, pointIndex, stick), whether the fault has no strength under the normal stress
 *     `stick`, and
 *   store(ctx, normalStress), which takes the normal stress of the strength at the end of the
 *     sub-step.
 */
namespace seissol::dr::friction_law {

/// The strength follows the normal stress at once.
template <typename Cfg>
class ImmediateNormalStress {
  public:
  using real = Real<Cfg>;

  static constexpr bool LimitsFriction = false;

  /// nothing: the strength does not remember the normal stress
  template <common::RangeType Type>
  struct StepValues {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepare(const FrictionLawContext<Cfg, Type>& /*ctx*/,
                                         std::uint32_t /*timeIndex*/,
                                         const PointValues<Cfg, Type>& /*slipRate*/,
                                         StepValues<Type>& /*values*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      at(const StepValues<Type>& /*values*/, std::uint32_t /*pointIndex*/, real normalStress) {
    return normalStress;
  }

  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S at(const StepValues<Type>& /*values*/,
                                                       std::uint32_t /*pointIndex*/,
                                                       S stick,
                                                       real pressureSlope,
                                                       S slipRate,
                                                       S mu) {
    return rs::effectiveNormalStress(stick, pressureSlope, slipRate, mu);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static bool
      isOpen(const StepValues<Type>& /*values*/, std::uint32_t /*pointIndex*/, real stick) {
    return stick >= static_cast<real>(0.0);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void store(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                       const PointValues<Cfg, Type>& /*normalStress*/) {}
};

/**
 * The strength follows the normal stress over some slip (see prakash_clifton): the friction
 * coefficient acts on a regularized normal stress, which is a state of the fault. In a sub-step, it
 * relaxes towards the effective normal stress at the time point, at the slip rate that the fault
 * has at the start. The friction coefficient itself takes the slip rate and the state variable at
 * once.
 */
template <typename Cfg>
class RegularizedNormalStress {
  public:
  using real = Real<Cfg>;

  static constexpr bool LimitsFriction = false;

  /// what a sub-step knows of the regularization before it has a slip rate
  template <common::RangeType Type>
  struct StepValues {
    /// the regularized normal stress at the start of the sub-step (Pa); not positive
    PointValues<Cfg, Type> previous{};
    /// how much of the way to the effective normal stress it goes (see relaxedShare)
    PointValues<Cfg, Type> share{};
  };

  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->regularizedNormalStress =
        layerData.var<LTSRegularizedNormalStress::NormalStress>(Cfg(), place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepare(const FrictionLawContext<Cfg, Type>& ctx,
                                         std::uint32_t timeIndex,
                                         const PointValues<Cfg, Type>& slipRate,
                                         StepValues<Type>& values) {
    const real duration = ctx.args->deltaT[timeIndex];
    const real vStar = ctx.data->drParameters.vStar;
    const real length = ctx.data->drParameters.prakashLength;
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      values.previous[pointIndex] = ctx.data->regularizedNormalStress[ctx.ltsFace][pointIndex];
      values.share[pointIndex] =
          prakash_clifton::relaxedShare(slipRate[pointIndex], duration, vStar, length);
    });
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      at(const StepValues<Type>& values, std::uint32_t pointIndex, real normalStress) {
    return prakash_clifton::relax(
        values.previous[pointIndex], normalStress, values.share[pointIndex]);
  }

  /**
   * The strength at the trial slip rate heats the fluid, whose pressure takes a part of the
   * effective normal stress away. With the share w of the relaxation, from the normal stress
   * sigma_0 on:
   *   sigma = sigma_0 + w (min(0, stick + slope mu V sigma) - sigma_0) ,
   * which is again the equation of rs::effectiveNormalStress, as long as the effective normal
   * stress is a compression. Where it is none, the regularized one falls towards zero, and no
   * farther.
   */
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S at(const StepValues<Type>& values,
                                                       std::uint32_t pointIndex,
                                                       S stick,
                                                       real pressureSlope,
                                                       S slipRate,
                                                       S mu) {
    const real previous = values.previous[pointIndex];
    const real share = values.share[pointIndex];
    const S compressed = rs::effectiveNormalStress(
        prakash_clifton::relax(previous, stick, share), share * pressureSlope, slipRate, mu);
    const real opening = prakash_clifton::relax(previous, static_cast<real>(0.0), share);
    return valueOf(compressed) < opening ? compressed : S(opening);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static bool
      isOpen(const StepValues<Type>& values, std::uint32_t pointIndex, real stick) {
    return stick >= static_cast<real>(0.0) &&
           at(values, pointIndex, static_cast<real>(0.0)) >= static_cast<real>(0.0);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void store(FrictionLawContext<Cfg, Type>& ctx,
                                       const PointValues<Cfg, Type>& normalStress) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->regularizedNormalStress[ctx.ltsFace][pointIndex] = normalStress[pointIndex];
    });
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NORMALSTRESS_H_
