// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DILATANCY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DILATANCY_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Physics/Dilatancy.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

/**
 * What the slip does to the pores of the shear zone: nothing (NoDilatancy), or it opens them
 * (SegallRiceDilatancy). The way of the fluid to them is a matter of the type that computes its
 * pressure (ThermalPressurization, DrainedDilatancy).
 */
namespace seissol::dr::friction_law {

/// The pores of the shear zone stay as they are.
template <typename Cfg>
class NoDilatancy {
  public:
  static constexpr bool Active = false;

  /// without a change of the porosity, there is nothing to keep of a sub-step
  template <common::RangeType Type>
  struct StepValues {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}
};

/**
 * The pores of the shear zone open while the fault slips, see dilatancy::PorosityStep. If no fluid
 * flows, its pressure falls by \f$1 / \beta\f$ times the change of the porosity, with the storage
 * \f$\beta\f$ of the shear zone, which is what the porosity grows by per unit of pressure. The
 * pores open at a constant rate over the sub-step, and the flow of the fluid leaves a share of the
 * fall, `StepValues::retained`, which the type sets that computes the pressure.
 */
template <typename Cfg>
class SegallRiceDilatancy {
  public:
  using real = Real<Cfg>;

  static constexpr bool Active = true;

  /// What the dilatancy of the points needs to know in a sub-step.
  template <common::RangeType Type>
  struct StepValues {
    /// see dilatancy::PorosityStep
    PointValues<Cfg, Type> porosity{};
    PointValues<Cfg, Type> coefficient{};
    PointValues<Cfg, Type> durationPerSlip{};
    /// the share of the fall of the pressure that is left on the fault when the sub-step ends
    PointValues<Cfg, Type> retained{};
    /// \f$V_0\f$ (m/s) and \f$1 / \beta\f$ (Pa)
    real referenceSlipRate{};
    real inverseStorage{};
  };

  /// Points `data` at the variables of the layer that the dilatancy has.
  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->porosity = layerData.var<LTSDilatancy::Porosity>(Cfg(), place);
    data->dilatancyCoefficient = layerData.var<LTSDilatancy::Coefficient>(Cfg(), place);
    data->dilatancySlipScale = layerData.var<LTSDilatancy::SlipScale>(Cfg(), place);
  }

  /// Sets `values` for the sub-step, the retained share to zero.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepare(const FrictionLawContext<Cfg, Type>& ctx,
                                         std::uint32_t timeIndex,
                                         StepValues<Type>& values) {
    const real duration = ctx.args->deltaT[timeIndex];
    values.referenceSlipRate = ctx.data->drParameters.dilatancyReferenceSlipRate;
    values.inverseStorage =
        static_cast<real>(1.0) / static_cast<real>(ctx.data->drParameters.dilatancyStorage);
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      values.porosity[pointIndex] = ctx.data->porosity[ctx.ltsFace][pointIndex];
      values.coefficient[pointIndex] = ctx.data->dilatancyCoefficient[ctx.ltsFace][pointIndex];
      values.durationPerSlip[pointIndex] =
          duration / ctx.data->dilatancySlipScale[ctx.ltsFace][pointIndex];
      values.retained[pointIndex] = 0;
    });
  }

  /// The change of the porosity over the sub-step at the slip rate `slipRate` (m/s), a real or a
  /// number that carries its derivative.
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      porosityChange(const StepValues<Type>& values, std::uint32_t pointIndex, S slipRate) {
    const dilatancy::PorosityStep<real> step{.porosity = values.porosity[pointIndex],
                                             .coefficient = values.coefficient[pointIndex],
                                             .referenceSlipRate = values.referenceSlipRate,
                                             .durationPerSlip = values.durationPerSlip[pointIndex]};
    return step.change(slipRate);
  }

  /// How much the opening of the pores at the slip rate `slipRate` (m/s) lowers the pressure of the
  /// fluid on the fault by the end of the sub-step (Pa).
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      pressureDrop(const StepValues<Type>& values, std::uint32_t pointIndex, S slipRate) {
    return undrainedPressureDrop(values, pointIndex, slipRate) * values.retained[pointIndex];
  }

  /// The same, if no fluid flowed.
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      undrainedPressureDrop(const StepValues<Type>& values, std::uint32_t pointIndex, S slipRate) {
    return porosityChange(values, pointIndex, slipRate) * values.inverseStorage;
  }

  /// Stores the porosity after a sub-step at the slip rate `slipRate(pointIndex)` (m/s).
  template <common::RangeType Type, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void store(FrictionLawContext<Cfg, Type>& ctx,
                                       const SlipRateT& slipRate,
                                       const StepValues<Type>& values) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->porosity[ctx.ltsFace][pointIndex] =
          values.porosity[pointIndex] + porosityChange(values, pointIndex, slipRate(pointIndex));
    });
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DILATANCY_H_
