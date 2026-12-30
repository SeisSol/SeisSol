// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DRAINEDDILATANCY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DRAINEDDILATANCY_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/Dilatancy.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/**
 * The pores of the shear zone open while the fault slips (SegallRiceDilatancy), and the fluid comes
 * in from the rock beside it the faster, the farther its pressure \f$p\f$ has fallen: "membrane
 * diffusion" (Segall et al., 2010, doi:10.1029/2010JB007449),
 * \f[ \frac{\partial p}{\partial t} =
 *     -\frac{p}{t_f} - \frac{1}{\beta} \frac{\partial \phi}{\partial t}. \f]
 * The time \f$t_f\f$ of the drainage is a parameter of the point. The pressure is the change since
 * the start; it has the sign of a stress here, so that a fall is positive. The heating of the shear
 * zone does not change it; for that, there is ThermalPressurization, which knows the way of the
 * fluid itself.
 */
template <typename Cfg>
class DrainedDilatancy {
  public:
  using real = Real<Cfg>;

  static constexpr bool Active = true;
  static constexpr bool Dilates = true;
  static constexpr bool HasTemperature = false;

  /// what a sub-step keeps of the points of a range
  template <common::RangeType Type>
  struct StepCoefficients {
    /// the pressure when the sub-step ends if the pores do not change
    PointValues<Cfg, Type> pressureOffset{};
    SegallRiceDilatancy<Cfg>::template StepValues<Type> dilatancy{};
  };

  /// Points `data` at the variables of the layer that the dilatancy and the drainage have.
  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    SegallRiceDilatancy<Cfg>::copyStorageToLocal(data, layerData, place);
    data->pressure = layerData.var<LTSDrainage::Pressure>(Cfg(), place);
    data->drainageTime = layerData.var<LTSDrainage::DrainageTime>(Cfg(), place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real getFluidPressure(const FrictionLawContext<Cfg, Type>& ctx,
                                                  std::uint32_t pointIndex) {
    return ctx.data->pressure[ctx.ltsFace][pointIndex];
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepareFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                                                      std::uint32_t timeIndex,
                                                      StepCoefficients<Type>& step) {
    SegallRiceDilatancy<Cfg>::prepare(ctx, timeIndex, step.dilatancy);
    const real duration = ctx.args->deltaT[timeIndex];
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real times = duration / ctx.data->drainageTime[ctx.ltsFace][pointIndex];
      const real decay = vmath::expm1(-times);
      const real pressure = ctx.data->pressure[ctx.ltsFace][pointIndex];
      step.pressureOffset[pointIndex] = pressure + pressure * decay;
      step.dilatancy.retained[pointIndex] = tp::meanDecay(times, decay);
    });
  }

  /// the pressure when the sub-step ends, at the slip rate `slipRate` (m/s), a real or a number
  /// that carries its derivative
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S fluidPressureOffset(
      const StepCoefficients<Type>& step, std::uint32_t pointIndex, S slipRate) {
    return step.pressureOffset[pointIndex] +
           SegallRiceDilatancy<Cfg>::pressureDrop(step.dilatancy, pointIndex, slipRate);
  }
  /// the shear heating leaves the pressure as it is
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real fluidPressureSlope(const StepCoefficients<Type>& /*step*/,
                                                    std::uint32_t /*pointIndex*/) {
    return 0;
  }

  /// Sets the pressure to the one at the slip rate `slipRate(pointIndex)`, but at the points that
  /// `frozen` marks.
  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void
      updateFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                          const ShearHeatingT& /*shearHeating*/,
                          const SlipRateT& slipRate,
                          const StepCoefficients<Type>& step,
                          const PointArray<std::int32_t, Cfg, Type>* frozen = nullptr) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      // without a branch, see RateAndState::updateStateVariableIterative
      const bool keep = frozen != nullptr && (*frozen)[pointIndex] != 0;
      const real pressure = fluidPressureOffset(step, pointIndex, slipRate(pointIndex));
      const real previousPressure = ctx.data->pressure[ctx.ltsFace][pointIndex];
      ctx.data->pressure[ctx.ltsFace][pointIndex] = keep ? previousPressure : pressure;
    });
  }

  /// Stores the pressure and the porosity after the sub-step, at the slip rate that the solve
  /// settled on.
  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void finalizeFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                                                       const ShearHeatingT& shearHeating,
                                                       const SlipRateT& slipRate,
                                                       std::uint32_t /*timeIndex*/,
                                                       const StepCoefficients<Type>& step) {
    SegallRiceDilatancy<Cfg>::store(ctx, slipRate, step.dilatancy);
    updateFluidPressure(ctx, shearHeating, slipRate, step);
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_DRAINEDDILATANCY_H_
