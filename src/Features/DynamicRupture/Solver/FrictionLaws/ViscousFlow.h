// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_VISCOUSFLOW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_VISCOUSFLOW_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/ViscousFlow.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/**
 * The strength of a law of rate and state whose shear zone flows where that takes less traction
 * than the friction (see viscous_flow); the friction follows the normal stress at once. Next to
 * what NormalStress.h lists, it supplies friction() and limit().
 */
template <typename Cfg>
class ViscousFlow {
  public:
  using real = Real<Cfg>;

  /// the flow limits the friction, see friction() and limit()
  static constexpr bool LimitsFriction = true;

  /// the flow at the points of the range
  template <common::RangeType Type>
  struct StepValues {
    /// see viscous_flow::Flow
    PointValues<Cfg, Type> stress{};
    PointValues<Cfg, Type> inverseExponent{};
    real logReferenceSlipRate{};

    /// the flow at a point
    [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE viscous_flow::Flow<real>
        flow(std::uint32_t pointIndex) const {
      return {.stress = stress[pointIndex],
              .inverseExponent = inverseExponent[pointIndex],
              .logReferenceSlipRate = logReferenceSlipRate};
    }
  };

  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->flowStress = layerData.var<LTSViscousFlow::Stress>(Cfg(), place);
    data->flowInverseExponent = layerData.var<LTSViscousFlow::InverseExponent>(Cfg(), place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepare(const FrictionLawContext<Cfg, Type>& ctx,
                                         std::uint32_t /*timeIndex*/,
                                         const PointValues<Cfg, Type>& /*slipRate*/,
                                         StepValues<Type>& values) {
    values.logReferenceSlipRate = vmath::log(ctx.data->drParameters.flowReferenceSlipRate);
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      values.stress[pointIndex] = ctx.data->flowStress[ctx.ltsFace][pointIndex];
      values.inverseExponent[pointIndex] = ctx.data->flowInverseExponent[ctx.ltsFace][pointIndex];
    });
  }

  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      at(const StepValues<Type>& /*values*/, std::uint32_t /*pointIndex*/, S normalStress) {
    return valueOf(normalStress) < 0 ? normalStress : S(static_cast<real>(0.0));
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static bool
      isOpen(const StepValues<Type>& /*values*/, std::uint32_t /*pointIndex*/, real stick) {
    return stick >= static_cast<real>(0.0);
  }

  /// the friction coefficient that the fault shows at the slip rate `slipRate` under the normal
  /// stress `normalStress`, negative in compression, if the law has the one `mu` for it
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real friction(const StepValues<Type>& values,
                                                                std::uint32_t pointIndex,
                                                                real slipRate,
                                                                real mu,
                                                                real normalStress) {
    return values.flow(pointIndex).friction(slipRate, mu, -normalStress);
  }

  /// the same with derivatives by the slip rate, see viscous_flow::Flow::limit; `pressing` is the
  /// normal stress, here positive in compression
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real limit(const StepValues<Type>& values,
                                                             std::uint32_t pointIndex,
                                                             Dual<real> slipRate,
                                                             Dual<real>& mu,
                                                             real pressing) {
    return values.flow(pointIndex).limit(slipRate, mu, pressing);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void store(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                       const PointValues<Cfg, Type>& /*normalStress*/) {}
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_VISCOUSFLOW_H_
