// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NONLINEARDAMPING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NONLINEARDAMPING_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

/**
 * The nonlinear radiation damping as a term of a friction law: `at` gives the damping of a point,
 * with which the law solves for the slip rate (see nrd::slipRateOf). Either all points of a law are
 * damped (NonlinearDamping), or none is (Undamped).
 */
namespace seissol::dr::friction_law {

/// a friction law without nonlinear radiation damping
template <typename Cfg>
class Undamped {
  public:
  static constexpr bool Active = false;

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static nrd::NoDamping at(const FrictionLawContext<Cfg, Type>& /*ctx*/,
                                              std::uint32_t /*pointIndex*/) {
    return {};
  }
};

/// a friction law with nonlinear radiation damping
template <typename Cfg>
class NonlinearDamping {
  public:
  static constexpr bool Active = true;

  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->dampingStress = layerData.var<LTSNonlinearDamping::DampingStress>(Cfg(), place);
    data->dampingSlipRate = layerData.var<LTSNonlinearDamping::DampingSlipRate>(Cfg(), place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static nrd::Damping<Real<Cfg>> at(const FrictionLawContext<Cfg, Type>& ctx,
                                                       std::uint32_t pointIndex) {
    return {ctx.data->dampingStress[ctx.ltsFace][pointIndex],
            ctx.data->dampingSlipRate[ctx.ltsFace][pointIndex],
            ctx.data->drParameters.dampingExponent};
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_NONLINEARDAMPING_H_
