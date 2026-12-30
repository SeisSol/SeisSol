// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_NOPOREPRESSURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_NOPOREPRESSURE_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/// nothing changes the pressure of the pore fluid, which stays zero (see ThermalPressurization)
template <typename Cfg>
class NoPorePressure {
  public:
  using real = Real<Cfg>;

  static constexpr bool Active = false;
  static constexpr bool HasTemperature = false;
  /// whether the slip opens pores
  static constexpr bool Dilates = false;

  /// without a change of the pressure, a step has no coefficients
  template <common::RangeType Type>
  struct StepCoefficients {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real getFluidPressure(const FrictionLawContext<Cfg, Type>& /*ctx*/,
                                                  std::uint32_t /*pointIndex*/) {
    return 0;
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepareFluidPressure(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                                      std::uint32_t /*timeIndex*/,
                                                      StepCoefficients<Type>& /*step*/) {}

  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE static real fluidPressureOffset(const StepCoefficients<Type>& /*step*/,
                                                     std::uint32_t /*pointIndex*/,
                                                     S /*slipRate*/) {
    return 0;
  }
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real fluidPressureSlope(const StepCoefficients<Type>& /*step*/,
                                                    std::uint32_t /*pointIndex*/) {
    return 0;
  }

  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void
      updateFluidPressure(FrictionLawContext<Cfg, Type>& /*ctx*/,
                          const ShearHeatingT& /*shearHeating*/,
                          const SlipRateT& /*slipRate*/,
                          const StepCoefficients<Type>& /*step*/,
                          const PointArray<std::int32_t, Cfg, Type>* /*frozen*/ = nullptr) {}

  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void finalizeFluidPressure(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                                       const ShearHeatingT& /*shearHeating*/,
                                                       const SlipRateT& /*slipRate*/,
                                                       std::uint32_t /*timeIndex*/,
                                                       const StepCoefficients<Type>& /*step*/) {}
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_NOPOREPRESSURE_H_
