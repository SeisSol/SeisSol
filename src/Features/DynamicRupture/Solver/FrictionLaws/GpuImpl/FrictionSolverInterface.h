// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERINTERFACE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERINTERFACE_H_

#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Typedefs.h"

// A sycl-independent interface is required for interacting with the wp solver
// which, in its turn, is not supposed to know anything about SYCL
namespace seissol::dr::friction_law::gpu {
struct FrictionLawData {
  FrictionLawParameters drParameters;

  const ImpedancesAndEta* __restrict impAndEta{};
  const ImpedanceMatrices* __restrict impedanceMatrices{};
  /// Null unless the impedance of a face belongs to its nodes.
  const NodalImpedanceParameters* __restrict nodalImpedanceParams{};
  // CS = coordinate system
  const real (*__restrict stressSourceInFaultCS)[6][misc::NumPaddedPoints]{};
  const real (*__restrict cohesion)[misc::NumPaddedPoints]{};
  real (*__restrict mu)[misc::NumPaddedPoints]{};
  real (*__restrict accumulatedSlipMagnitude)[misc::NumPaddedPoints]{};
  real (*__restrict slip1)[misc::NumPaddedPoints]{};
  real (*__restrict slip2)[misc::NumPaddedPoints]{};
  real (*__restrict slipRateMagnitude)[misc::NumPaddedPoints]{};
  real (*__restrict slipRate1)[misc::NumPaddedPoints]{};
  real (*__restrict slipRate2)[misc::NumPaddedPoints]{};
  real (*__restrict ruptureTime)[misc::NumPaddedPoints]{};
  bool (*__restrict ruptureTimePending)[misc::NumPaddedPoints]{};
  real (*__restrict peakSlipRate)[misc::NumPaddedPoints]{};
  real (*__restrict traction1)[misc::NumPaddedPoints]{};
  real (*__restrict traction2)[misc::NumPaddedPoints]{};
  real (*__restrict imposedStatePlus)[tensor::QInterpolated::size()]{};
  real (*__restrict imposedStateMinus)[tensor::QInterpolated::size()]{};
  DREnergyOutput* __restrict energyData{};
  const DRGodunovData* __restrict godunovData{};
  const real (*__restrict stressSourcePressure)[misc::NumPaddedPoints]{};
  const real (*__restrict stressSourceOnset)[misc::NumPaddedPoints]{};
  const real (*__restrict stressSourceRiseTime)[misc::NumPaddedPoints]{};

  // be careful only for some FLs initialized:
  real (*__restrict dynStressTime)[misc::NumPaddedPoints]{};
  bool (*__restrict dynStressTimePending)[misc::NumPaddedPoints]{};

  const real (*__restrict qInterpolatedPlus)[misc::TimeSteps][tensor::QInterpolated::size()]{};
  const real (*__restrict qInterpolatedMinus)[misc::TimeSteps][tensor::QInterpolated::size()]{};

  // LSW
  const real (*__restrict dC)[misc::NumPaddedPoints]{};
  const real (*__restrict muS)[misc::NumPaddedPoints]{};
  const real (*__restrict muD)[misc::NumPaddedPoints]{};
  const real (*__restrict forcedRuptureTime)[misc::NumPaddedPoints]{};
  real (*__restrict regularizedStrength)[misc::NumPaddedPoints]{};

  // R+S
  const real (*__restrict a)[misc::NumPaddedPoints]{};
  const real (*__restrict sl0)[misc::NumPaddedPoints]{};
  real (*__restrict stateVariable)[misc::NumPaddedPoints]{};
  const real (*__restrict f0)[misc::NumPaddedPoints]{};
  const real (*__restrict muW)[misc::NumPaddedPoints]{};
  const real (*__restrict b)[misc::NumPaddedPoints]{};
  bool (*__restrict convergenceInner)[misc::NumPaddedPoints]{};
  bool (*__restrict convergenceOuter)[misc::NumPaddedPoints]{};

  // R+S FVW
  const real (*__restrict srW)[misc::NumPaddedPoints]{};

  // TP
  real (*__restrict temperature)[misc::NumPaddedPoints]{};
  real (*__restrict pressure)[misc::NumPaddedPoints]{};
  real (*__restrict theta)[misc::NumTpGridPoints][misc::NumPaddedPoints]{};
  real (*__restrict sigma)[misc::NumTpGridPoints][misc::NumPaddedPoints]{};
  const real (*__restrict halfWidthShearZone)[misc::NumPaddedPoints]{};
  const real (*__restrict hydraulicDiffusivity)[misc::NumPaddedPoints]{};

  // ISR
  const real (*__restrict imposedSlipDirection1)[misc::NumPaddedPoints]{};
  const real (*__restrict imposedSlipDirection2)[misc::NumPaddedPoints]{};

  // ISR/STF
  const real (*__restrict onsetTime)[misc::NumPaddedPoints]{};
  const real (*__restrict tauS)[misc::NumPaddedPoints]{};
  const real (*__restrict tauR)[misc::NumPaddedPoints]{};
  const real (*__restrict riseTime)[misc::NumPaddedPoints]{};
};

class FrictionSolverInterface : public seissol::dr::friction_law::FrictionSolver {
  public:
  explicit FrictionSolverInterface(const FrictionLawParameters& drParameters)
      : seissol::dr::friction_law::FrictionSolver(drParameters) {}
  ~FrictionSolverInterface() override = default;

  seissol::initializer::AllocationPlace allocationPlace() override {
    return seissol::initializer::AllocationPlace::Device;
  }

  static void copyStorageToLocal(FrictionLawData* data, DynamicRupture::Layer& layerData) {
    const seissol::initializer::AllocationPlace place =
        seissol::initializer::AllocationPlace::Device;
    data->impAndEta = layerData.var<DynamicRupture::ImpAndEta>(place);
    data->impedanceMatrices = layerData.var<DynamicRupture::ImpedanceMatrices>(place);
    if constexpr (NodalImpedance) {
      data->nodalImpedanceParams = layerData.var<DynamicRupture::NodalImpedanceParams>(place);
    }
    data->stressSourceInFaultCS = layerData.var<DynamicRupture::StressSourceInFaultCS>(place);
    data->mu = layerData.var<DynamicRupture::Mu>(place);
    data->accumulatedSlipMagnitude = layerData.var<DynamicRupture::AccumulatedSlipMagnitude>(place);
    data->slip1 = layerData.var<DynamicRupture::Slip1>(place);
    data->slip2 = layerData.var<DynamicRupture::Slip2>(place);
    data->slipRateMagnitude = layerData.var<DynamicRupture::SlipRateMagnitude>(place);
    data->slipRate1 = layerData.var<DynamicRupture::SlipRate1>(place);
    data->slipRate2 = layerData.var<DynamicRupture::SlipRate2>(place);
    data->ruptureTime = layerData.var<DynamicRupture::RuptureTime>(place);
    data->ruptureTimePending = layerData.var<DynamicRupture::RuptureTimePending>(place);
    data->peakSlipRate = layerData.var<DynamicRupture::PeakSlipRate>(place);
    data->traction1 = layerData.var<DynamicRupture::Traction1>(place);
    data->traction2 = layerData.var<DynamicRupture::Traction2>(place);
    data->imposedStatePlus = layerData.var<DynamicRupture::ImposedStatePlus>(place);
    data->imposedStateMinus = layerData.var<DynamicRupture::ImposedStateMinus>(place);
    data->energyData = layerData.var<DynamicRupture::DREnergyOutputVar>(place);
    data->godunovData = layerData.var<DynamicRupture::GodunovData>(place);
    data->dynStressTime = layerData.var<DynamicRupture::DynStressTime>(place);
    data->dynStressTimePending = layerData.var<DynamicRupture::DynStressTimePending>(place);
    data->qInterpolatedPlus = layerData.var<DynamicRupture::QInterpolatedPlus>(place);
    data->qInterpolatedMinus = layerData.var<DynamicRupture::QInterpolatedMinus>(place);
    data->stressSourcePressure = layerData.var<DynamicRupture::StressSourcePressure>(place);
    data->stressSourceOnset = layerData.var<DynamicRupture::StressSourceOnset>(place);
    data->stressSourceRiseTime = layerData.var<DynamicRupture::StressSourceRiseTime>(place);
  }

  protected:
  FrictionLawData dataHost_;
};
} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERINTERFACE_H_
