// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWDATA_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWDATA_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/**
 * The faces of a layer as a friction law sees them: pointers into the storage of the layer, on
 * the host or on the device (see copyCommonStorageToLocal), and the parameters of the law. Each
 * law points the members only it reads at its own variables.
 */
template <typename Cfg>
struct FrictionLawData {
  using real = Real<Cfg>;

  FrictionLawParameters<Real<Cfg>> drParameters;

  const ImpedancesAndEta<Cfg>* __restrict impAndEta{};
  const ImpedanceMatrices<Cfg>* __restrict impedanceMatrices{};
  const FaultSkin<Cfg>* __restrict skin{};
  // CS = coordinate system
  const real (*__restrict stressSourceInFaultCS)[6][misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict cohesion)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict mu)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict accumulatedSlipMagnitude)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict slip1)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict slip2)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict slipRateMagnitude)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict slipRate1)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict slipRate2)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict ruptureTime)[misc::NumPaddedPoints<Cfg>]{};
  bool (*__restrict ruptureTimePending)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict peakSlipRate)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict traction1)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict traction2)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict imposedStatePlus)[tensor::QInterpolated<Cfg>::size()]{};
  real (*__restrict imposedStateMinus)[tensor::QInterpolated<Cfg>::size()]{};
  DREnergyOutput<Cfg>* __restrict energyData{};
  const DRGodunovData<Cfg>* __restrict godunovData{};
  const real (*__restrict stressSourcePressure)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict stressSourceOnset)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict stressSourceRiseTime)[misc::NumPaddedPoints<Cfg>]{};

  // the drag of the roughness of the fault; null without one
  const real (*__restrict dragStiffness)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict dragLimit)[misc::NumPaddedPoints<Cfg>]{};

  // the gap of a fault that may open (see opening::Gap); null for one that may not
  const real (*__restrict tensileStrength)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict bondDistance)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict gapPressureLoss)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict gapPressureLossWidth)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict gap)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict opening)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict openingRate)[misc::NumPaddedPoints<Cfg>]{};
  double (*__restrict openingEnergy)[misc::NumPaddedPoints<Cfg>]{};

  // be careful only for some FLs initialized:
  real (*__restrict dynStressTime)[misc::NumPaddedPoints<Cfg>]{};
  bool (*__restrict dynStressTimePending)[misc::NumPaddedPoints<Cfg>]{};

  const real (*__restrict qInterpolatedPlus)[misc::TimeSteps<Cfg>]
                                            [tensor::QInterpolated<Cfg>::size()]{};
  const real (*__restrict qInterpolatedMinus)[misc::TimeSteps<Cfg>]
                                             [tensor::QInterpolated<Cfg>::size()]{};

  // LSW
  const real (*__restrict dC)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict muS)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict muD)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict forcedRuptureTime)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict regularizedStrength)[misc::NumPaddedPoints<Cfg>]{};

  // nonlinear radiation damping
  const real (*__restrict dampingStress)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict dampingSlipRate)[misc::NumPaddedPoints<Cfg>]{};

  // R+S
  const real (*__restrict a)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict sl0)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict stateVariable)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict f0)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict muW)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict b)[misc::NumPaddedPoints<Cfg>]{};
  std::uint32_t (*__restrict unconvergedSlipRates)[misc::NumPaddedPoints<Cfg>]{};
  std::uint32_t (*__restrict unconvergedStates)[misc::NumPaddedPoints<Cfg>]{};
  /// only with RegularizedNormalStress
  real (*__restrict regularizedNormalStress)[misc::NumPaddedPoints<Cfg>]{};
  /// only with ViscousFlow
  const real (*__restrict flowStress)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict flowInverseExponent)[misc::NumPaddedPoints<Cfg>]{};

  // R+S FVW
  const real (*__restrict srW)[misc::NumPaddedPoints<Cfg>]{};

  // TP; the pressure also with DrainedDilatancy
  real (*__restrict temperature)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict pressure)[misc::NumPaddedPoints<Cfg>]{};
  /// the grid points of a face follow each other; see LTSThermalPressurization::Theta
  real (*__restrict theta)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict pressureSpectrum)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict halfWidthShearZone)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict hydraulicDiffusivity)[misc::NumPaddedPoints<Cfg>]{};

  // dilatancy; the drainage only with DrainedDilatancy
  real (*__restrict porosity)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict dilatancyCoefficient)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict dilatancySlipScale)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict drainageTime)[misc::NumPaddedPoints<Cfg>]{};

  // ISR
  const real (*__restrict imposedSlipDirection1)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict imposedSlipDirection2)[misc::NumPaddedPoints<Cfg>]{};

  // ISR/STF
  const real (*__restrict onsetTime)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict tauS)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict tauR)[misc::NumPaddedPoints<Cfg>]{};
  const real (*__restrict riseTime)[misc::NumPaddedPoints<Cfg>]{};
};

/// Points the members of `data` that every friction law reads at the variables of the faces of
/// `layerData`, where `place` holds them.
template <typename Cfg>
void copyCommonStorageToLocal(FrictionLawData<Cfg>* data,
                              DynamicRupture::Layer& layerData,
                              seissol::initializer::AllocationPlace place) {
  data->impAndEta = layerData.var<DynamicRupture::ImpAndEta>(Cfg(), place);
  data->impedanceMatrices = layerData.var<DynamicRupture::ImpedanceMatrices>(Cfg(), place);
  data->skin = layerData.var<DynamicRupture::Skin>(Cfg(), place);
  data->stressSourceInFaultCS = layerData.var<DynamicRupture::StressSourceInFaultCS>(Cfg(), place);
  data->mu = layerData.var<DynamicRupture::Mu>(Cfg(), place);
  data->accumulatedSlipMagnitude =
      layerData.var<DynamicRupture::AccumulatedSlipMagnitude>(Cfg(), place);
  data->slip1 = layerData.var<DynamicRupture::Slip1>(Cfg(), place);
  data->slip2 = layerData.var<DynamicRupture::Slip2>(Cfg(), place);
  data->slipRateMagnitude = layerData.var<DynamicRupture::SlipRateMagnitude>(Cfg(), place);
  data->slipRate1 = layerData.var<DynamicRupture::SlipRate1>(Cfg(), place);
  data->slipRate2 = layerData.var<DynamicRupture::SlipRate2>(Cfg(), place);
  data->ruptureTime = layerData.var<DynamicRupture::RuptureTime>(Cfg(), place);
  data->ruptureTimePending = layerData.var<DynamicRupture::RuptureTimePending>(Cfg(), place);
  data->peakSlipRate = layerData.var<DynamicRupture::PeakSlipRate>(Cfg(), place);
  data->traction1 = layerData.var<DynamicRupture::Traction1>(Cfg(), place);
  data->traction2 = layerData.var<DynamicRupture::Traction2>(Cfg(), place);
  data->imposedStatePlus = layerData.var<DynamicRupture::ImposedStatePlus>(Cfg(), place);
  data->imposedStateMinus = layerData.var<DynamicRupture::ImposedStateMinus>(Cfg(), place);
  data->energyData = layerData.var<DynamicRupture::DREnergyOutputVar>(Cfg(), place);
  data->godunovData = layerData.var<DynamicRupture::GodunovData>(Cfg(), place);
  data->dynStressTime = layerData.var<DynamicRupture::DynStressTime>(Cfg(), place);
  data->dynStressTimePending = layerData.var<DynamicRupture::DynStressTimePending>(Cfg(), place);
  data->qInterpolatedPlus = layerData.var<DynamicRupture::QInterpolatedPlus>(Cfg(), place);
  data->qInterpolatedMinus = layerData.var<DynamicRupture::QInterpolatedMinus>(Cfg(), place);
  data->stressSourcePressure = layerData.var<DynamicRupture::StressSourcePressure>(Cfg(), place);
  data->stressSourceOnset = layerData.var<DynamicRupture::StressSourceOnset>(Cfg(), place);
  data->stressSourceRiseTime = layerData.var<DynamicRupture::StressSourceRiseTime>(Cfg(), place);
  if (layerData.has<DynamicRupture::DragStiffness>()) {
    data->dragStiffness = layerData.var<DynamicRupture::DragStiffness>(Cfg(), place);
    data->dragLimit = layerData.var<DynamicRupture::DragLimit>(Cfg(), place);
  }
  if (layerData.has<DynamicRupture::Gap>()) {
    data->tensileStrength = layerData.var<DynamicRupture::TensileStrength>(Cfg(), place);
    data->bondDistance = layerData.var<DynamicRupture::BondDistance>(Cfg(), place);
    data->gapPressureLoss = layerData.var<DynamicRupture::GapPressureLoss>(Cfg(), place);
    data->gapPressureLossWidth = layerData.var<DynamicRupture::GapPressureLossWidth>(Cfg(), place);
    data->gap = layerData.var<DynamicRupture::Gap>(Cfg(), place);
    data->opening = layerData.var<DynamicRupture::Opening>(Cfg(), place);
    data->openingRate = layerData.var<DynamicRupture::OpeningRate>(Cfg(), place);
    data->openingEnergy = layerData.var<DynamicRupture::OpeningEnergy>(Cfg(), place);
  }
}

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWDATA_H_
