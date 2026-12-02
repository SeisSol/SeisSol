// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LinearSlipWeakening.h"

#include "Core/Memory/Typedefs.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/kernel.h"
#include "Kernels/Precision.h"

namespace seissol::dr::friction_law::cpu {

void NoSpecialization::allocateAuxiliaryMemory(GlobalData* globalData) {
  resampleKrnlPrototype_.bindGlobals(*globalData);
}

void NoSpecialization::resampleSlipRate(
    real (&resampledSlipRate)[dr::misc::NumPaddedPoints],
    const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints]) const {
  auto resampleKrnl = resampleKrnlPrototype_;
  resampleKrnl.originalQ = slipRateMagnitude;
  resampleKrnl.resampledQ = resampledSlipRate;
  resampleKrnl.execute();
}
void BiMaterialFault::copyStorageToLocal(DynamicRupture::Layer& layerData) {
  regularizedStrength_ = layerData.var<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>();
}

} // namespace seissol::dr::friction_law::cpu
