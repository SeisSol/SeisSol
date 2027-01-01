// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_DEVICEAUX_PLASTICITYAUX_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_DEVICEAUX_PLASTICITYAUX_H_

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <cstddef>
#include <cstdint>

namespace seissol::kernels::device::aux::plasticity {
/// The plastic correction of the nodes of the cells of a batch, one node per thread (see
/// model::plasticity::yieldOfNode and relaxNode): the nodal stresses hold their update afterwards,
/// isAdjustableVector marks the cells of the batch in which a node yields, and yieldedSteps, which
/// has one entry for each cell of the layer, counts the calls in which one did.
template <typename Cfg>
void plasticityNonlinear(Real<Cfg>** __restrict nodalStressTensors,
                         Real<Cfg>** __restrict pstrainPtr,
                         unsigned* __restrict isAdjustableVector,
                         std::int32_t* __restrict yieldedSteps,
                         const seissol::model::PlasticityData<Cfg>* __restrict plasticity,
                         const unsigned* __restrict cellIndices,
                         Real<Cfg> oneMinusIntegratingFactor,
                         std::size_t numElements,
                         void* streamPtr);
} // namespace seissol::kernels::device::aux::plasticity

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_DEVICEAUX_PLASTICITYAUX_H_
