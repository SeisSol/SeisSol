// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_POREPRESSURE_NOPOREPRESSURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_POREPRESSURE_NOPOREPRESSURE_H_

#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/NoPorePressure.h"

namespace seissol::dr::friction_law::gpu {

/// a pore fluid whose pressure does not change, the same on the host and the device
template <typename Cfg>
using NoPorePressure = friction_law::NoPorePressure<Cfg>;

} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_POREPRESSURE_NOPOREPRESSURE_H_
