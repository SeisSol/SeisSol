// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_CPUIMPL_POREPRESSURE_DILATANCY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_CPUIMPL_POREPRESSURE_DILATANCY_H_

#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/Dilatancy.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/DrainedDilatancy.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/ThermalPressurization.h"

namespace seissol::dr::friction_law::cpu {

/// the dilatancy of the shear zone with a drainage, the same on the host and the device
template <typename Cfg>
using DrainedDilatancy = friction_law::DrainedDilatancy<Cfg>;

/// the thermal pressurization together with the dilatancy of the shear zone, the same on the host
/// and the device
template <typename Cfg>
using DilatantThermalPressurization =
    friction_law::ThermalPressurization<Cfg, SegallRiceDilatancy<Cfg>>;

} // namespace seissol::dr::friction_law::cpu

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_CPUIMPL_POREPRESSURE_DILATANCY_H_
