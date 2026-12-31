// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Misc.t.h"
#include "Output/CohesiveZone.t.h" // IWYU pragma: keep
#include "Output/DataTypes.t.h"
#include "Output/Geometry.t.h"
#include "Output/GeometryPrimitives.t.h"
#include "Output/OutputAux.t.h"
#include "Output/OutputPrecision.t.h"
#include "Output/PickpointSampling.t.h"
#include "Output/Variables.t.h"
#include "Physics/Dilatancy.t.h"           // IWYU pragma: keep
#include "Physics/Dual.t.h"                // IWYU pragma: keep
#include "Physics/FaultSkin.t.h"           // IWYU pragma: keep
#include "Physics/FaultStrength.t.h"       // IWYU pragma: keep
#include "Physics/NonlinearDamping.t.h"    // IWYU pragma: keep
#include "Physics/PrakashClifton.t.h"      // IWYU pragma: keep
#include "Physics/RateAndStateCommon.t.h"  // IWYU pragma: keep
#include "Physics/RoughnessDrag.t.h"       // IWYU pragma: keep
#include "Physics/SteadyStateFriction.t.h" // IWYU pragma: keep
#include "Physics/TPCommon.t.h"            // IWYU pragma: keep
#include "Physics/ViscousFlow.t.h"         // IWYU pragma: keep
#include "Physics/Weakening.t.h"           // IWYU pragma: keep
#include "Setup/FaultParameterDB.t.h"      // IWYU pragma: keep
#include "Setup/ReadParameters.t.h"
#include "Solver/AnisotropicSlipRate.t.h" // IWYU pragma: keep
#include "Solver/FaultOpening.t.h"        // IWYU pragma: keep
#include "Solver/FrictionSolverCommon.t.h"
#include "Solver/FrictionTimeRule.t.h" // IWYU pragma: keep
#include "Solver/PorePressure.t.h"     // IWYU pragma: keep
#include "Solver/RateAndState.t.h"     // IWYU pragma: keep
#include "Solver/RateAndStateLaws.t.h" // IWYU pragma: keep
#include "Solver/StateResampling.t.h"
#include "Solver/StrengthFit.t.h" // IWYU pragma: keep
#include "StressSources.t.h"
#include "Typedefs.t.h"
