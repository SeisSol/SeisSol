// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "FrictionLaws/AnisotropicSlipRate.t.h" // IWYU pragma: keep
#include "FrictionLaws/Dual.t.h"                // IWYU pragma: keep
#include "FrictionLaws/FrictionSolverCommon.t.h"
#include "FrictionLaws/RateAndState.t.h"       // IWYU pragma: keep
#include "FrictionLaws/RateAndStateCommon.t.h" // IWYU pragma: keep
#include "FrictionLaws/RateAndStateLaws.t.h"   // IWYU pragma: keep
#include "FrictionLaws/TPCommon.t.h"           // IWYU pragma: keep
#include "Misc.t.h"
#include "Output/DataTypes.t.h"
#include "Output/Geometry.t.h"
#include "Output/GeometryPrimitives.t.h"
#include "Output/OutputAux.t.h"
#include "Output/PickpointSampling.t.h"
#include "Output/Variables.t.h"
#include "StressSources.t.h"
#include "Typedefs.t.h"
