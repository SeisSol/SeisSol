// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "CoefficientStructure.t.h" // IWYU pragma: keep
#include "InverseWeight.t.h"        // IWYU pragma: keep
#include "NodalCorrector.t.h"       // IWYU pragma: keep
#include "NodalEnergy.t.h"          // IWYU pragma: keep
// the volume term and the time derivatives of the solvers whose volume kernel forms the field
#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
#include "NodalDerivatives.t.h" // IWYU pragma: keep
#include "NodalVolume.t.h"      // IWYU pragma: keep
#endif
#include "WeightAdjusted.t.h" // IWYU pragma: keep
