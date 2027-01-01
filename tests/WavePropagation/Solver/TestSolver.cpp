// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "ConfigBoundary.t.h"
#include "FlopCounting.t.h"

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
#include "AnelasticFold.t.h"
#endif // SEISSOL_KERNELS_LINEARCKANELASTIC

#ifdef SEISSOL_KERNELS_STP
#include "NodalSpaceTime.t.h" // IWYU pragma: keep
#include "STP.t.h"
#endif // SEISSOL_KERNELS_STP

#ifdef SEISSOL_KERNELS_NONLINEARCK
#include "DamageFaceFlux.t.h"
#include "DamageStop.t.h" // IWYU pragma: keep
#endif                    // SEISSOL_KERNELS_NONLINEARCK
