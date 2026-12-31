// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "ConfigBoundary.t.h"
#include "FaceOutputs.t.h" // IWYU pragma: keep
#include "FlopCounting.t.h"
#include "JoinedStep.t.h"
#include "NeighborIntegrals.t.h" // IWYU pragma: keep
#include "SurfaceTrace.t.h"      // IWYU pragma: keep

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
#include "AnelasticFold.t.h"
#endif // SEISSOL_KERNELS_LINEARCKANELASTIC

#ifdef SEISSOL_KERNELS_STP
#include "NodalSpaceTime.t.h" // IWYU pragma: keep
#include "STP.t.h"
#endif // SEISSOL_KERNELS_STP
