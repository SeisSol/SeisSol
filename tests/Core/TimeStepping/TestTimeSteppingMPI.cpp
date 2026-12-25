// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "MPI/ClusterPlacement.t.h"
#include "MPI/HaloCheck.t.h"
#include "MPI/MeasuredCosts.t.h"
#include "MPI/MpiRequestPool.t.h"
#include "MPI/NeighborLinks.t.h"
#include "MPI/StagedMpiHaloTransport.t.h"
