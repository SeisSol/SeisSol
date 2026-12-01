// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "FSRMReader.t.h"
#include "PointSource.t.h"
#include "PointSourceCluster.t.h"

#ifdef USE_NETCDF
#include "NRFReader.t.h"
#endif // USE_NETCDF
