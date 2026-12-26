// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Backmap.t.h"
#include "BatchData.t.h"
#include "Colormap.t.h"
#include "DataCollector.t.h"
#include "DeviceGraph.t.h"
#include "MemoryAllocator.t.h"
#include "SimulationSettings.t.h"
#include "Storage.t.h"
// after the storage test, whose descriptors it takes
#include "HostData.t.h"
#include "HostSnapshot.t.h"
