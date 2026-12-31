// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>
#include <doctest/trompeloeil.hpp>

#include "Actor/AbstractTimeCluster.t.h"
#include "Actor/ActorState.t.h"
#include "Actor/ConcurrentClusters.t.h"
#include "Actor/StepParams.t.h"
#include "Actor/SyncPoints.t.h"
#include "Clustering/ClusterHistogram.t.h"
#include "Clustering/ClusterLadder.t.h"
#include "Clustering/LTSWeights.t.h"
#include "Clustering/LadderOptimizer.t.h"
#include "Clustering/LoopCosts.t.h"
#include "Clustering/Placement.t.h"
#include "Compute/ClusterClock.t.h"
#include "Halo/GhostCluster.t.h"
#include "Halo/HaloCheck.t.h"
#include "Halo/HaloMessages.t.h"
#include "Halo/TaskHaloTransport.t.h"
#include "Layout/CellTimestep.t.h"
#include "Layout/LtsSetup.t.h"
#include "Layout/MeshLayout.t.h"
#include "Plan/SuperStepRecorder.t.h"
#include "Plan/TimeSteppingPlan.t.h"
