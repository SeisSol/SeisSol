// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Clustering/ClusterHistogram.t.h"
#include "Clustering/ClusterLadder.t.h"
#include "Clustering/LTSWeights.t.h"
#include "Clustering/LadderOptimizer.t.h"
#include "DerivedOutput.t.h"
#include "DeviceGraph.t.h"
#include "DirichletCondition.t.h"
#include "FaceMap.t.h"
#include "LoadGrids.t.h"
#include "LtsSetup.t.h"
#include "MaterialCheck.t.h"
#include "MeshData.t.h"
#include "OutputRegions.t.h"
#include "ParameterReader.t.h"
#include "Parameters/DRParameters.t.h"
#include "Parameters/InitializationParameters.t.h"
#include "Parameters/ModelParameters.t.h"
#include "Parameters/OutputParameters.t.h"
#include "Parameters/ParameterOverrides.t.h"
#include "Parameters/ScriptParameters.t.h"
#include "PointMapper.t.h"
#include "Preflight.t.h"
#include "PreflightScripts.t.h"
