// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "TimeMirrorFeature.h"

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "Features/TimeMirror/Solver/InstantaneousTimeMirrorManager.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <utility>

namespace seissol::physics {

TimeMirrorFeature::TimeMirrorFeature(
    RunContext& run,
    initializer::parameters::ITMParameters parameters,
    initializer::parameters::WavePropagationParameters wavePropagation,
    geometry::MeshReader& mesh,
    Boundary::Storages& boundaryStorages)
    : run_(run), parameters_(parameters), wavePropagation_(std::move(wavePropagation)), mesh_(mesh),
      boundaryStorages_(boundaryStorages) {}

void TimeMirrorFeature::initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!parameters_.itmEnabled) {
    return;
  }
  // fixed to one inversion (if you want more, add a loop here); the clusters exist since the
  // layout, and the mirrors scale their time steps
  auto& increaseManager = managers_.emplace_back(run_, parameters_, wavePropagation_);
  auto& decreaseManager = managers_.emplace_back(run_, parameters_, wavePropagation_);
  initializeTimeMirrorManagers(parameters_.itmVelocityScalingFactor,
                               parameters_.itmStartingTime,
                               &mesh_,
                               cells,
                               boundaryStorages_,
                               increaseManager,
                               decreaseManager,
                               parameters_,
                               &timeManager.getClusterLayout(),
                               timeManager.allClusters());
}

} // namespace seissol::physics
