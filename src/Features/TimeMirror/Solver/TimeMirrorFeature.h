// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_TIMEMIRROR_SOLVER_TIMEMIRRORFEATURE_H_
#define SEISSOL_SRC_FEATURES_TIMEMIRROR_SOLVER_TIMEMIRRORFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "Features/TimeMirror/Solver/InstantaneousTimeMirrorManager.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <list>

namespace seissol::physics {

/**
 * The instantaneous time mirror as a feature of a run: if the run has one, it mirrors the waves at
 * its time, with a manager (a module of the run) that scales the velocities of the materials and
 * the time steps of the clusters there, and another that scales them back once the mirror is over.
 */
class TimeMirrorFeature : public solver::Feature {
  public:
  /// The time mirror that `parameters` describe, in the cells of `mesh`.
  TimeMirrorFeature(RunContext& run,
                    initializer::parameters::ITMParameters parameters,
                    initializer::parameters::WavePropagationParameters wavePropagation,
                    geometry::MeshReader& mesh,
                    Boundary::Storages& boundaryStorages);

  [[nodiscard]] const char* name() const override { return "time mirror"; }

  void initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) override;

  private:
  RunContext& run_;
  initializer::parameters::ITMParameters parameters_;
  initializer::parameters::WavePropagationParameters wavePropagation_;
  geometry::MeshReader& mesh_;
  // the data of the faces of the boundary conditions, which the mirrors set up the cells with again
  Boundary::Storages& boundaryStorages_;
  // (modules, which neither move nor get copied)
  std::list<InstantaneousTimeMirrorManager> managers_;
};

} // namespace seissol::physics

#endif // SEISSOL_SRC_FEATURES_TIMEMIRROR_SOLVER_TIMEMIRRORFEATURE_H_
