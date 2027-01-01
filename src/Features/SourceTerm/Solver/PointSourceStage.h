// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCESTAGE_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCESTAGE_H_

#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/ClusterStage.h"
#include "Features/SourceTerm/Solver/PointSourceCluster.h"

#include <cstddef>
#include <memory>
#include <string>
#include <utility>

namespace seissol::kernels {

/// The point sources of a cell cluster, added to its cells after each prediction.
class PointSourceStage : public seissol::solver::ClusterStage {
  public:
  explicit PointSourceStage(std::unique_ptr<PointSourceCluster> sources)
      : sources_(std::move(sources)) {}

  [[nodiscard]] seissol::solver::StagePhase phase() const override {
    return seissol::solver::StagePhase::AfterPrediction;
  }

  [[nodiscard]] std::string name() const override { return "computePointSources"; }

  [[nodiscard]] std::size_t size() const override { return sources_->size(); }

  void setClock(const double* deviceClock) override { sources_->setClock(deviceClock); }

  void run(const seissol::solver::StepParams& params,
           parallel::runtime::StreamRuntime& runtime) override {
    sources_->addTimeIntegratedPointSources(params.time, params.timeStepSize, runtime);
  }

  private:
  std::unique_ptr<PointSourceCluster> sources_;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCESTAGE_H_
