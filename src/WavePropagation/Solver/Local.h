// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCAL_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCAL_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/Kernel.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Substeps.h"

#include <cassert>

namespace seissol::kernels {

/// The local integration of the cells of the configuration `Cfg`, the first part of the corrector:
/// their volume integral, the traces of their time integrals on the faces, and the boundary
/// conditions that only need the cell itself. Each solver implements it; the threads of a cluster
/// call the same object at once.
template <typename Cfg>
class LocalKernel : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  protected:
  double gravitationalAcceleration_{9.81};
  const std::vector<std::unique_ptr<physics::InitialField>>* initConds_{nullptr};
  // the data of the faces of the boundary conditions of the layer the kernel computes, on the host
  BoundaryFacesOfLayer<Cfg> boundaryFaces_{};

  public:
  ~LocalKernel() override = default;
  void setGravitationalAcceleration(double g) { gravitationalAcceleration_ = g; }
  void setInitConds(decltype(initConds_) initConds) { this->initConds_ = initConds; }
  /// The data of the faces of the boundary conditions of the layer the kernel computes (see
  /// Boundary), on the host.
  void setBoundaryFaces(const BoundaryFacesOfLayer<Cfg>& faces) { boundaryFaces_ = faces; }

  physics::InitialField* getInitCond(size_t index) {
    const auto& condition = this->initConds_->at(index);
    return condition.get();
  }

  /**
   * @brief Compute the volume integral over the ADER space-time evolution, write the trace of the
   * time integral on every face, and compute the boundary conditions that only need the cell
   * itself.
   *
   * This step equals the first part of the ADER-DG "corrector"; that is, we compute the local
   * space-time volume integral, and write what the corrector of every face reads of the cell: the
   * trace of the time integral on the face (LTS::FaceTraces). The corrector itself runs in the
   * neighbor step, where the trace of the neighbor is there as well. Also, we compute some boundary
   * conditions that can be computed by only using the local cell data.
   *
   * @param timeIntegratedDoFs The time integral over the space-time predictor, as computed by the
   * SpacetimeKernel or the TimeKernel.
   * @param data Cell data reference object (contains references to all stored data arrays for that
   * cell)
   * @param tmp Cell-local temporary data from the SpacetimeKernel
   * @param time The current time in the simulation (needed e.g. for time dependent boundary
   * conditions)
   * @param timeStepWidth The current time step width
   */
  virtual void computeIntegral(real* timeIntegratedDoFs,
                               LTS::Ref<Cfg>& data,
                               LocalTmp<Cfg>& tmp,
                               double time,
                               double timeStepWidth) = 0;

  /**
   * @brief computeIntegral for the batches the recorders noted, without the volume integral: on the
   * device, SpacetimeKernel::computeBatchedAder has applied that already. The analytical boundary
   * is missing, too, which evaluateBatchedTimeDependentBc() adds. On the other hand, it writes all
   * that the cells leave on their faces (FaceOutputs), for which it takes `resetBuffers`: whether
   * the step is the first one of those that a neighbor with a larger time step takes at once; and
   * `substeps`, those of a neighbor with a smaller one.
   */
  virtual void computeBatchedIntegral(recording::ConditionalTable& dataTable,
                                      double timeStepWidth,
                                      bool resetBuffers,
                                      const Substeps<Cfg>& substeps,
                                      seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /**
   * Evaluates the time-dependent boundary conditions. The time at the start of the step is read
   * from `time` when the evaluation runs.
   */
  virtual void
      evaluateBatchedTimeDependentBc(recording::ConditionalTable& dataTable,
                                     LTS::Layer& layer,
                                     const double* time,
                                     double timeStepWidth,
                                     seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  [[nodiscard]] virtual PerformanceEstimate
      metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const = 0;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCAL_H_
