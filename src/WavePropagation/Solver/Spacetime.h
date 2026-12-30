// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SPACETIME_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SPACETIME_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/Kernel.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cassert>
#include <limits>
#include <memory>

namespace seissol::kernels {

/// The predictor of the cells of the configuration `Cfg`: how the unknowns of a cell evolve over a
/// time step without its neighbors, and their time integral over the step. Each solver implements
/// it and gives the evolution a form of its own, which its TimeKernel evaluates; the threads of a
/// cluster call the same object at once.
template <typename Cfg>
class SpacetimeKernel : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;
  /// what the predictor of a step takes, as the solver of `Cfg` says (see StepCoefficients)
  using Step = StepCoefficients<Cfg>;

  ~SpacetimeKernel() override = default;

  /// Whether the device kernel can keep the time derivatives of a cell, for the cells that need
  /// none (see needsDerivatives). Otherwise, it writes them out for all cells of a layer.
  static constexpr bool KeepsDerivativesOnDevice = false;

  /// Whether the device has a kernel that corrects a cell and predicts its next step along, for the
  /// cells nobody else works on in between (see recording::JoinedStep). It then keeps the
  /// derivatives as the predictor does.
  static constexpr bool JoinsStepsOnDevice = false;

  /// The data of the faces of the boundary conditions of the layer the kernel computes (see
  /// Boundary), on the host: the free surface with gravity integrates its displacement there.
  void setBoundaryFaces(const BoundaryFacesOfLayer<Cfg>& faces) { boundaryFaces_ = faces; }

  /**
   * @brief Compute the space-time evolution (a.k.a. "derivatives") from the given DOFs.
   *
   * Includes an inline time integration; as that's needed for most subsequent operations.
   *
   * This step in essence equals the ADER-DG "predictor" step. Note that the exact method
   * for computing the space-time evolution may vary (e.g. CK vs STP); see the respective subfolder
   * names for more infos.
   *
   * @param coeffs What the predictor of a step takes (StepCoefficients: for the solvers that expand
   * their state alone, the coefficients of the integral over the step).
   * @param timeStepWidth The size of the current timestep
   * @param data Cell data reference object (contains references to all stored data arrays for that
   * cell)
   * @param tmp Local integration temporary data object (contains thread-local data for a cell; to
   * pass to the integration computation)
   * @param timeIntegrated Output: time integration data.
   * @param timeDerivativesOrSTP Output: space-time evolution; may be null if nobody needs it.
   * @param updateDisplacement Whether to update the displacements of the faces of a free surface
   * with gravity as well; those of the other faces are left to the cluster.
   */
  virtual void computeAder(const Step& coeffs,
                           double timeStepWidth,
                           LTS::Ref<Cfg>& data,
                           LocalTmp<Cfg>& tmp,
                           real* timeIntegrated,
                           real* timeDerivativesOrSTP,
                           bool updateDisplacement) = 0;

  /**
   * @brief computeAder for the batch the recorder noted (see recording::LocalIntegrationRecorder),
   * which also applies the volume term of the corrector once it has formed the time integral: to
   * the field, or to the extended field where a solver keeps one. The device has no volume kernel,
   * so LocalKernel::computeBatchedIntegral starts from there.
   */
  virtual void computeBatchedAder(const Step& coeffs,
                                  double timeStepWidth,
                                  LTS::Layer& layer,
                                  LocalTmp<Cfg>& tmp,
                                  recording::ConditionalTable& dataTable,
                                  bool updateDisplacement,
                                  seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /**
   * @brief Write the traces of the space-time evolution on one face: what a neighbor that evaluates
   * it over intervals of its own reads of the cell there, or the fault.
   *
   * @param timeDerivativesOrSTP The space-time evolution computeAder wrote.
   * @param face The face, in whose parametrisation by the cell the traces are written.
   * @param faceDerivatives Output: the traces, as the TimeKernel evaluates them (evaluateTrace).
   */
  virtual void computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                      std::size_t face,
                                      real* faceDerivatives) = 0;

  /**
   * @brief computeFaceDerivatives for the batch the recorder noted for the face, if it did (see
   * faceDerivativesKey), from the space-time evolution computeBatchedAder wrote.
   */
  virtual void
      computeBatchedFaceDerivatives(recording::ConditionalTable& dataTable,
                                    std::size_t face,
                                    seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  [[nodiscard]] virtual PerformanceEstimate metrics() const = 0;

  /// The cost of computeFaceDerivatives on one face.
  [[nodiscard]] virtual PerformanceEstimate faceDerivativesMetrics() const = 0;

  protected:
  BoundaryFacesOfLayer<Cfg> boundaryFaces_{};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SPACETIME_H_
