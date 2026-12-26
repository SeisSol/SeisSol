// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "SolverRecording.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Storage.h"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <memory>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#include "WavePropagation/Solver/AnalyticalBoundary.h"
#pragma GCC diagnostic pop

#ifdef ACL_DEVICE
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Trace.h"

#include <cstring>
#include <utility>
#endif

namespace seissol::kernels {

/// Whether the configuration `Cfg` has the kernels of the boundary conditions the local integral
/// computes: a solver whose flux is nonlinear in its state has none of them (see the face types
/// it implements), and the code generator leaves them out of its configurations.
template <typename Cfg>
constexpr bool HasLocalBoundary = !std::is_void_v<kernel::fsgFlux<Cfg>>;

/**
 * The boundary conditions that the local integral of a cell computes: the free surface with
 * gravity, the Dirichlet condition and the analytical boundary (see BoundarySetup for what the
 * setup prepares for each face type), and what a condition folds into the local flux solver where
 * the corrector of the face does not apply it (appliesFoldApart). Both schemes of the local
 * integral run them: LinearCK adds their fluxes to what the faces of the cell lift into (the update
 * of its unknowns Q, or its flux buffer where the cell is weight-adjusted), LinearCKAnelastic to
 * the extended one (Qext), which its kernels of the boundary conditions take in its place.
 *
 * On a face with straight edges, the matrix of the face takes what a condition says of the state
 * outside into the flux. Where the cells may be curved, there is no one matrix per face: the
 * conditions then work at the points of the face. The corrector of the face reads zeros in place
 * of a neighbor there, and adds the flux of the cell's own trace alone; what the state outside adds
 * to it comes here, through the matrix of the face at its points, as the one of a neighbor would. A
 * condition that makes that state an affine map of the one inside has it at the points in
 * ExteriorState; the analytical boundary gives the state itself there. Which of the two it is, the
 * kernels of the conditions say by the operands they ask for.
 *
 * A boundary condition that the local integral computes lives here: its kernels, its contribution
 * on the host (apply()) and on the device (applyBatched(); for the analytical boundary, which
 * depends on the time, evaluateAnalyticalStates() and applyAnalyticalFlux()), and its FLOPs
 * (estimate()); the recorders of the device gather its data (see LocalIntegrationRecorder).
 */
template <typename Cfg>
class LocalBoundary {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    fsgFlux_.bindGlobals(*global.onHost);
    dirichletFlux_.bindGlobals(*global.onHost);
    nodalFlux_.bindGlobals(*global.onHost);
    foldedBoundaryFlux_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    deviceFsgFlux_.bindGlobals(*global.onDevice);
    deviceDirichletFlux_.bindGlobals(*global.onDevice);
    deviceNodalFlux_.bindGlobals(*global.onDevice);
    deviceFoldedBoundaryFlux_.bindGlobals(*global.onDevice);
#endif
  }

  /**
   * Adds the flux of the boundary condition of the side `face` of the cell `data` to `update` (the
   * update of the unknowns or the extended one; or the flux buffer of a weight-adjusted cell), if
   * the local integral computes it, for the step of the width `timeStepWidth` from `time`;
   * `timeIntegratedDoFs` is the time integral of the cell, from which the map a condition folds
   * into the local flux solver is lifted where the corrector does not apply it (appliesFoldApart).
   * The traces of the cell have to be written already (LTS::FaceTraces). The data of the face of a
   * condition is in `faces`, those of the layer of the cell (see Boundary).
   */
  void apply(std::size_t face,
             real* update,
             const real* timeIntegratedDoFs,
             LTS::Ref<Cfg>& data,
             LocalTmp<Cfg>& tmp,
             double time,
             double timeStepWidth,
             double gravitationalAcceleration,
             const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
             const BoundaryFacesOfLayer<Cfg>& faces) {
    // runs the kernel of a condition, with what it takes of the condition itself
    const auto run = [&](auto kernel, const auto&... condition) {
      bindOperands<Cfg>(kernel,
                        condition...,
                        operand<tensor::Q>(update),
                        operand<tensor::Qext>(update),
                        operand<tensor::I>(timeIntegratedDoFs),
                        operand<tensor::faceTrace>(data.template get<LTS::FaceTraces>()[face]),
                        heldBy(data.template get<LTS::LocalIntegration>(), face),
                        heldBy(data.template get<LTS::NeighboringIntegration>(), face));
      kernel.execute(face);
    };

    const auto faceType = data.template get<LTS::CellInformation>().faceTypes[face];
    // what the condition of the face folds into the local flux solver, where the corrector does
    // not apply it
    if (appliesFoldApart<Cfg>(faceType)) {
      run(foldedBoundaryFlux_);
    }

    // the face of the condition among those of its type (looked up for these alone: most cells have
    // no condition)
    const auto faceAmong = [&](const auto* facesOfType) -> const auto& {
      const auto slot = data.template get<LTS::BoundarySlots>()[face];
      assert(facesOfType != nullptr && slot != LTS::NoBoundarySlot);
      return facesOfType[slot];
    };
    switch (faceType) {
    case FaceType::FreeSurfaceGravity: {
      const real density = data.template get<LTS::Material>().local->getDensity();
      run(fsgFlux_,
          operand<tensor::g2m>(-2 * gravitationalAcceleration),
          operand<tensor::rho>(&density),
          operand<tensor::averageNormalDisplacement>(tmp.nodalAvgDisplacements[face].data()),
          heldBy(faceAmong(faces.gravity)));
      break;
    }
    case FaceType::Dirichlet: {
      run(dirichletFlux_, operand<tensor::dt>(timeStepWidth), heldBy(faceAmong(faces.dirichlet)));
      break;
    }
    case FaceType::Analytical: {
      alignas(Alignment) real state[tensor::INodal<Cfg>::size()];
      evaluateAnalyticalState(face, data, time, timeStepWidth, initConds, faces, state);
      run(nodalFlux_, operand<tensor::INodal>(state));
      break;
    }
    default:
      // no boundary condition of the local integral
      break;
    }
  }

  private:
  /// The state of the analytical boundary at the nodes of the face `face` (see AnalyticalFace),
  /// integrated over the step, into `state`.
  void evaluateAnalyticalState(std::size_t face,
                               LTS::Ref<Cfg>& data,
                               double time,
                               double timeStepWidth,
                               const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
                               const BoundaryFacesOfLayer<Cfg>& faces,
                               real* state) const {
    assert(initConds != nullptr);
    const auto applyAnalyticalSolution = ApplyAnalyticalSolution<Cfg>(initConds, data);
    const auto slot = data.template get<LTS::BoundarySlots>()[face];
    assert(faces.analytical != nullptr && slot != LTS::NoBoundarySlot);
    analyticalBoundary_.evaluate(
        faces.analytical[slot].nodes, applyAnalyticalSolution, state, time, timeStepWidth);
  }

  public:
  /**
   * Adds the fluxes of the boundary conditions of the side `face` of the cells of the table
   * `dataTable` that the local integral computes as a batch (the free surface with gravity, the
   * Dirichlet condition), on the device.
   */
  void applyBatched(SEISSOL_GPU_PARAM std::size_t face,
                    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
                    SEISSOL_GPU_PARAM double timeStepWidth,
                    SEISSOL_GPU_PARAM double gravitationalAcceleration,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    const ConditionalKey fsgKey(
        *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, face);
    if (dataTable.contains(fsgKey)) {
      auto& batch = dataTable[fsgKey];
      runBatch(
          deviceFsgFlux_,
          face,
          batch,
          runtime,
          operand<tensor::g2m>(-2 * gravitationalAcceleration),
          operand<tensor::averageNormalDisplacement>(inner_keys::Wp::Id::NodalAvgDisplacements),
          heldBy<GravitationalFreeSurfaceFace<Cfg>>(inner_keys::Wp::Id::BoundaryFace));
      if constexpr (appliesFoldApart<Cfg>(FaceType::FreeSurfaceGravity)) {
        runBatch(deviceFoldedBoundaryFlux_, face, batch, runtime);
      }
    }

    const ConditionalKey dirichletKey(
        *KernelNames::BoundaryConditions, *ComputationKind::Dirichlet, face);
    if (dataTable.contains(dirichletKey)) {
      auto& batch = dataTable[dirichletKey];
      runBatch(deviceDirichletFlux_,
               face,
               batch,
               runtime,
               operand<tensor::dt>(timeStepWidth),
               heldBy<DirichletFace<Cfg>>(inner_keys::Wp::Id::BoundaryFace));
      if constexpr (appliesFoldApart<Cfg>(FaceType::Dirichlet)) {
        runBatch(deviceFoldedBoundaryFlux_, face, batch, runtime);
      }
    }
#endif
  }

#ifdef ACL_DEVICE
  /**
   * The table of the cells of `dataTable` whose side `face` is an analytical boundary, the
   * boundary condition that depends on the time; nullptr if there are none.
   */
  static recording::BatchTable* analyticalEntry(recording::ConditionalTable& dataTable,
                                                std::size_t face) {
    using namespace seissol::recording;
    const ConditionalKey key(*KernelNames::BoundaryConditions, *ComputationKind::Analytical, face);
    return dataTable.contains(key) ? &dataTable[key] : nullptr;
  }

  /**
   * Evaluates the states of the analytical boundary at the nodes of the side `face` of the cells
   * of `entry` (see analyticalEntry()) on the host, into the scratch of `layer`, when the stream
   * gets to it, at the time `time` reads then; returns the number of these cells. The nodes of the
   * faces are in `faces`, those of `layer` on the host.
   */
  std::size_t
      evaluateAnalyticalStates(std::size_t face,
                               recording::BatchTable& entry,
                               LTS::Layer& layer,
                               const double* time,
                               double timeStepWidth,
                               const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
                               const BoundaryFacesOfLayer<Cfg>& faces,
                               parallel::runtime::StreamRuntime& runtime) {
    using namespace seissol::recording;
    // the indices the table holds, not a copy of them: the loop below runs when the stream gets to
    // it, after this scope
    const auto& cellIds =
        std::as_const(entry).get<unsigned>(inner_keys::Indices::Id::Cells)->getHostData();
    const std::size_t numElements = cellIds.size();
    auto* analytical = reinterpret_cast<real(*)[tensor::INodal<Cfg>::size()]>(
        layer.var<LTS::AnalyticScratch>(Cfg()));

    static const auto TraceName = monitoring::Trace::name("boundary conditions");
    const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
    runtime.enqueueLoop(
        numElements,
        [this, face, time, timeStepWidth, analytical, initConds, faces, &cellIds, &layer](
            std::size_t index) {
          const auto cellId = cellIds.at(index);
          auto data = layer.cellRef<Cfg>(cellId);

          alignas(Alignment) real dofsFaceBoundaryNodal[tensor::INodal<Cfg>::size()];

          assert(initConds != nullptr);
          const ApplyAnalyticalSolution<Cfg> applyAnalyticalSolution(initConds, data);

          const auto slot = data.template get<LTS::BoundarySlots>()[face];
          analyticalBoundary_.evaluate(faces.analytical[slot].nodes,
                                       applyAnalyticalSolution,
                                       dofsFaceBoundaryNodal,
                                       *time,
                                       timeStepWidth);

          std::memcpy(analytical[index], dofsFaceBoundaryNodal, sizeof(dofsFaceBoundaryNodal));
        });
    return numElements;
  }

  /**
   * Adds the nodal flux of the analytical boundary of the side `face` of the cells of `batch`, from
   * their states (see evaluateAnalyticalStates()), to their update.
   */
  void applyAnalyticalFlux(std::size_t face,
                           recording::BatchTable& batch,
                           parallel::runtime::StreamRuntime& runtime) {
    runBatch(deviceNodalFlux_,
             face,
             batch,
             runtime,
             operand<tensor::INodal>(recording::inner_keys::Wp::Id::Analytical));
  }
#endif

  /// Records the batches of the boundary conditions that the local integral computes for the
  /// cells of the copy or interior layer `layer`, into its table, on a device (see applyBatched()
  /// and analyticalEntry()): `derivatives`, `integrals` and `fluxTargets` hold the derivatives, the
  /// time integral and what the faces lift into of each cell of the layer (as the recorder of the
  /// local integral lays them out), `g` the gravitational acceleration, `hostFaces` and
  /// `deviceFaces` the data of the faces of the boundary conditions of the layer on the host and on
  /// the device (see Boundary).
  static void recordBatches(LTS::Layer& layer,
                            const std::vector<real*>& derivatives,
                            const std::vector<real*>& integrals,
                            const std::vector<real*>& fluxTargets,
                            double g,
                            const BoundaryFacesOfLayer<Cfg>& hostFaces,
                            const BoundaryFacesOfLayer<Cfg>& deviceFaces);

  /**
   * The FLOPs of the boundary condition of a face of the type `faceType` of the side `face`: those
   * of its kernels, not of the evaluation of its state (assumed to be negligible).
   */
  static PerformanceEstimate estimate(FaceType faceType, std::size_t face) {
    const auto fold =
        appliesFoldApart<Cfg>(faceType)
            ? SEISSOL_KERNEL_ESTIMATE(seissol::kernel::foldedBoundaryFlux<Cfg>,
                                      seissol::kernel::gpu_foldedBoundaryFlux<Cfg>)(face)
            : PerformanceEstimate{};
    return fold + estimateCondition(faceType, face);
  }

  private:
  static PerformanceEstimate estimateCondition(FaceType faceType, std::size_t face) {
    switch (faceType) {
    case FaceType::FreeSurfaceGravity:
      return SEISSOL_KERNEL_ESTIMATE(seissol::kernel::fsgFlux<Cfg>,
                                     seissol::kernel::gpu_fsgFlux<Cfg>)(face);
    case FaceType::Dirichlet:
      return SEISSOL_KERNEL_ESTIMATE(seissol::kernel::dirichletFlux<Cfg>,
                                     seissol::kernel::gpu_dirichletFlux<Cfg>)(face);
    case FaceType::Analytical:
      return SEISSOL_KERNEL_ESTIMATE(seissol::kernel::localFluxNodal<Cfg>,
                                     seissol::kernel::gpu_localFluxNodal<Cfg>)(face) +
             PerformanceEstimate::fromKernel<seissol::kernel::updateINodal<Cfg>>() *
                 Cfg::ConvergenceOrder;
    default:
      return {};
    }
  }

  /// Records the sides of the cells of `layer` with the face type `faceType` as a batch per side
  /// under `kind`: what the kernels of all conditions take of a cell (see runBatch), and what
  /// `record(face, set)` adds of the condition itself, for which `set(variable, ofCell)` sets the
  /// variable to the pointers `ofCell(cell)` of the cells of the batch.
  template <typename SolverBatchT, typename RecordT>
  static void recordSides(LTS::Layer& layer,
                          FaceType faceType,
                          recording::ComputationKind kind,
                          const std::vector<real*>& integrals,
                          const std::vector<real*>& fluxTargets,
                          const RecordT& record);

#ifdef ACL_DEVICE
  /// Runs the kernel of a condition for the sides `face` of the cells of `batch`, with what it
  /// takes of the condition itself (`condition`), as apply() does on the host.
  template <typename KernelT, typename... ConditionT>
  static void runBatch(KernelT kernel,
                       std::size_t face,
                       recording::BatchTable& batch,
                       parallel::runtime::StreamRuntime& runtime,
                       const ConditionT&... condition) {
    using namespace seissol::recording;
    bindOperandsBatched<Cfg>(
        kernel,
        batch,
        condition...,
        operand<tensor::Q>(inner_keys::Wp::Id::FluxTarget),
        operand<tensor::Qext>(inner_keys::Wp::Id::FluxTarget),
        operand<tensor::I>(inner_keys::Wp::Id::Idofs),
        operand<tensor::faceTrace>(inner_keys::Wp::Id::FaceTrace),
        heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData, face),
        heldBy<NeighboringIntegrationData<Cfg>>(inner_keys::Wp::Id::NeighborIntegrationData, face));
    runBatched<Cfg>(kernel, runtime, face);
  }
#endif

  kernel::fsgFlux<Cfg> fsgFlux_;
  kernel::dirichletFlux<Cfg> dirichletFlux_;
  kernel::localFluxNodal<Cfg> nodalFlux_;
  // what a boundary folds into the local flux solver, where the corrector does not apply it
  // (appliesFoldApart)
  kernel::foldedBoundaryFlux<Cfg> foldedBoundaryFlux_;
  AnalyticalBoundary<Cfg> analyticalBoundary_;

#ifdef ACL_DEVICE
  kernel::gpu_fsgFlux<Cfg> deviceFsgFlux_;
  kernel::gpu_dirichletFlux<Cfg> deviceDirichletFlux_;
  kernel::gpu_localFluxNodal<Cfg> deviceNodalFlux_;
  kernel::gpu_foldedBoundaryFlux<Cfg> deviceFoldedBoundaryFlux_;
#endif
};

template <typename Cfg>
template <typename SolverBatchT, typename RecordT>
void LocalBoundary<Cfg>::recordSides(LTS::Layer& layer,
                                     FaceType faceType,
                                     recording::ComputationKind kind,
                                     const std::vector<real*>& integrals,
                                     const std::vector<real*>& fluxTargets,
                                     const RecordT& record) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  auto& table = layer.getConditionalTable();
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  auto* dofs = layer.var<LTS::Dofs>(Cfg(), AllocationPlace::Device);
  auto* faceTraces = layer.var<LTS::FaceTracesDevice>(Cfg());
  auto* local = layer.var<LTS::LocalIntegration>(Cfg(), AllocationPlace::Device);
  auto* neighboring = layer.var<LTS::NeighboringIntegration>(Cfg(), AllocationPlace::Device);

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    std::vector<unsigned> cells;
    SolverBatchT solverBatch;
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (cellInformation[cell].faceTypes[face] == faceType) {
        cells.push_back(cell);
        solverBatch.add(layer, cell);
      }
    }
    if (cells.empty()) {
      continue;
    }

    const ConditionalKey key(*KernelNames::BoundaryConditions, *kind, face);
    if (table.contains(key)) {
      logError()
          << "Table key conflict detected. Problems with hashing in batch recording subsystem";
    }
    auto& batch = table[key];
    const auto set = [&](auto variable, const auto& ofCell) {
      std::vector<real*> pointers;
      pointers.reserve(cells.size());
      for (const auto cell : cells) {
        pointers.push_back(ofCell(cell));
      }
      batch.set(variable, pointers);
    };
    batch.set(inner_keys::Indices::Id::Cells, cells);
    set(inner_keys::Wp::Id::Dofs, [&](std::size_t cell) { return &dofs[cell][0]; });
    set(inner_keys::Wp::Id::Idofs, [&](std::size_t cell) { return integrals[cell]; });
    set(inner_keys::Wp::Id::FluxTarget, [&](std::size_t cell) { return fluxTargets[cell]; });
    set(inner_keys::Wp::Id::FaceTrace, [&](std::size_t cell) { return faceTraces[cell][face]; });
    set(inner_keys::Wp::Id::LocalIntegrationData,
        [&](std::size_t cell) { return reinterpret_cast<real*>(&local[cell]); });
    set(inner_keys::Wp::Id::NeighborIntegrationData,
        [&](std::size_t cell) { return reinterpret_cast<real*>(&neighboring[cell]); });
    solverBatch.setTo(batch);
    record(face, set);
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordBatches(LTS::Layer& layer,
                                       const std::vector<real*>& derivatives,
                                       const std::vector<real*>& integrals,
                                       const std::vector<real*>& fluxTargets,
                                       double g,
                                       const BoundaryFacesOfLayer<Cfg>& hostFaces,
                                       const BoundaryFacesOfLayer<Cfg>& deviceFaces) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  using SolverBatches = SolverBatchesOf<Cfg>;
  const auto* slots = layer.var<LTS::BoundarySlots>();
  const auto* surfaceSlots = layer.var<LTS::SurfaceSlots>();

  // the constants of the free surface with gravity, on the host: the device gets them with the
  // storage of the faces
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
        const auto* material =
            layer.cellRef<Cfg>(cell, AllocationPlace::Host).template get<LTS::Material>().local;
        const auto rho = material->getDensity();
        auto& constants = hostFaces.gravity[slots[cell][face]].fsgData;
        constants[0] = 1.0 / std::sqrt(rho * material->getLambdaBar());
        constants[1] = rho * g;
        constants[2] = rho;
      }
    }
  }

  auto* averageDisplacements =
      static_cast<real*>(layer.var<LTS::NodalAvgDisplacements>(Cfg(), AllocationPlace::Device));
  recordSides<typename SolverBatches::Flux>(
      layer,
      FaceType::FreeSurfaceGravity,
      ComputationKind::FreeSurfaceGravity,
      integrals,
      fluxTargets,
      [&](std::size_t face, const auto& set) {
        set(inner_keys::Wp::Id::BoundaryFace, [&](std::size_t cell) {
          return reinterpret_cast<real*>(&deviceFaces.gravity[slots[cell][face]]);
        });
        set(inner_keys::Wp::Id::Derivatives, [&](std::size_t cell) { return derivatives[cell]; });
        set(inner_keys::Wp::Id::FaceDisplacement, [&](std::size_t cell) {
          assert(deviceFaces.displacements != nullptr &&
                 surfaceSlots[cell][face] != LTS::NoSurfaceSlot);
          return &deviceFaces.displacements[surfaceSlots[cell][face]][0];
        });
        set(inner_keys::Wp::Id::NodalAvgDisplacements, [&](std::size_t /*cell*/) {
          auto* average = averageDisplacements;
          averageDisplacements += tensor::averageNormalDisplacement<Cfg>::size();
          return average;
        });
      });

  recordSides<typename SolverBatches::Flux>(
      layer,
      FaceType::Dirichlet,
      ComputationKind::Dirichlet,
      integrals,
      fluxTargets,
      [&](std::size_t face, const auto& set) {
        set(inner_keys::Wp::Id::BoundaryFace, [&](std::size_t cell) {
          return reinterpret_cast<real*>(&deviceFaces.dirichlet[slots[cell][face]]);
        });
      });

  recordSides<typename SolverBatches::Analytical>(
      layer,
      FaceType::Analytical,
      ComputationKind::Analytical,
      integrals,
      fluxTargets,
      [&](std::size_t /*face*/, const auto& set) {
        // the boundary evaluation writes the values of the n-th face of a batch to the n-th entry
        auto* states = reinterpret_cast<real*>(
            layer.var<LTS::AnalyticScratch>(Cfg(), AllocationPlace::Device));
        set(inner_keys::Wp::Id::Analytical, [&](std::size_t /*cell*/) {
          auto* state = states;
          states += tensor::INodal<Cfg>::size();
          return state;
        });
      });
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_
