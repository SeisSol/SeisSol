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
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <memory>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#include "WavePropagation/Solver/AnalyticalBoundary.h"
#pragma GCC diagnostic pop

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Trace.h"
#include "WavePropagation/Solver/CellData.h"

#include <cstring>
#include <utility>
#endif

namespace seissol::kernels {

/**
 * The boundary conditions that the local integral of a cell computes: the free surface with
 * gravity, the Dirichlet condition and the analytical boundary (see BoundarySetup for what the
 * setup prepares for each face type). Both schemes of the local integral run them: LinearCK adds
 * their fluxes to the update of the unknowns of the cell (Q), LinearCKAnelastic to the extended
 * one (Qext), which its kernels of the boundary conditions take in its place.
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

  /// whether the kernels of the boundary conditions add to the extended update (Qext)
  static constexpr bool ExtendedUpdate = requires(kernel::fsgFlux<Cfg> kernel) { kernel.Qext; };

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    fsgFlux_.bindGlobals(*global.onHost);
    dirichletFlux_.bindGlobals(*global.onHost);
    nodalFlux_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    deviceFsgFlux_.bindGlobals(*global.onDevice);
    deviceDirichletFlux_.bindGlobals(*global.onDevice);
    deviceNodalFlux_.bindGlobals(*global.onDevice);
#endif
  }

  /**
   * Adds the flux of the boundary condition of the side `face` of the cell `data` to `update` (Q
   * or Qext, see ExtendedUpdate), if the local integral computes it, for the step of the width
   * `timeStepWidth` from `time`; `timeIntegratedDoFs` is the time integral of the cell, which the
   * kernels prefetch from.
   */
  void apply(std::size_t face,
             real* update,
             const real* timeIntegratedDoFs,
             LTS::Ref<Cfg>& data,
             LocalTmp<Cfg>& tmp,
             double time,
             double timeStepWidth,
             double gravitationalAcceleration,
             const std::vector<std::unique_ptr<physics::InitialField>>* initConds) {
    switch (data.template get<LTS::CellInformation>().faceTypes[face]) {
    case FaceType::FreeSurfaceGravity: {
      auto kernel = fsgFlux_;
      kernel.g2m = -2 * gravitationalAcceleration;

      const real localRho = data.template get<LTS::Material>().local->getDensity();
      kernel.rho = &localRho;
      kernel.averageNormalDisplacement = tmp.nodalAvgDisplacements[face].data();

      setUpdate(kernel, update);
      kernel.AminusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];

      kernel.execute(face);
      break;
    }
    case FaceType::Dirichlet: {
      const auto* dirichletOffset = data.template get<LTS::BoundaryMapping>()[face].dirichletOffset;
      assert(dirichletOffset != nullptr);

      auto kernel = dirichletFlux_;
      kernel.dirichletOffset = dirichletOffset;
      kernel.dt = timeStepWidth;

      setUpdate(kernel, update);
      kernel.AminusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];

      kernel.execute(face);
      break;
    }
    case FaceType::Analytical: {
      assert(initConds != nullptr);
      const auto applyAnalyticalSolution = ApplyAnalyticalSolution<Cfg>(initConds, data);

      alignas(Alignment) real dofsFaceBoundaryNodal[tensor::INodal<Cfg>::size()];
      analyticalBoundary_.evaluate(data.template get<LTS::BoundaryMapping>()[face],
                                   applyAnalyticalSolution,
                                   dofsFaceBoundaryNodal,
                                   time,
                                   timeStepWidth);

      auto kernel = nodalFlux_;
      setUpdate(kernel, update);
      kernel.INodal = dofsFaceBoundaryNodal;
      if constexpr (requires { kernel._prefetch.I; }) {
        kernel._prefetch.I = timeIntegratedDoFs + tensor::I<Cfg>::size();
        kernel._prefetch.Q = data.template get<LTS::Dofs>() + tensor::Q<Cfg>::size();
      }
      kernel.AminusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];
      kernel.execute(face);
      break;
    }
    default:
      // no boundary condition of the local integral
      break;
    }
  }

  /// The temporary memory of the kernels of applyBatched() for each cell, in bytes.
  [[nodiscard]] std::size_t batchedTmpMemRequired() const {
#ifdef ACL_DEVICE
    return yateto::getMaxTmpMemRequired(deviceFsgFlux_, deviceDirichletFlux_);
#else
    return 0;
#endif
  }

  /**
   * Adds the fluxes of the boundary conditions of the side `face` of the cells of the table
   * `dataTable` that the local integral computes as a batch (the free surface with gravity, the
   * Dirichlet condition), on the device, with the temporary memory `tmpMem` (see
   * batchedTmpMemRequired()).
   */
  void applyBatched(SEISSOL_GPU_PARAM std::size_t face,
                    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
                    SEISSOL_GPU_PARAM double timeStepWidth,
                    SEISSOL_GPU_PARAM double gravitationalAcceleration,
                    SEISSOL_GPU_PARAM real* tmpMem,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    const ConditionalKey fsgKey(
        *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, face);
    if (dataTable.contains(fsgKey)) {
      auto& entry = dataTable[fsgKey];

      auto kernel = deviceFsgFlux_;
      kernel.g2m = -2 * gravitationalAcceleration;
      // the density, the third entry of the data of the boundary (see LocalIntegrationRecorder)
      kernel.rho = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::FSGData)->getDeviceDataPtr());
      kernel.extraOffset_rho = 2;
      kernel.averageNormalDisplacement = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::NodalAvgDisplacements)->getDeviceDataPtr());
      setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
      kernel.AminusT = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::NeighborIntegrationData)->getDeviceDataPtr());
      kernel.extraOffset_AminusT =
          SEISSOL_ARRAY_OFFSET(NeighboringIntegrationData<Cfg>, nAmNm1, face);

      kernel.numElements = entry.get<real*>(updateId())->getSize();

      kernel.linearAllocator.initialize(tmpMem);
      kernel.streamPtr = runtime.stream();

      kernel.execute(face);
    }

    const ConditionalKey dirichletKey(
        *KernelNames::BoundaryConditions, *ComputationKind::Dirichlet, face);
    if (dataTable.contains(dirichletKey)) {
      auto& entry = dataTable[dirichletKey];

      auto kernel = deviceDirichletFlux_;
      kernel.dirichletOffset = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::DirichletOffset)->getDeviceDataPtr());
      kernel.dt = timeStepWidth;
      setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
      kernel.AminusT = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::NeighborIntegrationData)->getDeviceDataPtr());
      kernel.extraOffset_AminusT =
          SEISSOL_ARRAY_OFFSET(NeighboringIntegrationData<Cfg>, nAmNm1, face);

      kernel.numElements = entry.get<real*>(updateId())->getSize();

      kernel.linearAllocator.initialize(tmpMem);
      kernel.streamPtr = runtime.stream();

      kernel.execute(face);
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
   * gets to it, at the time `time` reads then; returns the number of these cells.
   */
  std::size_t
      evaluateAnalyticalStates(std::size_t face,
                               recording::BatchTable& entry,
                               LTS::Layer& layer,
                               const double* time,
                               double timeStepWidth,
                               const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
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
        [this, face, time, timeStepWidth, analytical, initConds, &cellIds, &layer](
            std::size_t index) {
          const auto cellId = cellIds.at(index);
          auto data = layer.cellRef<Cfg>(cellId);

          alignas(Alignment) real dofsFaceBoundaryNodal[tensor::INodal<Cfg>::size()];

          assert(initConds != nullptr);
          const ApplyAnalyticalSolution<Cfg> applyAnalyticalSolution(initConds, data);

          analyticalBoundary_.evaluate(data.template get<LTS::BoundaryMapping>()[face],
                                       applyAnalyticalSolution,
                                       dofsFaceBoundaryNodal,
                                       *time,
                                       timeStepWidth);

          std::memcpy(analytical[index], dofsFaceBoundaryNodal, sizeof(dofsFaceBoundaryNodal));
        });
    return numElements;
  }

  /// The temporary memory of the kernel of applyAnalyticalFlux() for each cell, in bytes.
  [[nodiscard]] std::size_t analyticalTmpMemRequired() const {
    return yateto::getMaxTmpMemRequired(deviceNodalFlux_);
  }

  /**
   * Adds the nodal flux of the analytical boundary of the side `face` of the `numElements` cells
   * of `entry`, from their states (see evaluateAnalyticalStates()), to their update, with the
   * temporary memory `tmpMem` (see analyticalTmpMemRequired()).
   */
  void applyAnalyticalFlux(std::size_t face,
                           recording::BatchTable& entry,
                           std::size_t numElements,
                           real* tmpMem,
                           parallel::runtime::StreamRuntime& runtime) {
    using namespace seissol::recording;
    auto kernel = deviceNodalFlux_;
    kernel.INodal = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::Analytical)->getDeviceDataPtr());
    kernel.AminusT = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::NeighborIntegrationData)->getDeviceDataPtr());
    kernel.extraOffset_AminusT =
        SEISSOL_ARRAY_OFFSET(NeighboringIntegrationData<Cfg>, nAmNm1, face);
    setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
    kernel.linearAllocator.initialize(tmpMem);
    kernel.streamPtr = runtime.stream();
    kernel.numElements = numElements;
    kernel.execute(face);
  }
#endif

  /**
   * The FLOPs of the boundary condition of a face of the type `faceType` of the side `face`: those
   * of its kernels, not of the evaluation of its state (assumed to be negligible).
   */
  /// Records the batches of the boundary conditions that the local integral computes for the
  /// cells of the copy or interior layer `layer`, into its table, on a device (see applyBatched()
  /// and analyticalEntry()): `derivatives` holds the derivatives of each cell of the layer (as the
  /// recorder of the local integral lays them out), `g` the gravitational acceleration.
  static void recordBatches(LTS::Layer& layer, const std::vector<real*>& derivatives, double g);

  static PerformanceEstimate estimate(FaceType faceType, std::size_t face) {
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

  private:
  static void checkKey(const recording::ConditionalTable& table,
                       const recording::ConditionalKey& key);
  static void recordFreeSurfaceGravity(LTS::Layer& layer,
                                       recording::ConditionalTable& table,
                                       const std::vector<real*>& cellDerivatives,
                                       double g);
  static void recordDirichlet(LTS::Layer& layer, recording::ConditionalTable& table);
  static void recordAnalytical(LTS::Layer& layer, recording::ConditionalTable& table);

  /// Sets the target of `kernel`, the update of the unknowns or the extended one.
  template <typename KernelT, typename T>
  static void setUpdate(KernelT& kernel, T update) {
    if constexpr (ExtendedUpdate) {
      kernel.Qext = update;
    } else {
      kernel.Q = update;
    }
  }

#ifdef ACL_DEVICE
  /// the entry of the tables of the device with the update the kernels add to
  static constexpr auto updateId() {
    if constexpr (ExtendedUpdate) {
      return recording::inner_keys::Wp::Id::DofsExt;
    } else {
      return recording::inner_keys::Wp::Id::Dofs;
    }
  }
#endif

  kernel::fsgFlux<Cfg> fsgFlux_;
  kernel::dirichletFlux<Cfg> dirichletFlux_;
  kernel::localFluxNodal<Cfg> nodalFlux_;
  AnalyticalBoundary<Cfg> analyticalBoundary_;

#ifdef ACL_DEVICE
  kernel::gpu_fsgFlux<Cfg> deviceFsgFlux_;
  kernel::gpu_dirichletFlux<Cfg> deviceDirichletFlux_;
  kernel::gpu_localFluxNodal<Cfg> deviceNodalFlux_;
#endif
};

template <typename Cfg>
void LocalBoundary<Cfg>::checkKey(const recording::ConditionalTable& table,
                                  const recording::ConditionalKey& key) {
  if (table.contains(key)) {
    logError() << "Table key conflict detected. Problems with hashing in batch recording subsystem";
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordBatches(LTS::Layer& layer,
                                       const std::vector<real*>& derivatives,
                                       double g) {
  auto& table = layer.getConditionalTable();
  recordFreeSurfaceGravity(layer, table, derivatives, g);
  recordDirichlet(layer, table);
  recordAnalytical(layer, table);
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordFreeSurfaceGravity(LTS::Layer& layer,
                                                  recording::ConditionalTable& table,
                                                  const std::vector<real*>& cellDerivatives,
                                                  double g) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  constexpr size_t NodalAvgDisplacementsSize = tensor::averageNormalDisplacement<Cfg>::size();

  real* nodalAvgDisplacements =
      static_cast<real*>(layer.var<LTS::NodalAvgDisplacements>(Cfg(), AllocationPlace::Device));

  if (size > 0) {
    std::array<std::vector<unsigned>, Cell::NumFaces> cellIndices{};
    std::array<std::vector<real*>, Cell::NumFaces> nodalAvgDisplacementsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

    std::array<std::vector<real*>, 4> derivatives{};
    std::array<std::vector<real*>, 4> dofsPtrs{};
    std::array<std::vector<real*>, 4> neighPtrs{};
    std::array<std::vector<real*>, 4> t{};
    std::array<std::vector<real*>, 4> tInv{};
    std::array<std::vector<real*>, 4> fsgdata{};
    std::array<typename SolverBatchesOf<Cfg>::Flux, Cell::NumFaces> solverBatches{};

    std::array<std::size_t, Cell::NumFaces> counter{};

    size_t nodalAvgDisplacementsCounter{0};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = layer.cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = layer.cellRef<Cfg>(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.template get<LTS::CellInformation>().faceTypes[face] ==
            FaceType::FreeSurfaceGravity) {
          assert(dataHost.template get<LTS::FaceDisplacementsDevice>()[face] != nullptr);
          cellIndices[face].push_back(cell);

          derivatives[face].push_back(cellDerivatives[cell]);
          dofsPtrs[face].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
          solverBatches[face].add(layer, cell);
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));
          displacementsPtrs[face].push_back(
              dataHost.template get<LTS::FaceDisplacementsDevice>()[face]);
          t[face].push_back(dataHost.template get<LTS::BoundaryMappingDevice>()[face].dataT);
          tInv[face].push_back(dataHost.template get<LTS::BoundaryMappingDevice>()[face].dataTinv);

          real* displ{&nodalAvgDisplacements[nodalAvgDisplacementsCounter]};
          nodalAvgDisplacementsPtrs[face].push_back(displ);
          nodalAvgDisplacementsCounter += NodalAvgDisplacementsSize;

          fsgdata[face].push_back(
              dataHost.template get<LTS::BoundaryMappingDevice>()[face].fsgData);

          const auto rho = dataHost.template get<LTS::Material>().local->getDensity();
          const auto lambda = dataHost.template get<LTS::Material>().local->getLambdaBar();

          auto* fsgdataPtrHost = dataHost.template get<LTS::BoundaryMapping>()[face].fsgData;

          fsgdataPtrHost[0] = 1.0 / std::sqrt(rho * lambda);
          fsgdataPtrHost[1] = rho * g;
          fsgdataPtrHost[2] = rho;

          ++counter[face];
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!cellIndices[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, face);
        checkKey(table, key);
        table[key].set(inner_keys::Indices::Id::Cells, cellIndices[face]);

        table[key].set(inner_keys::Wp::Id::Derivatives, derivatives[face]);
        table[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        solverBatches[face].setTo(table[key]);
        table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);

        table[key].set(inner_keys::Wp::Id::T, t[face]);
        table[key].set(inner_keys::Wp::Id::Tinv, tInv[face]);

        table[key].set(inner_keys::Wp::Id::FaceDisplacement, displacementsPtrs[face]);

        table[key].set(inner_keys::Wp::Id::NodalAvgDisplacements, nodalAvgDisplacementsPtrs[face]);

        table[key].set(inner_keys::Wp::Id::FSGData, fsgdata[face]);
      }
    }
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordDirichlet(LTS::Layer& layer, recording::ConditionalTable& table) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};
    std::array<typename SolverBatchesOf<Cfg>::Flux, Cell::NumFaces> solverBatches{};

    std::array<std::vector<real*>, Cell::NumFaces> dirichletOffsetPtrs{};

    std::array<std::size_t, 4> counter{};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = layer.cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = layer.cellRef<Cfg>(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.template get<LTS::CellInformation>().faceTypes[face] == FaceType::Dirichlet) {

          dofsPtrs[face].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
          solverBatches[face].add(layer, cell);
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));

          dirichletOffsetPtrs[face].push_back(
              dataHost.template get<LTS::BoundaryMappingDevice>()[face].dirichletOffset);

          ++counter[face];
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!dofsPtrs[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::Dirichlet, face);
        checkKey(table, key);
        table[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        solverBatches[face].setTo(table[key]);
        table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);
        table[key].set(inner_keys::Wp::Id::DirichletOffset, dirichletOffsetPtrs[face]);
      }
    }
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordAnalytical(LTS::Layer& layer, recording::ConditionalTable& table) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};
    std::array<std::vector<unsigned>, Cell::NumFaces> cellIndices{};
    std::array<std::vector<real*>, Cell::NumFaces> analytical{};
    std::array<typename SolverBatchesOf<Cfg>::Analytical, Cell::NumFaces> solverBatches{};

    real* analyticScratch =
        reinterpret_cast<real*>(layer.var<LTS::AnalyticScratch>(Cfg(), AllocationPlace::Device));

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = layer.cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = layer.cellRef<Cfg>(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.template get<LTS::CellInformation>().faceTypes[face] == FaceType::Analytical) {
          cellIndices[face].push_back(cell);
          dofsPtrs[face].push_back(data.template get<LTS::Dofs>());
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));
          solverBatches[face].add(layer, cell);
          // the boundary evaluation writes the values of the n-th face of a batch to the n-th entry
          analytical[face].push_back(analyticScratch +
                                     analytical[face].size() * tensor::INodal<Cfg>::size());
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!cellIndices[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::Analytical, face);
        checkKey(table, key);
        table[key].set(inner_keys::Indices::Id::Cells, cellIndices[face]);

        table[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);

        table[key].set(inner_keys::Wp::Id::Analytical, analytical[face]);
        solverBatches[face].setTo(table[key]);
      }
    }
  }
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_
