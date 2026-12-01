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
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Storage.h"

#include <cassert>
#include <cstddef>
#include <memory>
#include <vector>
#include <yateto.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#include "WavePropagation/Solver/AnalyticalBoundary.h"
#pragma GCC diagnostic pop

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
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
  static PerformanceEstimate estimate(FaceType faceType, std::size_t face) {
    switch (faceType) {
    case FaceType::FreeSurfaceGravity:
      return PerformanceEstimate::fromKernel<seissol::kernel::fsgFlux<Cfg>>(face);
    case FaceType::Dirichlet:
      return PerformanceEstimate::fromKernel<seissol::kernel::dirichletFlux<Cfg>>(face);
    case FaceType::Analytical:
      return PerformanceEstimate::fromKernel<seissol::kernel::localFluxNodal<Cfg>>(face) +
             PerformanceEstimate::fromKernel<seissol::kernel::updateINodal<Cfg>>() *
                 Cfg::ConvergenceOrder;
    default:
      return {};
    }
  }

  private:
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

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_
