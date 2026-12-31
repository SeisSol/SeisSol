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
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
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
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"
#include "WavePropagation/Solver/TraceConversion.h"

#include <cstring>
#include <type_traits>
#include <utility>
#endif

namespace seissol::kernels {

/**
 * The boundary conditions that the local integral of a cell computes: the free surface with
 * gravity, the Dirichlet condition and the analytical boundary (see BoundarySetup for what the
 * setup prepares for each face type), and what a condition folds into the local flux solver where
 * the corrector of the face does not apply it (appliesFoldApart). Both schemes of the local
 * integral run them: LinearCK adds their fluxes to what the faces of the cell lift into (the update
 * of its unknowns Q, or its flux buffer where the cell is weight-adjusted), LinearCKAnelastic to
 * the extended one (Qext), which its kernels of the boundary conditions take in its place.
 *
 * Where the cells may be curved, no one matrix per face takes the state outside into the flux: the
 * conditions then work at the points of the face (applyToCurvedFace, bindOutsideBatched).
 *
 * A boundary condition that the local integral computes lives here: its kernels, its contribution
 * on the host (apply()) and on the device (applyBatched(); for the analytical boundary, which
 * depends on the time, evaluateAnalyticalStates() and applyAnalyticalFlux(); for the free surface
 * with gravity, where the corrector takes its flux, moveSurfaceBatched()), and its FLOPs
 * (estimate()); the recorders of the device gather its data (see LocalIntegrationRecorder).
 */
template <typename Cfg>
class LocalBoundary {
  public:
  using real = Real<Cfg>;

  /// whether the kernels of the boundary conditions add to the extended update (Qext)
  static constexpr bool ExtendedUpdate = requires(kernel::fsgFlux<Cfg> kernel) { kernel.Qext; };

  /// How much of the scratch memory of a layer on the device a face of the free surface with
  /// gravity takes (LTS::SurfaceScratch), in reals.
  static constexpr std::size_t SurfaceScratchSize =
      SurfaceHandsPressure<Cfg> ? SolverOf<Cfg>::FaceDerivativesSize
                                : tensor::averageNormalDisplacement<Cfg>::size();

  /// Where the face `slot` of the free surface with gravity of the layer `layer`
  /// (LTS::BoundarySlots) has its part of that. If the surface hands its cells a trace, they leave
  /// the traces of their time derivatives there for it (LocalIntegrationRecorder).
  static real* surfaceScratch(LTS::Layer& layer, std::size_t slot) {
    return static_cast<real*>(
               layer.var<LTS::SurfaceScratch>(Cfg(), initializer::AllocationPlace::Device)) +
           slot * SurfaceScratchSize;
  }

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    fsgFlux_.bindGlobals(*global.onHost);
    dirichletFlux_.bindGlobals(*global.onHost);
    nodalFlux_.bindGlobals(*global.onHost);
    foldedBoundaryFlux_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    deviceSurface_.bindGlobals(*global.onDevice);
    deviceDirichletFlux_.bindGlobals(*global.onDevice);
    deviceNodalFlux_.bindGlobals(*global.onDevice);
    deviceFoldedBoundaryFlux_.bindGlobals(*global.onDevice);
#endif
  }

  /**
   * Adds the flux of the boundary condition of the side `face` of the cell `data` to `update` (Q
   * or Qext, see ExtendedUpdate; or the flux buffer of a weight-adjusted cell), if the local
   * integral computes it, for the step of the width `timeStepWidth` from `time`;
   * `timeIntegratedDoFs` is the time integral of the cell, from which the map a condition folds
   * into the local flux solver is lifted where the corrector does not apply it (appliesFoldApart),
   * and which the kernels prefetch from; where the cell may be curved, its traces have to be
   * written already (LTS::FaceTraces). The data of the face of a condition is in `faces`, those of
   * the layer of the cell (see Boundary).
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
    const auto faceType = data.template get<LTS::CellInformation>().faceTypes[face];
    if constexpr (Curvilinear<Cfg>) {
      applyToCurvedFace(faceType,
                        face,
                        update,
                        data,
                        tmp,
                        time,
                        timeStepWidth,
                        gravitationalAcceleration,
                        initConds,
                        faces);
    } else {
      applyToStraightFace(faceType,
                          face,
                          update,
                          timeIntegratedDoFs,
                          data,
                          tmp,
                          time,
                          timeStepWidth,
                          gravitationalAcceleration,
                          initConds,
                          faces);
    }
  }

  private:
  void applyToStraightFace(FaceType faceType,
                           std::size_t face,
                           real* update,
                           const real* timeIntegratedDoFs,
                           LTS::Ref<Cfg>& data,
                           LocalTmp<Cfg>& tmp,
                           double time,
                           double timeStepWidth,
                           double gravitationalAcceleration,
                           const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
                           const BoundaryFacesOfLayer<Cfg>& faces) {
    // what the condition of the face folds into the local flux solver, where the corrector does
    // not apply it
    if (appliesFoldApart<Cfg>(faceType)) {
      auto kernel = foldedBoundaryFlux_;
      setUpdate(kernel, update);
      kernel.I = timeIntegratedDoFs;
      kernel.AplusT = data.template get<LTS::LocalIntegration>().nApNm1[face];
      kernel.execute(face);
    }

    switch (faceType) {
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
      // the face of the condition among those of its type
      const auto slot = data.template get<LTS::BoundarySlots>()[face];
      assert(faces.dirichlet != nullptr && slot != LTS::NoBoundarySlot);
      const auto* dirichletOffset = faces.dirichlet[slot].dirichletOffset;

      auto kernel = dirichletFlux_;
      kernel.dirichletOffset = dirichletOffset;
      kernel.dt = timeStepWidth;

      setUpdate(kernel, update);
      kernel.AminusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];

      kernel.execute(face);
      break;
    }
    case FaceType::Analytical: {
      alignas(Alignment) real dofsFaceBoundaryNodal[tensor::INodal<Cfg>::size()];
      evaluateAnalyticalState(
          face, data, time, timeStepWidth, initConds, faces, dofsFaceBoundaryNodal);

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

  /**
   * The same for a face that may be curved. The corrector of the face reads zeros in place of a
   * neighbor, and adds the flux of the cell's own trace alone; what the state outside adds to it
   * comes here, through the matrix of the face at its points, as the one of a neighbor would. A
   * condition that makes that state an affine map of the one inside has it at the points in
   * ExteriorState; the analytical boundary gives the state itself there.
   */
  void applyToCurvedFace(FaceType faceType,
                         std::size_t face,
                         real* update,
                         LTS::Ref<Cfg>& data,
                         LocalTmp<Cfg>& tmp,
                         double time,
                         double timeStepWidth,
                         double gravitationalAcceleration,
                         const std::vector<std::unique_ptr<physics::InitialField>>* initConds,
                         const BoundaryFacesOfLayer<Cfg>& faces)
    requires(Curvilinear<Cfg>)
  {
    const auto bindOutside = [&](auto& kernel, const ExteriorState<Cfg>& exterior) {
      kernel.faceTrace = data.template get<LTS::FaceTraces>()[face];
      kernel.exteriorMap = exterior.map;
      kernel.exteriorOffset = exterior.offset;
      bindInterfaceOperands(kernel, data.template get<LTS::LocalIntegration>(), face);
    };
    const auto slot = data.template get<LTS::BoundarySlots>()[face];

    switch (faceType) {
    case FaceType::FreeSurfaceGravity: {
      assert(faces.gravity != nullptr && slot != LTS::NoBoundarySlot);
      auto kernel = fsgFlux_;
      kernel.g2m = -2 * gravitationalAcceleration;
      const real localRho = data.template get<LTS::Material>().local->getDensity();
      kernel.rho = &localRho;
      kernel.averageNormalDisplacement = tmp.nodalAvgDisplacements[face].data();
      bindOutside(kernel, faces.gravity[slot].exterior);
      setUpdate(kernel, update);
      kernel.execute(face);
      break;
    }
    case FaceType::Dirichlet: {
      assert(faces.dirichlet != nullptr && slot != LTS::NoBoundarySlot);
      auto kernel = dirichletFlux_;
      kernel.dt = timeStepWidth;
      bindOutside(kernel, faces.dirichlet[slot].exterior);
      setUpdate(kernel, update);
      kernel.execute(face);
      break;
    }
    case FaceType::Analytical: {
      alignas(Alignment) real state[tensor::INodal<Cfg>::size()];
      evaluateAnalyticalState(face, data, time, timeStepWidth, initConds, faces, state);

      auto kernel = nodalFlux_;
      setUpdate(kernel, update);
      kernel.INodal = state;
      bindInterfaceOperands(kernel, data.template get<LTS::LocalIntegration>(), face);
      kernel.execute(face);
      break;
    }
    default:
      // no boundary condition of the local integral
      break;
    }
  }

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
  /// The temporary memory of the kernels of applyBatched() for each cell, in bytes.
  [[nodiscard]] std::size_t batchedTmpMemRequired() const {
#ifdef ACL_DEVICE
    return yateto::getMaxTmpMemRequired(
        deviceSurface_, deviceDirichletFlux_, deviceFoldedBoundaryFlux_);
#else
    return 0;
#endif
  }

  /**
   * Moves the faces of the free surface with gravity of the cells of the table `dataTable` by a
   * step of the width `timeStepWidth`, and writes the traces that they hand these cells, on the
   * device: once the cells have left the traces of their time derivatives there (FaceOutputs).
   * Nothing where the surface hands its cells no trace (SurfaceHandsPressure): there, the predictor
   * moves it (GravitationalFreeSurfaceBc), and applyBatched() adds the flux.
   */
  void moveSurfaceBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
                          SEISSOL_GPU_PARAM double timeStepWidth,
                          SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
    if constexpr (SurfaceHandsPressure<Cfg>) {
      using namespace seissol::recording;
      const auto found = dataTable.find(surfaceKey());
      if (found == dataTable.end()) {
        return;
      }
      auto& entry = found->second;
      auto kernel = deviceSurface_;
      GravitationalFreeSurfaceBc<Cfg>::setSeries(kernel, timeStepWidth);
      bindFaceDerivativesBatched<Cfg>(
          kernel,
          const_cast<const real**>(
              entry.template get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr()));
      auto* displacements = entry.template get<real*>(inner_keys::Wp::Id::FaceDisplacement);
      kernel.faceDisplacement = displacements->getDeviceDataPtr();

      // what a face holds itself: the constants (see setConstants), the rotation into its
      // coordinates and the trace
      using Face = GravitationalFreeSurfaceFace<Cfg>;
      SEISSOL_OFFSET_ASSERT(Face, fsgData);
      SEISSOL_OFFSET_ASSERT(Face, dataTinv);
      SEISSOL_OFFSET_ASSERT(Face, pressureTrace);
      auto** faces = entry.template get<real*>(inner_keys::Wp::Id::FSGData)->getDeviceDataPtr();
      const auto** constants = const_cast<const real**>(faces);
      kernel.invImp = constants;
      kernel.extraOffset_invImp = SEISSOL_OFFSET(Face, fsgData);
      kernel.rhoG = constants;
      kernel.extraOffset_rhoG = SEISSOL_OFFSET(Face, fsgData) + 1;
      kernel.Tinv = constants;
      kernel.extraOffset_Tinv = SEISSOL_OFFSET(Face, dataTinv);
      kernel.faceTrace = faces;
      kernel.extraOffset_faceTrace = SEISSOL_OFFSET(Face, pressureTrace);
      executeBatched(kernel, displacements->getSize(), runtime.stream());
    }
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
    if constexpr (!SurfaceHandsPressure<Cfg>) {
      const auto fsgKey = surfaceKey(face);
      if (dataTable.contains(fsgKey)) {
        auto& entry = dataTable[fsgKey];

        auto kernel = deviceSurface_;
        kernel.g2m = -2 * gravitationalAcceleration;
        // the density, the third of the constants of the face (see setConstants)
        kernel.rho = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::FSGData)->getDeviceDataPtr());
        kernel.extraOffset_rho = 2;
        kernel.averageNormalDisplacement = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::NodalAvgDisplacements)
                ->getDeviceDataPtr());
        setUpdate(kernel, entry.template get<real*>(updateId())->getDeviceDataPtr());
        bindOutsideBatched(kernel, face, entry);

        kernel.numElements = entry.template get<real*>(updateId())->getSize();

        kernel.linearAllocator.initialize(tmpMem);
        kernel.streamPtr = runtime.stream();

        kernel.execute(face);

        if constexpr (appliesFoldApart<Cfg>(FaceType::FreeSurfaceGravity)) {
          applyFoldApart(face, entry, tmpMem, runtime);
        }
      }
    }

    const ConditionalKey dirichletKey(
        *KernelNames::BoundaryConditions, *ComputationKind::Dirichlet, face);
    if (dataTable.contains(dirichletKey)) {
      auto& entry = dataTable[dirichletKey];

      auto kernel = deviceDirichletFlux_;
      if constexpr (!Curvilinear<Cfg>) {
        kernel.dirichletOffset = const_cast<const real**>(
            entry.get<real*>(inner_keys::Wp::Id::DirichletOffset)->getDeviceDataPtr());
      }
      kernel.dt = timeStepWidth;
      setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
      bindOutsideBatched(kernel, face, entry);

      kernel.numElements = entry.get<real*>(updateId())->getSize();

      kernel.linearAllocator.initialize(tmpMem);
      kernel.streamPtr = runtime.stream();

      kernel.execute(face);

      if constexpr (appliesFoldApart<Cfg>(FaceType::Dirichlet)) {
        applyFoldApart(face, entry, tmpMem, runtime);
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
    bindFluxOutsideBatched(kernel, face, entry);
    setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
    kernel.linearAllocator.initialize(tmpMem);
    kernel.streamPtr = runtime.stream();
    kernel.numElements = numElements;
    kernel.execute(face);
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
      if constexpr (SurfaceHandsPressure<Cfg>) {
        // the corrector of the face takes the flux
        return {};
      } else {
        return SEISSOL_KERNEL_ESTIMATE(seissol::kernel::fsgFlux<Cfg>,
                                       seissol::kernel::gpu_fsgFlux<Cfg>)(face);
      }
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

  static void checkKey(const recording::ConditionalTable& table,
                       const recording::ConditionalKey& key);
  /// The batch of the faces of the free surface with gravity on the sides `face` of the cells, or
  /// of all of them.
  static recording::ConditionalKey
      surfaceKey(std::size_t face = std::numeric_limits<std::size_t>::max()) {
    using namespace seissol::recording;
    return ConditionalKey(
        *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, face);
  }
  /// Sets the constants of the face `target` of the free surface with gravity, whose cell has the
  /// material `material`: the inverse of the impedance, the density times the gravitational
  /// acceleration `g`, and the density.
  static void setConstants(GravitationalFreeSurfaceFace<Cfg>& target,
                           const CellMaterialData& material,
                           double g) {
    const auto rho = material.local->getDensity();
    target.fsgData[0] = 1.0 / std::sqrt(rho * material.local->getLambdaBar());
    target.fsgData[1] = rho * g;
    target.fsgData[2] = rho;
  }
  static void recordSurface(LTS::Layer& layer,
                            recording::ConditionalTable& table,
                            double g,
                            const BoundaryFacesOfLayer<Cfg>& hostFaces,
                            const BoundaryFacesOfLayer<Cfg>& deviceFaces);
  static void recordFreeSurfaceGravity(LTS::Layer& layer,
                                       recording::ConditionalTable& table,
                                       const std::vector<real*>& cellDerivatives,
                                       const std::vector<real*>& integrals,
                                       const std::vector<real*>& fluxTargets,
                                       double g,
                                       const BoundaryFacesOfLayer<Cfg>& hostFaces,
                                       const BoundaryFacesOfLayer<Cfg>& deviceFaces);
  static void recordDirichlet(LTS::Layer& layer,
                              recording::ConditionalTable& table,
                              const std::vector<real*>& integrals,
                              const std::vector<real*>& fluxTargets,
                              const BoundaryFacesOfLayer<Cfg>& deviceFaces);
  static void recordAnalytical(LTS::Layer& layer,
                               recording::ConditionalTable& table,
                               const std::vector<real*>& fluxTargets);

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
  /// the entry of the tables of the device with what the kernels add to: the update of the unknowns
  /// or the extended one, or the flux buffer of a weight-adjusted cell
  static constexpr auto updateId() { return recording::inner_keys::Wp::Id::FluxTarget; }

  /// Hands a kernel for the faces `face` of the batch `entry` what takes the state outside of a
  /// face into the flux: the matrix of the face, or, where the face may be curved, its normals and
  /// the matrices at its points.
  template <typename KernelT>
  static void
      bindFluxOutsideBatched(KernelT& kernel, std::size_t face, recording::BatchTable& entry) {
    using namespace seissol::recording;
    if constexpr (Curvilinear<Cfg>) {
      bindInterfaceOperandsBatched<Cfg>(
          kernel,
          const_cast<const real**>(
              entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()),
          face);
    } else {
      kernel.AminusT = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::NeighborIntegrationData)->getDeviceDataPtr());
      kernel.extraOffset_AminusT =
          SEISSOL_ARRAY_OFFSET(NeighboringIntegrationData<Cfg>, nAmNm1, face);
    }
  }

  /// The same for a condition, whose state outside is an affine map of the one of the cell: where
  /// the face may be curved, that map and the trace of the cell come with it (ExteriorState);
  /// elsewhere the map is in the flux solver of the cell.
  template <typename KernelT>
  static void bindOutsideBatched(KernelT& kernel, std::size_t face, recording::BatchTable& entry) {
    using namespace seissol::recording;
    bindFluxOutsideBatched(kernel, face, entry);
    if constexpr (Curvilinear<Cfg>) {
      kernel.faceTrace = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr());
      const auto** exterior = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::ExteriorState)->getDeviceDataPtr());
      SEISSOL_OFFSET_ASSERT(ExteriorState<Cfg>, map);
      SEISSOL_OFFSET_ASSERT(ExteriorState<Cfg>, offset);
      kernel.exteriorMap = exterior;
      kernel.extraOffset_exteriorMap = SEISSOL_OFFSET(ExteriorState<Cfg>, map);
      kernel.exteriorOffset = exterior;
      kernel.extraOffset_exteriorOffset = SEISSOL_OFFSET(ExteriorState<Cfg>, offset);
    }
  }

  /// What the condition of the faces `face` of the batch `entry` folds into the local flux solver,
  /// where the corrector does not apply it (appliesFoldApart).
  void applyFoldApart(std::size_t face,
                      recording::BatchTable& entry,
                      real* tmpMem,
                      parallel::runtime::StreamRuntime& runtime) {
    using namespace seissol::recording;
    auto kernel = deviceFoldedBoundaryFlux_;
    kernel.numElements = entry.get<real*>(updateId())->getSize();
    setUpdate(kernel, entry.get<real*>(updateId())->getDeviceDataPtr());
    kernel.I =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());
    kernel.AplusT = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    kernel.extraOffset_AplusT = SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, nApNm1, face);
    kernel.linearAllocator.initialize(tmpMem);
    kernel.streamPtr = runtime.stream();
    kernel.execute(face);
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
  // what moves the free surface with gravity and writes its trace, or the flux of its displacement
  std::conditional_t<SurfaceHandsPressure<Cfg>, kernel::gpu_fsgTrace<Cfg>, kernel::gpu_fsgFlux<Cfg>>
      deviceSurface_;
  kernel::gpu_dirichletFlux<Cfg> deviceDirichletFlux_;
  kernel::gpu_localFluxNodal<Cfg> deviceNodalFlux_;
  kernel::gpu_foldedBoundaryFlux<Cfg> deviceFoldedBoundaryFlux_;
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
                                       const std::vector<real*>& integrals,
                                       const std::vector<real*>& fluxTargets,
                                       double g,
                                       const BoundaryFacesOfLayer<Cfg>& hostFaces,
                                       const BoundaryFacesOfLayer<Cfg>& deviceFaces) {
  auto& table = layer.getConditionalTable();
  if constexpr (SurfaceHandsPressure<Cfg>) {
    recordSurface(layer, table, g, hostFaces, deviceFaces);
  } else {
    recordFreeSurfaceGravity(
        layer, table, derivatives, integrals, fluxTargets, g, hostFaces, deviceFaces);
  }
  recordDirichlet(layer, table, integrals, fluxTargets, deviceFaces);
  recordAnalytical(layer, table, fluxTargets);
}

/// Records the faces of the free surface with gravity that hand their cells a trace (see
/// moveSurfaceBatched()).
template <typename Cfg>
void LocalBoundary<Cfg>::recordSurface(LTS::Layer& layer,
                                       recording::ConditionalTable& table,
                                       double g,
                                       const BoundaryFacesOfLayer<Cfg>& hostFaces,
                                       const BoundaryFacesOfLayer<Cfg>& deviceFaces) {
  using namespace seissol::recording;
  if (layer.size() == 0) {
    return;
  }
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* boundarySlots = layer.var<LTS::BoundarySlots>();
  const auto* surfaceSlots = layer.var<LTS::SurfaceSlots>();
  const auto* materials = layer.var<LTS::Material>();

  std::vector<real*> derivatives;
  std::vector<real*> displacements;
  std::vector<real*> faces;
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
        const auto slot = boundarySlots[cell][face];
        const auto surfaceSlot = surfaceSlots[cell][face];
        assert(slot != LTS::NoBoundarySlot);
        assert(deviceFaces.displacements != nullptr && surfaceSlot != LTS::NoSurfaceSlot);
        setConstants(hostFaces.gravity[slot], materials[cell], g);
        derivatives.push_back(surfaceScratch(layer, slot));
        displacements.push_back(deviceFaces.displacements[surfaceSlot]);
        faces.push_back(reinterpret_cast<real*>(&deviceFaces.gravity[slot]));
      }
    }
  }
  if (!faces.empty()) {
    const auto key = surfaceKey();
    checkKey(table, key);
    auto& entry = table[key];
    entry.set(inner_keys::Wp::Id::Derivatives, derivatives);
    entry.set(inner_keys::Wp::Id::FaceDisplacement, displacements);
    entry.set(inner_keys::Wp::Id::FSGData, faces);
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordFreeSurfaceGravity(LTS::Layer& layer,
                                                  recording::ConditionalTable& table,
                                                  const std::vector<real*>& cellDerivatives,
                                                  const std::vector<real*>& integrals,
                                                  const std::vector<real*>& fluxTargets,
                                                  double g,
                                                  const BoundaryFacesOfLayer<Cfg>& hostFaces,
                                                  const BoundaryFacesOfLayer<Cfg>& deviceFaces) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  auto* faceTraces = layer.var<LTS::FaceTracesDevice>(Cfg());

  if (size > 0) {
    std::array<std::vector<unsigned>, Cell::NumFaces> cellIndices{};
    std::array<std::vector<real*>, Cell::NumFaces> nodalAvgDisplacementsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

    std::array<std::vector<real*>, 4> derivatives{};
    std::array<std::vector<real*>, 4> dofsPtrs{};
    std::array<std::vector<real*>, 4> fluxTargetPtrs{};
    std::array<std::vector<real*>, 4> neighPtrs{};
    // what the local flux solver of the face keeps of the fold, where it is applied apart
    // (appliesFoldApart), and the time integral it is applied to
    std::array<std::vector<real*>, 4> idofs{};
    std::array<std::vector<real*>, 4> localPtrs{};
    std::array<std::vector<real*>, 4> t{};
    std::array<std::vector<real*>, 4> tInv{};
    // what a face that may be curved has in place of these (see bindOutsideBatched)
    std::array<std::vector<real*>, 4> normals{};
    std::array<std::vector<real*>, 4> stresses{};
    std::array<std::vector<real*>, 4> exteriors{};
    std::array<std::vector<real*>, 4> traces{};
    std::array<std::vector<real*>, 4> fsgdata{};
    std::array<typename SolverBatchesOf<Cfg>::Flux, Cell::NumFaces> solverBatches{};

    std::array<std::size_t, Cell::NumFaces> counter{};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = layer.cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = layer.cellRef<Cfg>(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.template get<LTS::CellInformation>().faceTypes[face] ==
            FaceType::FreeSurfaceGravity) {
          const auto surfaceSlot = dataHost.template get<LTS::SurfaceSlots>()[face];
          assert(deviceFaces.displacements != nullptr && surfaceSlot != LTS::NoSurfaceSlot);
          cellIndices[face].push_back(cell);

          derivatives[face].push_back(cellDerivatives[cell]);
          dofsPtrs[face].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
          fluxTargetPtrs[face].push_back(fluxTargets[cell]);
          // read only where the fold is applied apart
          idofs[face].push_back(integrals[cell]);
          localPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));
          solverBatches[face].add(layer, cell);
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));
          displacementsPtrs[face].push_back(deviceFaces.displacements[surfaceSlot]);
          const auto slot = dataHost.template get<LTS::BoundarySlots>()[face];
          t[face].push_back(deviceFaces.gravity[slot].dataT);
          tInv[face].push_back(deviceFaces.gravity[slot].dataTinv);
          normals[face].push_back(deviceFaces.gravity[slot].surfaceNormal);
          stresses[face].push_back(deviceFaces.gravity[slot].surfaceStress);
          exteriors[face].push_back(reinterpret_cast<real*>(&deviceFaces.gravity[slot].exterior));
          traces[face].push_back(faceTraces[cell][face]);

          nodalAvgDisplacementsPtrs[face].push_back(surfaceScratch(layer, slot));

          fsgdata[face].push_back(deviceFaces.gravity[slot].fsgData);
          setConstants(hostFaces.gravity[slot], dataHost.template get<LTS::Material>(), g);

          ++counter[face];
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!cellIndices[face].empty()) {
        const auto key = surfaceKey(face);
        checkKey(table, key);
        table[key].set(inner_keys::Indices::Id::Cells, cellIndices[face]);

        table[key].set(inner_keys::Wp::Id::Derivatives, derivatives[face]);
        table[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        table[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs[face]);
        if constexpr (appliesFoldApart<Cfg>(FaceType::FreeSurfaceGravity)) {
          table[key].set(inner_keys::Wp::Id::Idofs, idofs[face]);
          table[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[face]);
        }
        solverBatches[face].setTo(table[key]);
        if constexpr (Curvilinear<Cfg>) {
          table[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[face]);
          table[key].set(inner_keys::Wp::Id::FaceTrace, traces[face]);
          table[key].set(inner_keys::Wp::Id::ExteriorState, exteriors[face]);
          table[key].set(inner_keys::Wp::Id::SurfaceNormal, normals[face]);
          table[key].set(inner_keys::Wp::Id::SurfaceStress, stresses[face]);
        } else {
          table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);
          table[key].set(inner_keys::Wp::Id::T, t[face]);
          table[key].set(inner_keys::Wp::Id::Tinv, tInv[face]);
        }

        table[key].set(inner_keys::Wp::Id::FaceDisplacement, displacementsPtrs[face]);

        table[key].set(inner_keys::Wp::Id::NodalAvgDisplacements, nodalAvgDisplacementsPtrs[face]);

        table[key].set(inner_keys::Wp::Id::FSGData, fsgdata[face]);
      }
    }
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordDirichlet(LTS::Layer& layer,
                                         recording::ConditionalTable& table,
                                         const std::vector<real*>& integrals,
                                         const std::vector<real*>& fluxTargets,
                                         const BoundaryFacesOfLayer<Cfg>& deviceFaces) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> fluxTargetPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};
    std::array<typename SolverBatchesOf<Cfg>::Flux, Cell::NumFaces> solverBatches{};

    std::array<std::vector<real*>, Cell::NumFaces> dirichletOffsetPtrs{};
    // what a face that may be curved has in place of that (see bindOutsideBatched)
    std::array<std::vector<real*>, Cell::NumFaces> exteriors{};
    std::array<std::vector<real*>, Cell::NumFaces> traces{};
    auto* faceTraces = layer.var<LTS::FaceTracesDevice>(Cfg());
    // what the local flux solver of the face keeps of the fold, where it is applied apart
    // (appliesFoldApart), and the time integral it is applied to
    std::array<std::vector<real*>, Cell::NumFaces> idofs{};
    std::array<std::vector<real*>, Cell::NumFaces> localPtrs{};

    std::array<std::size_t, 4> counter{};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = layer.cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = layer.cellRef<Cfg>(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.template get<LTS::CellInformation>().faceTypes[face] == FaceType::Dirichlet) {

          dofsPtrs[face].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
          fluxTargetPtrs[face].push_back(fluxTargets[cell]);
          solverBatches[face].add(layer, cell);
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));

          auto& condition =
              deviceFaces.dirichlet[dataHost.template get<LTS::BoundarySlots>()[face]];
          dirichletOffsetPtrs[face].push_back(condition.dirichletOffset);
          exteriors[face].push_back(reinterpret_cast<real*>(&condition.exterior));
          traces[face].push_back(faceTraces[cell][face]);
          // read only where the fold is applied apart
          idofs[face].push_back(integrals[cell]);
          localPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));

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
        table[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs[face]);
        solverBatches[face].setTo(table[key]);
        if constexpr (Curvilinear<Cfg>) {
          table[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[face]);
          table[key].set(inner_keys::Wp::Id::FaceTrace, traces[face]);
          table[key].set(inner_keys::Wp::Id::ExteriorState, exteriors[face]);
        } else {
          table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);
          table[key].set(inner_keys::Wp::Id::DirichletOffset, dirichletOffsetPtrs[face]);
        }
        if constexpr (appliesFoldApart<Cfg>(FaceType::Dirichlet)) {
          table[key].set(inner_keys::Wp::Id::Idofs, idofs[face]);
          table[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[face]);
        }
      }
    }
  }
}

template <typename Cfg>
void LocalBoundary<Cfg>::recordAnalytical(LTS::Layer& layer,
                                          recording::ConditionalTable& table,
                                          const std::vector<real*>& fluxTargets) {
  using namespace seissol::recording;
  using initializer::AllocationPlace;
  const auto size = layer.size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> fluxTargetPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> localPtrs{};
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
          fluxTargetPtrs[face].push_back(fluxTargets[cell]);
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));
          localPtrs[face].push_back(
              reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));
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
        table[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs[face]);
        table[key].set(inner_keys::Wp::Id::Analytical, analytical[face]);
        solverBatches[face].setTo(table[key]);
        if constexpr (Curvilinear<Cfg>) {
          table[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[face]);
        } else {
          table[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);
        }
      }
    }
  }
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALBOUNDARY_H_
