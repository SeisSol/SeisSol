// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Solver/NonLinearCK/Neighbor.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/FaultFluxes.h"
#include "WavePropagation/Solver/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/FaceTraces.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::nonlinearck {

template <typename Cfg>
void Neighbor<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  correctorPrototype_.bindGlobals(*global.onHost);
  drPrototype_.bindGlobals(*global.onHost);
  coupledCorrector_.setGlobalData(global);
  if constexpr (CurvedParameters<Cfg>) {
    weightAdjustPrototype_.bindGlobals(*global.onHost);
  }

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  deviceCorrectorPrototype_.bindGlobals(*global.onDevice);
  deviceDrPrototype_.bindGlobals(*global.onDevice);
  if constexpr (CurvedParameters<Cfg>) {
    deviceWeightAdjustPrototype_.bindGlobals(*global.onDevice);
  }
#endif
}

template <typename Cfg>
void Neighbor<Cfg>::computeNeighborsIntegral(
    LTS::Ref<Cfg>& data,
    const std::array<const real*, Cell::NumFaces>& neighborTraces,
    const std::array<const real*, Cell::NumFaces>* coupledTraces,
    double timeStepWidth) {
  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);

  const auto& cellInformation = data.template get<LTS::CellInformation>();
  const auto& localIntegration = data.template get<LTS::LocalIntegration>();
  const auto& neighboringIntegration = data.template get<LTS::NeighboringIntegration>();

  // added to the DOFs once, for the reason given in LinearCK's Local::computeIntegral
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};
  const auto target = kernels::operand<tensor::Q>(update);

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      // What crosses a rupture face is not a state, so the pair of a regular face is zero here and
      // running it would buy nothing. What does cross is the flux the friction law imposed, and
      // this is where it is lifted from the points of the face back onto the cell.
      kernels::applyFaultFlux<Cfg>(drPrototype_, target, data, face);
      continue;
    }

    if (coupledTraces != nullptr && (*coupledTraces)[face] != nullptr) {
      // a neighbor of another medium: the face has a corrector of its own, below
      continue;
    }

    // The flux of the face, from the two traces: a face without a neighbour reads a trace of zeros
    // there (LTS::ZeroFaceTrace), so that its own pair, into which its ghost rule is folded, is all
    // it applies, scaled with its own bound. The cell keeps the constant part of the flux, or what
    // the face is at its points, where the cell may be curved (CurvedParameters); the data of the
    // neighbor, the two parts of the dissipation.
    kernel::faceCorrector<Cfg> krnl = correctorPrototype_;
    kernels::bindOperands<Cfg>(
        krnl,
        target,
        kernels::operand<tensor::faceTrace>(data.template get<LTS::FaceTraces>()[face]),
        kernels::operand<tensor::faceTraceNeighbor>(neighborTraces[face]),
        kernels::heldBy(localIntegration, face),
        kernels::heldBy(neighboringIntegration, face));
    krnl.execute(face);
  }
  if (coupledTraces != nullptr) {
    coupledCorrector_.apply(data, *coupledTraces, timeStepWidth, target);
  }

  real* dofs = data.template get<LTS::Dofs>();
  if constexpr (CurvedParameters<Cfg>) {
    // a cell that may be curved lifts its faces without its Jacobian determinant, which the
    // inverse of its mass matrix weighed with it applies, to what all of them lifted at once
    kernel::damageWeightAdjust<Cfg> weight = weightAdjustPrototype_;
    kernels::bindOperands<Cfg>(weight,
                               kernels::heldBy(localIntegration),
                               kernels::operand<tensor::curvedUpdate>(update),
                               kernels::operand<tensor::Q>(dofs));
    weight.execute();
  } else {
#pragma omp simd
    for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
      dofs[i] += update[i];
    }
  }
}

template <typename Cfg>
void Neighbor<Cfg>::computeBatchedNeighborsIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime,
    SEISSOL_GPU_PARAM double timeStepWidth) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // Where a cell may be curved, its faces lift into a field of its own (FluxTarget, see
  // SolverBatches::liftedField), as on the host.
  const ConditionalKey cellsKey(KernelNames::Time || KernelNames::Volume);
  if constexpr (CurvedParameters<Cfg>) {
    if (table.contains(cellsKey)) {
      auto* updates = table[cellsKey].template get<real*>(inner_keys::Wp::Id::FluxTarget);
      device_.algorithms().setToValue(updates->getDeviceDataPtr(),
                                      static_cast<real>(0),
                                      tensor::curvedUpdate<Cfg>::size(),
                                      updates->getSize(),
                                      runtime.stream());
    }
  }

  // The flux of every face that takes a corrector, from the two traces of the face, into the
  // state: a batch per face (kernels::FusesFaces), as on the host.
  const auto target = kernels::operand<tensor::Q>(inner_keys::Wp::Id::FluxTarget);
  kernels::internal::runFaceBatches<Cfg>(
      deviceCorrectorPrototype_,
      *KernelNames::FaceCorrector,
      *ComputationKind::None,
      table,
      runtime,
      [&](auto& krnl, auto& entry, std::size_t face) {
        kernels::bindOperandsBatched<Cfg>(
            krnl,
            entry,
            target,
            kernels::operand<tensor::faceTrace>(inner_keys::Wp::Id::FaceTrace),
            kernels::operand<tensor::faceTraceNeighbor>(inner_keys::Wp::Id::FaceTraceNeighbor),
            kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData,
                                                       face),
            kernels::heldBy<NeighboringIntegrationData<Cfg>>(
                inner_keys::Wp::Id::NeighborIntegrationData, face));
      });

  // the faces towards another medium, which are in batches of their own
  coupledCorrector_.applyBatched(table, runtime, timeStepWidth, target);

  // the flux the fault imposes on its faces, as the linear solvers lift it
  kernels::applyFaultFluxesBatched<Cfg>(deviceDrPrototype_, target, table, runtime);

  if constexpr (CurvedParameters<Cfg>) {
    // the inverse of the mass matrix weighed with the Jacobian determinant, to what all the faces
    // of a cell that may be curved lifted at once, as on the host
    if (table.contains(cellsKey)) {
      kernel::gpu_damageWeightAdjust<Cfg> weight = deviceWeightAdjustPrototype_;
      kernels::bindOperandsBatched<Cfg>(
          weight,
          table[cellsKey],
          kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData),
          kernels::operand<tensor::curvedUpdate>(inner_keys::Wp::Id::FluxTarget),
          kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs));
      kernels::runBatched<Cfg>(weight, runtime);
    }
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
std::pair<PerformanceEstimate, PerformanceEstimate> Neighbor<Cfg>::metrics(
    const CellLocalInformation& cellInformation,
    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const {
  PerformanceEstimate estimate =
      kernels::faceCorrectorMetrics<Cfg>(cellInformation, Solver<Cfg>::CorrectsFaultFaces);
  PerformanceEstimate drEstimate;
  std::uint64_t reals = 2 * tensor::Q<Cfg>::size();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      drEstimate += PerformanceEstimate::fromKernel<dynamicRupture::kernel::nodalFlux<Cfg>>(
          cellDrMapping[face].side, cellDrMapping[face].faceRelation);
      continue;
    }
    // the two traces, and the pair of the face, in two parts, or what a corrector of its own takes
    std::size_t family = 0;
    reals += 2 * Solver<Cfg>::FaceTraceSize + (coupledFace<Cfg>(cellInformation, face, &family)
                                                   ? couplingSize<Cfg>(family)
                                                   : 3 * tensor::AplusT<Cfg>::size());
  }
  if constexpr (CurvedParameters<Cfg>) {
    // and the inverse of the mass matrix weighed with J, applied to what the faces lifted
    estimate += PerformanceEstimate::fromKernel<kernel::damageWeightAdjust<Cfg>>();
  }
  estimate.bytes = reals * sizeof(real);
  return {estimate, drEstimate};
}

#define SEISSOL_INSTANTIATE(Cfg) template class Neighbor<Cfg>;
SEISSOL_FOR_EACH_CONFIG_NONLINEARCK(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::nonlinearck
