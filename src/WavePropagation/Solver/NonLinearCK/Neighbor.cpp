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
#include "WavePropagation/Solver/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"

#include <iterator>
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
  const auto& cellDrMapping = data.template get<LTS::DRMapping>();
  const auto& localIntegration = data.template get<LTS::LocalIntegration>();
  const auto& neighboringIntegration = data.template get<LTS::NeighboringIntegration>();

  // added to the DOFs once, for the reason given in LinearCK's Local::computeIntegral
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      // What crosses a rupture face is not a state, so the pair of a regular face is zero here and
      // running it would buy nothing. What does cross is the flux the friction law imposed, and
      // this is where it is lifted from the points of the face back onto the cell.
      assert(reinterpret_cast<uintptr_t>(cellDrMapping[face].godunov) % Vectorsize == 0);
      dynamicRupture::kernel::nodalFlux<Cfg> drKrnl = drPrototype_;
      kernels::bindFaultFluxOperands<Cfg>(drKrnl, cellDrMapping[face].fluxSolver);
      drKrnl.QInterpolated = cellDrMapping[face].godunov;
      drKrnl.Q = update;
      drKrnl.execute(cellDrMapping[face].side, cellDrMapping[face].faceRelation);
      continue;
    }

    if (coupledTraces != nullptr && (*coupledTraces)[face] != nullptr) {
      // a neighbor of another medium: the face has a corrector of its own, below
      continue;
    }

    // The flux of the face, from the two traces: a face without a neighbour reads a trace of zeros
    // there (LTS::ZeroFaceTrace), so that its own pair, into which its ghost rule is folded, is all
    // it applies, scaled with its own bound.
    kernel::faceCorrector<Cfg> krnl = correctorPrototype_;
    krnl.Q = update;
    krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
    krnl.faceTraceNeighbor = neighborTraces[face];
    if constexpr (requires { krnl.curvedFaceNormal; }) {
      // where the cell may be curved, the flux at the points of the face (CurvedParameters)
      krnl.curvedFaceNormal = localIntegration.specific.curvedFaceNormal[face];
      krnl.curvedFaceScale = localIntegration.specific.curvedFaceScale[face];
      krnl.curvedFaceKind = localIntegration.specific.curvedFaceKind[face];
    } else {
      krnl.fluxConstant = localIntegration.nApNm1[face];
      krnl.fluxDissipation = neighboringIntegration.nAmNm1[face];
      krnl.fluxDissipationShear = neighboringIntegration.specific.nAmNm1Shear[face];
    }
    krnl.execute(face);
  }
  if (coupledTraces != nullptr) {
    coupledCorrector_.apply(
        data, *coupledTraces, timeStepWidth, [&](auto& krnl) { krnl.Q = update; });
  }

  real* dofs = data.template get<LTS::Dofs>();
  if constexpr (CurvedParameters<Cfg>) {
    // a cell that may be curved lifts its faces without its Jacobian determinant, which the
    // inverse of its mass matrix weighed with it applies, to what all of them lifted at once
    kernel::damageWeightAdjust<Cfg> weight = weightAdjustPrototype_;
    weight.curvedUpdate = update;
    weight.Q = dofs;
    weight.curvedWeight = localIntegration.specific.curvedWeight;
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
  static_assert(std::size(dynamicRupture::kernel::gpu_nodalFlux<Cfg>::ExecutePtrs) ==
                *seissol::recording::DrFaceRelations::Count);

  using namespace seissol::recording;
  using LocalData = LocalIntegrationData<Cfg>;
  using NeighborData = NeighboringIntegrationData<Cfg>;
  SEISSOL_ARRAY_OFFSET_ASSERT(LocalData, nApNm1);
  SEISSOL_ARRAY_OFFSET_ASSERT(NeighborData, nAmNm1);
  SEISSOL_OFFSET_ASSERT(NeighborData, specific);
  SEISSOL_ARRAY_OFFSET_ASSERT(NonLinearNeighborData<Cfg>, nAmNm1Shear);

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
  // state: a batch per face (kernels::FusesFaces), with the operands of the face
  // where the integration data of the cell (the constant part) and of the neighbor (the two parts
  // of the dissipation) keep them, as on the host.
  kernels::internal::runFaceBatches<Cfg>(
      deviceCorrectorPrototype_,
      *KernelNames::FaceCorrector,
      *ComputationKind::None,
      inner_keys::Wp::Id::FluxTarget,
      table,
      runtime,
      [](auto& krnl, auto& entry, std::size_t face) {
        const auto pointers = [&](auto id) {
          return const_cast<const real**>(entry.template get<real*>(id)->getDeviceDataPtr());
        };
        krnl.Q = entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();
        krnl.faceTrace = pointers(inner_keys::Wp::Id::FaceTrace);
        krnl.faceTraceNeighbor = pointers(inner_keys::Wp::Id::FaceTraceNeighbor);
        if constexpr (requires { krnl.curvedFaceNormal; }) {
          // where the cell may be curved, the flux at the points of the face, as on the host
          using SpecificData = NonLinearLocalData<Cfg>;
          SEISSOL_OFFSET_ASSERT(LocalData, specific);
          SEISSOL_ARRAY_OFFSET_ASSERT(SpecificData, curvedFaceNormal);
          SEISSOL_ARRAY_OFFSET_ASSERT(SpecificData, curvedFaceScale);
          SEISSOL_ARRAY_OFFSET_ASSERT(SpecificData, curvedFaceKind);
          const auto specific = SEISSOL_OFFSET(LocalData, specific);
          krnl.curvedFaceNormal = pointers(inner_keys::Wp::Id::LocalIntegrationData);
          krnl.extraOffset_curvedFaceNormal =
              specific + SEISSOL_ARRAY_OFFSET(SpecificData, curvedFaceNormal, face);
          krnl.curvedFaceScale = pointers(inner_keys::Wp::Id::LocalIntegrationData);
          krnl.extraOffset_curvedFaceScale =
              specific + SEISSOL_ARRAY_OFFSET(SpecificData, curvedFaceScale, face);
          krnl.curvedFaceKind = pointers(inner_keys::Wp::Id::LocalIntegrationData);
          krnl.extraOffset_curvedFaceKind =
              specific + SEISSOL_ARRAY_OFFSET(SpecificData, curvedFaceKind, face);
        } else {
          krnl.fluxConstant = pointers(inner_keys::Wp::Id::LocalIntegrationData);
          krnl.extraOffset_fluxConstant = SEISSOL_ARRAY_OFFSET(LocalData, nApNm1, face);
          krnl.fluxDissipation = pointers(inner_keys::Wp::Id::NeighborIntegrationData);
          krnl.extraOffset_fluxDissipation = SEISSOL_ARRAY_OFFSET(NeighborData, nAmNm1, face);
          krnl.fluxDissipationShear = pointers(inner_keys::Wp::Id::NeighborIntegrationData);
          krnl.extraOffset_fluxDissipationShear =
              SEISSOL_OFFSET(NeighborData, specific) +
              SEISSOL_ARRAY_OFFSET(NonLinearNeighborData<Cfg>, nAmNm1Shear, face);
        }
      });

  // the faces towards another medium, which are in batches of their own
  coupledCorrector_.applyBatched(table, runtime, timeStepWidth, [](auto& krnl, auto& entry) {
    krnl.Q = entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();
  });

  // the flux the fault imposes on its faces, as the linear solvers lift it; the face relations of
  // one face are different cells
  dynamicRupture::kernel::gpu_nodalFlux<Cfg> drKrnl = deviceDrPrototype_;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // the side is the minor index here, cf. the NeighIntegrationRecorder
    const auto keyOf = [&](std::size_t i) {
      return ConditionalKey(
          *KernelNames::NeighborFlux, *FaceKinds::DynamicRupture, face, face + Cell::NumFaces * i);
    };
    runtime.envMany(
        *DrFaceRelations::PerFace,
        [&](void* stream, size_t i) {
          const auto faceRelation = face + Cell::NumFaces * i;
          const ConditionalKey key = keyOf(i);
          if (table.contains(key)) {
            auto& entry = table[key];
            const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
            drKrnl.numElements = numElements;
            kernels::bindFaultFluxOperandsBatched<Cfg>(
                drKrnl,
                const_cast<const real**>(
                    entry.get<real*>(inner_keys::Wp::Id::FluxSolver)->getDeviceDataPtr()));
            drKrnl.QInterpolated = const_cast<const real**>(
                entry.get<real*>(inner_keys::Wp::Id::Godunov)->getDeviceDataPtr());
            drKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();

            real* tmpMem = nullptr;
            if constexpr (dynamicRupture::kernel::gpu_nodalFlux<Cfg>::TmpMaxMemRequiredInBytes >
                          0) {
              tmpMem = reinterpret_cast<real*>(device_.api().allocMemAsync(
                  dynamicRupture::kernel::gpu_nodalFlux<Cfg>::TmpMaxMemRequiredInBytes *
                      numElements,
                  stream));
              drKrnl.linearAllocator.initialize(tmpMem);
            }
            drKrnl.streamPtr = stream;
            (drKrnl.*dynamicRupture::kernel::gpu_nodalFlux<Cfg>::ExecutePtrs[faceRelation])();
            if (tmpMem != nullptr) {
              device_.api().freeMemAsync(reinterpret_cast<void*>(tmpMem), stream);
            }
          }
        },
        [&](size_t i) { return table.contains(keyOf(i)); });
  }

  if constexpr (CurvedParameters<Cfg>) {
    // the inverse of the mass matrix weighed with the Jacobian determinant, to what all the faces
    // of a cell that may be curved lifted at once, as on the host
    if (table.contains(cellsKey)) {
      auto& entry = table[cellsKey];
      SEISSOL_OFFSET_ASSERT(LocalData, specific);
      SEISSOL_OFFSET_ASSERT(NonLinearLocalData<Cfg>, curvedWeight);
      kernel::gpu_damageWeightAdjust<Cfg> weight = deviceWeightAdjustPrototype_;
      weight.numElements = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
      weight.curvedUpdate = const_cast<const real**>(
          entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr());
      weight.Q = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
      weight.curvedWeight = const_cast<const real**>(
          entry.template get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
      weight.extraOffset_curvedWeight = SEISSOL_OFFSET(LocalData, specific) +
                                        SEISSOL_OFFSET(NonLinearLocalData<Cfg>, curvedWeight);
      auto tmpMem = runtime.memoryHandle<real>(
          (kernel::gpu_damageWeightAdjust<Cfg>::TmpMaxMemRequiredInBytes * weight.numElements) /
          sizeof(real));
      weight.linearAllocator.initialize(tmpMem.get());
      weight.streamPtr = runtime.stream();
      weight.execute();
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
