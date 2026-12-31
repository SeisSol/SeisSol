// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Offset.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/Substeps.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <type_traits>
#include <variant>
#include <yateto.h>

/// The corrector of a cell works from face traces (see docs/face-traces.rst): after the predictor,
/// a cell writes the trace of its time integral on each of its faces (LTS::FaceTraces), in the face
/// basis; the corrector of a face applies the flux to that trace and the one the neighbor wrote on
/// the same face, and lifts the result into the cell. See _configureTraces in the generator.
namespace seissol::kernels {

/// Writes the trace of the time integral `timeIntegrated` of a cell on each of its faces
/// (LTS::FaceTraces), each in the cell's own parametrisation of the face; `prototype` is a
/// faceTrace kernel with its globals bound.
template <typename Cfg, typename KernelT>
void writeFaceTraces(const KernelT& prototype,
                     const Real<Cfg>* timeIntegrated,
                     LTS::Ref<Cfg>& data) {
  KernelT krnl = prototype;
  krnl.I = timeIntegrated;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
    krnl.execute(face);
  }
}

/// Where the trace of the time derivative `derivative` of a cell of the configuration `Cfg` starts
/// among those that the cell leaves on a face. They lie one after the other, each with the modes it
/// reaches; where the kernels of a device may fill whole blocks of its memory (paddedOutput), each
/// one starts at such a block. Behind the last one, this is how much room all of them take
/// (Solver::FaceDerivativesSize).
template <typename Cfg>
constexpr std::size_t faceDerivativeOffset(std::size_t derivative) {
  return yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(paddedOutput<Cfg>(1), derivative);
}

/// Hands a kernel the traces of the time derivatives of a cell of the configuration `Cfg` on a
/// face, at `faceDerivatives` (faceDerivativeOffset, SpacetimeKernel::computeFaceDerivatives); for
/// a predictor without derivatives, its one trace.
template <typename Cfg, typename KernelT, typename PtrT>
void bindFaceDerivatives(KernelT& krnl, PtrT* faceDerivatives) {
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
    krnl.faceDerivatives(i) = faceDerivatives + faceDerivativeOffset<Cfg>(i);
  }
}

/// The same for a batch, where the traces of a member are an offset into what each pointer holds.
template <typename Cfg, typename KernelT, typename PtrT>
void bindFaceDerivativesBatched(KernelT& krnl, PtrT** faceDerivatives) {
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
    krnl.faceDerivatives(i) = faceDerivatives;
    krnl.extraOffset_faceDerivatives(i) = faceDerivativeOffset<Cfg>(i);
  }
}

/// Hands a kernel the scaled normal of a face at its points, and the matrix there that takes the
/// interface variables of a state outside of the cell into the flux (InterfaceFlux, see
/// initializer::InterfaceFace).
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindInterfaceOperands(KernelT& krnl,
                           const LocalIntegrationT<Cfg>& localIntegration,
                           std::size_t face) {
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    krnl.faceNormal(d) = localIntegration.faceNormal[face][d];
  }
  krnl.interfaceFlux = localIntegration.interfaceFlux[face];
}

/// The same for the faces `face` of a batch of cells, where the operands are offsets into what the
/// cells hold (`localIntegrationPtrs`) rather than pointers.
template <typename Cfg, typename KernelT>
void bindInterfaceOperandsBatched(KernelT& krnl,
                                  const Real<Cfg>** localIntegrationPtrs,
                                  std::size_t face) {
  using real = Real<Cfg>;
  using Data = LocalIntegrationData<Cfg>;
  SEISSOL_ARRAY_OFFSET_ASSERT(Data, faceNormal);
  SEISSOL_ARRAY_OFFSET_ASSERT(Data, interfaceFlux);
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    krnl.faceNormal(d) = localIntegrationPtrs;
    krnl.extraOffset_faceNormal(d) =
        SEISSOL_ARRAY_OFFSET(Data, faceNormal, face) + d * FluxFaceNodes<Cfg>;
  }
  krnl.interfaceFlux = localIntegrationPtrs;
  krnl.extraOffset_interfaceFlux = SEISSOL_ARRAY_OFFSET(Data, interfaceFlux, face);
}

/// Hands the corrector of a face what it applies to the jump of the two traces of the face, in
/// whichever of the three shapes the cell carries it: the rotation of the face together with the
/// one set of scalars at its points (NodalFlux); the normal and the matrix at its points
/// (InterfaceFlux, see initializer::InterfaceFace); or the matrix of the cell's own side, with the
/// rotation folded in (see initializer::toCorrectorForm).
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindCorrectorOperands(KernelT& krnl,
                           const LocalIntegrationT<Cfg>& localIntegration,
                           std::size_t face) {
  if constexpr (NodalFlux<Cfg>) {
    krnl.T = localIntegration.faceRotation[face];
    for (std::size_t coefficient = 0; coefficient < FluxCoefficientCount<Cfg>; ++coefficient) {
      krnl.fluxCoefficients(coefficient) = localIntegration.fluxCoefficients[face][coefficient];
    }
  } else if constexpr (InterfaceFlux<Cfg>) {
    bindInterfaceOperands(krnl, localIntegration, face);
    if constexpr (InterfaceSkin<Cfg>) {
      krnl.interfaceSkin = localIntegration.interfaceSkin[face];
    }
  } else {
    krnl.AplusT = localIntegration.nApNm1[face];
  }
}

/// Applies the corrector of every face of a cell that takes one (appliesFaceCorrector) into what
/// the kernel `prototype` has bound as its target: the cell's own trace of the face against
/// `neighborTraces`, the trace the neighbor wrote there over the cell's interval, in its own
/// parametrisation of the face, which the corrector reads through the reflection of the face. A
/// face without a neighbor reads a trace of zeros there (LTS::ZeroFaceTrace): a boundary face,
/// whose own flux the face carries in its operator, and a fault face, where the corrector subtracts
/// the normal flux of the cell's own trace alone.
///
/// The faces of a companion with a trace in `coupledTraces` (null for the other faces, or no array
/// at all) take a corrector of their own instead (CoupledCorrector), and none here.
///
/// On a face whose flux has a part that the jump of the traces does not have
/// (CellLocalInformation::ownTraceFluxes), the corrector runs once more, for the trace of the cell
/// alone and with the matrix for that part (NeighboringIntegrationData::nAmNm1, see
/// initializer::splitGodunovStates).
template <typename Cfg, typename KernelT>
void applyFaceCorrectors(
    const KernelT& prototype,
    const std::array<const Real<Cfg>*, Cell::NumFaces>& neighborTraces,
    LTS::Ref<Cfg>& data,
    const std::array<const Real<Cfg>*, Cell::NumFaces>* coupledTraces = nullptr) {
  KernelT krnl = prototype;
  const auto& cellInformation = data.template get<LTS::CellInformation>();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (!appliesFaceCorrector<Cfg>(cellInformation.faceTypes[face])) {
      continue;
    }
    if (NodalMaterial<Cfg> && coupledTraces != nullptr && (*coupledTraces)[face] != nullptr) {
      continue;
    }
    krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
    krnl.faceTraceNeighbor = neighborTraces[face];
    bindCorrectorOperands(krnl, data.template get<LTS::LocalIntegration>(), face);
    krnl.execute(face);
  }
  if constexpr (OwnTraceFluxes<Cfg>) {
    if (cellInformation.ownTraceFluxes == 0) {
      return;
    }
    alignas(Alignment) static constexpr Real<Cfg> ZeroTrace[tensor::faceTrace<Cfg>::size()]{};
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation.hasOwnTraceFlux(face)) {
        krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
        krnl.faceTraceNeighbor = ZeroTrace;
        krnl.AplusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];
        krnl.execute(face);
      }
    }
  }
}

/// Whether the device has a kernel for the correctors of the four faces of a cell that takes the
/// traces from the time integrals of the cell and of its neighbors instead of from memory: in the
/// Bernstein basis, a trace is a few of the modes of a cell, and which of those of a neighbor
/// follows from the face that the neighbor has there (readsIntegrals in
/// codegen/kernels/aderdg/aderdg.py). Which cells take it, and what their neighbors leave for them,
/// is up to recording::IntegralExchange.
#ifdef ACL_DEVICE
template <typename Cfg>
inline constexpr bool ReadsNeighborIntegrals = !std::is_void_v<kernel::gpu_integralCorrectors<Cfg>>;
#else
template <typename Cfg>
inline constexpr bool ReadsNeighborIntegrals = false;
#endif

/// How many zeros a layer of the configuration `Cfg` has for the faces without a neighbor
/// (LTS::ZeroFaceTrace): a trace, or a time integral where the correctors may read these.
template <typename Cfg>
inline constexpr std::size_t ZeroTraceSize =
    ReadsNeighborIntegrals<Cfg>
        ? std::max(SolverOf<Cfg>::FaceTraceSize, SolverOf<Cfg>::IntegralsSize)
        : SolverOf<Cfg>::FaceTraceSize;

#ifdef ACL_DEVICE
namespace internal {
/// The pointers of one face in an array the recorders fill face after face for the cells of a
/// batch (see recording::LocalIntegrationRecorder): those of face `face` start `face * cells` in.
template <typename T>
T** ofFace(T** pointers, std::size_t face, std::size_t cells) {
  return pointers + face * cells;
}

/// Runs the member `face` of the kernel family of `prototype` on every batch the recorders noted
/// under `kernelName` and `kind` for that face, once `bind(krnl, entry, face)` has handed it the
/// batch; `counted` is a pointer array of the batch. The batches run one after the other on the
/// stream of `runtime`.
template <typename Cfg, typename KernelT, typename CountedT, typename BindT, typename... MemberT>
void runFaceBatches(const KernelT& prototype,
                    std::size_t kernelName,
                    std::size_t kind,
                    CountedT counted,
                    recording::ConditionalTable& table,
                    parallel::runtime::StreamRuntime& runtime,
                    const BindT& bind,
                    MemberT... member) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const ConditionalKey key(kernelName, kind, face);
    if (!table.contains(key)) {
      continue;
    }
    auto& entry = table[key];
    KernelT krnl = prototype;
    krnl.numElements = entry.template get<real*>(counted)->getSize();
    auto tmpMem = runtime.memoryHandle<real>(
        (KernelT::TmpMaxMemRequiredInBytes * krnl.numElements) / sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    bind(krnl, entry, face);
    krnl.streamPtr = runtime.stream();
    krnl.execute(face, member...);
  }
}
} // namespace internal

/// writeFaceTraces on the device: one kernel writes the traces of the four faces of every cell of
/// the batch the recorder noted (see recording::LocalIntegrationRecorder), as four outputs or,
/// where the generator gives it the stacked product (blocksFaceTraces), into the block of the four
/// traces of a cell, which starts at the trace of face 0 (see initializer::allocateTransferInfo).
template <typename Cfg, typename KernelT>
void writeFaceTracesBatched(const KernelT& prototype,
                            recording::ConditionalTable& table,
                            parallel::runtime::StreamRuntime& runtime) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::None);
  if (!table.contains(key)) {
    return;
  }
  auto& entry = table[key];
  KernelT krnl = prototype;
  const auto cells =
      entry.template get<real*>(inner_keys::Wp::Id::FaceTrace)->getSize() / Cell::NumFaces;
  krnl.numElements = cells;
  // (some of the cells may write none, as nobody reads them, see recording::IntegralExchange)
  if constexpr (requires { krnl.elementIndices; }) {
    krnl.elementIndices =
        entry.template get<unsigned>(inner_keys::Indices::Id::Cells)->getDeviceDataPtr();
  }
  SEISSOL_BIND_BATCH(
      krnl, I, entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getBatchData(), 0);
  auto** traces = entry.template get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr();
  if constexpr (requires { krnl.faceTracesBlock; }) {
    static_assert(paddedOutput<Cfg>(kernels::size<tensor::faceTrace<Cfg>>()) ==
                      kernels::size<tensor::faceTrace<Cfg>>(),
                  "The four traces of a cell have to follow each other without a gap.");
    krnl.faceTracesBlock = internal::ofFace(traces, 0, cells);
  } else {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      krnl.faceTraces(face) = internal::ofFace(traces, face, cells);
    }
  }
  auto tmpMem =
      runtime.memoryHandle<real>((KernelT::TmpMaxMemRequiredInBytes * cells) / sizeof(real));
  krnl.linearAllocator.initialize(tmpMem.get());
  krnl.streamPtr = runtime.stream();
  krnl.execute();
}

/// Hands a device kernel with the correctors of the four faces of its cells the traces on both
/// sides of these faces, as the batch `entry` of the cells has them (see
/// recording::NeighIntegrationRecorder); `substep` is which of the steps of the cells within one of
/// a neighbor with a larger time step this is. Returns the number of the cells.
template <typename Cfg, typename KernelT>
std::size_t bindTracesBatched(KernelT& krnl, recording::BatchTable& entry, std::size_t substep) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  auto* traces = entry.template get<real*>(inner_keys::Wp::Id::FaceTrace);
  auto* neighborTraces = entry.template get<real*>(inner_keys::Wp::Id::FaceTraceNeighbor);
  const auto cells = traces->getSize() / Cell::NumFaces;
  const auto** ofNeighbors =
      const_cast<const real**>(neighborTraces->getDeviceDataPtr()) +
      startOfSubstep(neighborTraces->getSize(), Cell::NumFaces * cells, substep);
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    krnl.faceTraces(face) =
        internal::ofFace(const_cast<const real**>(traces->getDeviceDataPtr()), face, cells);
    krnl.faceTracesNeighbor(face) = internal::ofFace(ofNeighbors, face, cells);
  }
  return cells;
}

/// The kernels of the device for the correctors of the four faces of a cell, with their globals
/// bound (applyFaceCorrectorsBatched).
template <typename Cfg>
struct BatchedFaceCorrectors {
  // with the flux matrices of the faces, or what forms them
  kernel::gpu_faceCorrectors<Cfg> matrices;
  // with the numbers of the waves at the faces, in a build that has it (FactoredFlux)
  std::conditional_t<FactoredFlux<Cfg>, kernel::gpu_faceCorrectorsFactored<Cfg>, std::monostate>
      numbers;
  // the same from the time integrals (ReadsNeighborIntegrals), with the numbers if the build has
  // them, and else with the matrices
  std::conditional_t<ReadsNeighborIntegrals<Cfg>,
                     kernel::gpu_integralCorrectors<Cfg>,
                     std::monostate>
      integrals;

  template <typename GlobalDataT>
  void bindGlobals(const GlobalDataT& global) {
    matrices.bindGlobals(global);
    if constexpr (FactoredFlux<Cfg>) {
      numbers.bindGlobals(global);
    }
    if constexpr (ReadsNeighborIntegrals<Cfg>) {
      integrals.bindGlobals(global);
    }
  }
};

/// applyFaceCorrectors on the device: one kernel applies the correctors of the four faces of every
/// cell of the batch the recorder noted (see recording::NeighIntegrationRecorder);
/// `bindTarget(krnl, entry)` hands the kernel what the cells lift into, and `substep` is which of
/// the steps of the cells within one of a neighbor with a larger time step this is. A face that
/// takes no corrector (appliesFaceCorrector) reads a trace of zeros on both sides, which its
/// corrector turns into nothing; so does a face of a companion towards a neighbor of another family
/// of configurations, which takes a corrector of its own (CoupledCorrector).
///
/// The cells with the numbers of the waves at their faces (FactoredFlux) take the flux from these,
/// in a kernel of their own, and the others from their flux matrices. The cells that read the time
/// integrals of their neighbors (ReadsNeighborIntegrals) have a kernel of their own as well. The
/// cells with a face whose flux has a part in their own trace alone run once more, with that trace
/// there, zeros elsewhere, and the operator for it (NeighboringIntegrationData::nAmNm1).
template <typename Cfg, typename BindTargetT>
void applyFaceCorrectorsBatched(const BatchedFaceCorrectors<Cfg>& prototypes,
                                recording::ConditionalTable& table,
                                std::size_t substep,
                                parallel::runtime::StreamRuntime& runtime,
                                const BindTargetT& bindTarget) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  const auto run = [&](const auto& prototype,
                       recording::BatchTable& entry,
                       auto operatorId,
                       const auto& bindOperator) {
    using KernelT = std::decay_t<decltype(prototype)>;
    KernelT krnl = prototype;
    const auto cells = bindTracesBatched<Cfg>(krnl, entry, substep);
    krnl.numElements = cells;
    // (where some of the cells of a layer may take another kernel, see recording::JoinedStep)
    if constexpr (requires { krnl.elementIndices; }) {
      krnl.elementIndices =
          entry.template get<unsigned>(inner_keys::Indices::Id::Cells)->getDeviceDataPtr();
    }
    bindOperator(krnl, entry.template get<real*>(operatorId)->getBatchData());
    bindTarget(krnl, entry);
    auto tmpMem =
        runtime.memoryHandle<real>((KernelT::TmpMaxMemRequiredInBytes * cells) / sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  };

  const ConditionalKey key(*KernelNames::FaceCorrector, *ComputationKind::None);
  if (table.contains(key)) {
    run(prototypes.matrices,
        table[key],
        inner_keys::Wp::Id::LocalIntegrationData,
        [](auto& krnl, const auto& localIntegration) {
          bindFaceCorrectorOperandsBatched<Cfg>(krnl, localIntegration);
        });
  }

  if constexpr (FactoredFlux<Cfg>) {
    const ConditionalKey numbersKey(KernelNames::FaceCorrector || KernelNames::FluxNumbers);
    if (table.contains(numbersKey)) {
      run(prototypes.numbers,
          table[numbersKey],
          inner_keys::Wp::Id::LocalIntegrationData,
          [](auto& krnl, const auto& localIntegration) {
            bindFluxNumbersBatched<Cfg>(krnl, localIntegration);
          });
    }
  }

  if constexpr (ReadsNeighborIntegrals<Cfg>) {
    const ConditionalKey integralsKey(KernelNames::FaceCorrector || KernelNames::NeighborIntegrals);
    if (table.contains(integralsKey)) {
      auto& entry = table[integralsKey];
      auto krnl = prototypes.integrals;
      auto* numbers = entry.template get<unsigned>(inner_keys::Indices::Id::Cells);
      const auto cells = numbers->getSize();
      krnl.numElements = cells;
      krnl.elementIndices = numbers->getDeviceDataPtr();
      SEISSOL_BIND_BATCH(
          krnl, I, entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getBatchData(), 0);
      auto* integrals = entry.template get<real*>(inner_keys::Wp::Id::NeighborIdofs);
      const auto** neighbors =
          const_cast<const real**>(integrals->getDeviceDataPtr()) +
          startOfSubstep(integrals->getSize(), Cell::NumFaces * cells, substep);
      const auto* sides =
          entry.template get<int>(inner_keys::Indices::Id::NeighborSides)->getDeviceDataPtr();
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        krnl.INeighbor(face) = internal::ofFace(neighbors, face, cells);
        // (for all cells of the layer, those of a cell one after the other)
        krnl.neighborSide(face) = sides + face;
        krnl.stride_neighborSide(face) = Cell::NumFaces;
      }
      const auto& localIntegration =
          entry.template get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getBatchData();
      if constexpr (FactoredFlux<Cfg>) {
        bindFluxNumbersBatched<Cfg>(krnl, localIntegration);
      } else {
        bindFaceCorrectorOperandsBatched<Cfg>(krnl, localIntegration);
      }
      bindTarget(krnl, entry);
      auto tmpMem = runtime.memoryHandle<real>((decltype(krnl)::TmpMaxMemRequiredInBytes * cells) /
                                               sizeof(real));
      krnl.linearAllocator.initialize(tmpMem.get());
      krnl.streamPtr = runtime.stream();
      krnl.execute();
    }
  }

  if constexpr (OwnTraceFluxes<Cfg>) {
    const ConditionalKey ownTraceKey(KernelNames::FaceCorrector || KernelNames::OwnTrace);
    if (table.contains(ownTraceKey)) {
      run(prototypes.matrices,
          table[ownTraceKey],
          inner_keys::Wp::Id::NeighborIntegrationData,
          [](auto& krnl, const auto& neighboringIntegration) {
            using Data = NeighboringIntegrationData<Cfg>;
            SEISSOL_ARRAY_OFFSET_ASSERT(Data, nAmNm1);
            for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
              SEISSOL_BIND_BATCH(krnl,
                                 faceAplusT,
                                 neighboringIntegration,
                                 SEISSOL_ARRAY_OFFSET(Data, nAmNm1, face),
                                 face);
            }
          });
    }
  }
}
#endif

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_
