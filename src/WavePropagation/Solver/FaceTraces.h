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
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cstddef>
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

/// Adds the trace `trace` of a step to the trace `buffer` a neighbor with a larger time step reads
/// (BufferType::AccumulatedIntegrals): a sum, unless the solver of the configuration `Cfg` folds a
/// trace into it otherwise (a nonlinear solver keeps the bounds of its waves as a maximum), which
/// it says with a function of its own.
template <typename Cfg>
void accumulateFaceTrace(Real<Cfg>* buffer, const Real<Cfg>* trace) {
  if constexpr (requires { SolverOf<Cfg>::accumulateFaceTrace(buffer, trace); }) {
    SolverOf<Cfg>::accumulateFaceTrace(buffer, trace);
  } else {
#pragma omp simd
    for (std::size_t dof = 0; dof < SolverOf<Cfg>::FaceTraceSize; ++dof) {
      buffer[dof] += trace[dof];
    }
  }
}

/// Hands a kernel the traces of the time derivatives of a cell of the configuration `Cfg` on a
/// face, at `faceDerivatives`: one trace per derivative, each with the modes it reaches, one after
/// the other (SpacetimeKernel::computeFaceDerivatives); for a predictor without derivatives, its
/// one trace.
template <typename Cfg, typename KernelT, typename PtrT>
void bindFaceDerivatives(KernelT& krnl, PtrT* faceDerivatives) {
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
    krnl.faceDerivatives(i) =
        faceDerivatives + yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(1, i);
  }
}

/// The same for a batch, where the traces of a member are an offset into what each pointer holds.
template <typename Cfg, typename KernelT, typename PtrT>
void bindFaceDerivativesBatched(KernelT& krnl, PtrT** faceDerivatives) {
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
    krnl.faceDerivatives(i) = faceDerivatives;
    krnl.extraOffset_faceDerivatives(i) =
        yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(1, i);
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
/// A face towards a neighbor of another family of configurations (see ConfigBoundary) reads a trace
/// of zeros as well, and its corrector applies the flux of the cell's own side alone; the trace of
/// the neighbor, converted with the coupling matrix of the face into the cell's parametrisation of
/// the face, is in `coupledTraces` (null for the other faces, or no array at all), to which the
/// corrector applies the flux of the cell for the side of the neighbor
/// (NeighboringIntegrationData::nAmNm1) on top, as the cell's own trace. The faces of a companion
/// with a trace there take a corrector of their own instead (CoupledCorrector), and none here.
///
/// The same goes for the part of the flux that the jump of the traces does not have, on the faces
/// with one (CellLocalInformation::ownTraceFluxes): that matrix then is the one for the trace of
/// the cell alone (initializer::splitGodunovStates).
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
  if constexpr (!NodalMaterial<Cfg>) {
    if (coupledTraces == nullptr && cellInformation.ownTraceFluxes == 0) {
      return;
    }
    alignas(Alignment) static constexpr Real<Cfg> ZeroTrace[tensor::faceTrace<Cfg>::size()]{};
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      // the converted trace as the cell's own, or that trace itself, with the second matrix
      const auto* trace = coupledTraces != nullptr ? (*coupledTraces)[face] : nullptr;
      if (trace == nullptr && cellInformation.hasOwnTraceFlux(face)) {
        trace = data.template get<LTS::FaceTraces>()[face];
      }
      if (trace != nullptr) {
        krnl.faceTrace = trace;
        krnl.faceTraceNeighbor = ZeroTrace;
        krnl.AplusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];
        krnl.execute(face);
      }
    }
  }
}

/// Whether the device kernels of the faces of a cell of the configuration `Cfg` take the four
/// faces at once (see fusesFaces in the code generator). Those of NonLinearCK take one face, as the
/// host kernels do, and a batch of them has the cells of one face (internal::runFaceBatches).
template <typename Cfg>
constexpr bool FusesFaces = [] {
  if constexpr (requires { SolverOf<Cfg>::FusesFaces; }) {
    return SolverOf<Cfg>::FusesFaces;
  } else {
    return true;
  }
}();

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
template <typename Cfg, typename KernelT, typename CountedT, typename BindT>
void runFaceBatches(const KernelT& prototype,
                    std::size_t kernelName,
                    std::size_t kind,
                    CountedT counted,
                    recording::ConditionalTable& table,
                    parallel::runtime::StreamRuntime& runtime,
                    const BindT& bind) {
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
    krnl.execute(face);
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
  const auto cells = entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getSize();
  krnl.numElements = cells;
  SEISSOL_BIND_BATCH(
      krnl, I, entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getBatchData(), 0);
  auto** traces = entry.template get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr();
  if constexpr (requires { krnl.faceTracesBlock; }) {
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

/// applyFaceCorrectors on the device: one kernel applies the correctors of the four faces of every
/// cell of the batch the recorder noted (see recording::NeighIntegrationRecorder);
/// `bindTarget(krnl, entry)` hands the kernel what the cells lift into. A face that takes no
/// corrector (appliesFaceCorrector) reads a trace of zeros on both sides, which its corrector turns
/// into nothing. The cells with a face towards a neighbor of another family of configurations run
/// once more, with the converted trace of the neighbor as the own one of that face, zeros
/// elsewhere, and the operator of the side of the neighbor (NeighboringIntegrationData::nAmNm1);
/// those of a companion read zeros there, and take a corrector of their own (CoupledCorrector). So
/// do the cells with a face whose flux has a part in their own trace alone, with that trace there.
template <typename Cfg, typename KernelT, typename BindTargetT>
void applyFaceCorrectorsBatched(const KernelT& prototype,
                                recording::ConditionalTable& table,
                                parallel::runtime::StreamRuntime& runtime,
                                const BindTargetT& bindTarget) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  const auto run = [&](recording::BatchTable& entry, auto operatorId, const auto& bindOperator) {
    const auto pointers = [&](auto id) {
      return const_cast<const real**>(entry.template get<real*>(id)->getDeviceDataPtr());
    };
    KernelT krnl = prototype;
    const auto cells = entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getSize();
    krnl.numElements = cells;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      krnl.faceTraces(face) =
          internal::ofFace(pointers(inner_keys::Wp::Id::FaceTrace), face, cells);
      krnl.faceTracesNeighbor(face) =
          internal::ofFace(pointers(inner_keys::Wp::Id::FaceTraceNeighbor), face, cells);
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
    run(table[key],
        inner_keys::Wp::Id::LocalIntegrationData,
        [](auto& krnl, const auto& localIntegration) {
          bindFaceCorrectorOperandsBatched<Cfg>(krnl, localIntegration);
        });
  }

  const ConditionalKey coupledKey(KernelNames::FaceCorrector || KernelNames::ConfigBoundary);
  if constexpr (!NodalMaterial<Cfg>) {
    if (table.contains(coupledKey)) {
      run(table[coupledKey],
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
