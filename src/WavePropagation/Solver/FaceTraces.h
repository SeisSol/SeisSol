// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Offset.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <yateto.h>

/// The corrector of a cell works from face traces (see docs/face-traces.rst): after the predictor,
/// a cell writes the trace of its time integral on each of its faces (LTS::FaceTraces), in the face
/// basis; the corrector of a face applies the flux to that trace and the one the neighbor wrote on
/// the same face, and lifts the result into the cell. See _configureTraces in the generator.
namespace seissol::kernels {

/// Writes the trace of the time integral `timeIntegrated` of a cell on each of its faces
/// (LTS::FaceTraces), each in the parametrisation of the face its traces take
/// (CellLocalInformation::traceSides); `prototype` is a faceTrace kernel with its globals bound.
template <typename Cfg, typename KernelT>
void writeFaceTraces(const KernelT& prototype,
                     const Real<Cfg>* timeIntegrated,
                     LTS::Ref<Cfg>& data) {
  KernelT krnl = prototype;
  krnl.I = timeIntegrated;
  const auto& cellInformation = data.template get<LTS::CellInformation>();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
    krnl.execute(face, cellInformation.traceSides[face]);
  }
}

/// Hands a kernel the traces of the time derivatives of a cell of the configuration `Cfg` on a
/// face, at `faceDerivatives`: one trace per derivative, each with the modes it reaches, one after
/// the other (SpacetimeKernel::computeFaceDerivatives); for a predictor without derivatives, its
/// one trace.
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

/// Hands the corrector of a face what it applies to the jump of the two traces of the face, in
/// whichever of the two shapes the cell carries it: the rotation of the face together with the one
/// set of scalars at its points, or the matrix of the cell's own side, with the rotation folded in
/// (see initializer::toCorrectorForm).
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindCorrectorOperands(KernelT& krnl,
                           const LocalIntegrationT<Cfg>& localIntegration,
                           std::size_t face) {
  if constexpr (NodalFlux<Cfg>) {
    bindFaceRotation<Cfg>(krnl, localIntegration.faceRotation[face]);
    for (std::size_t coefficient = 0; coefficient < FluxCoefficientCount<Cfg>; ++coefficient) {
      krnl.fluxCoefficients(coefficient) = localIntegration.fluxCoefficients[face][coefficient];
    }
  } else {
    krnl.AplusT = localIntegration.nApNm1[face];
  }
}

/// Applies the corrector of every face of a cell that takes one (appliesFaceCorrector) into what
/// the kernel `prototype` has bound as its target: the cell's own trace of the face against
/// `neighborTraces`, the trace the neighbor wrote there over the cell's interval. A face without a
/// neighbor reads a trace of zeros there (LTS::ZeroFaceTrace): a boundary face, whose own flux the
/// face carries in its operator, and a fault face, where the corrector subtracts the normal flux of
/// the cell's own trace alone.
///
/// A face towards a neighbor of another family of configurations (see ConfigBoundary) reads a trace
/// of zeros as well, and its corrector applies the flux of the cell's own side alone; the trace of
/// the neighbor, converted with the coupling matrix of the face, is in `coupledTraces` (null for
/// the other faces, or no array at all), to which the corrector applies the flux of the cell for
/// the side of the neighbor (NeighboringIntegrationData::nAmNm1) on top.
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
    krnl.faceTrace = data.template get<LTS::FaceTraces>()[face];
    krnl.faceTraceNeighbor = neighborTraces[face];
    bindCorrectorOperands(krnl, data.template get<LTS::LocalIntegration>(), face);
    krnl.execute(face, cellInformation.traceSides[face]);
  }
  if constexpr (!NodalFlux<Cfg>) {
    if (coupledTraces != nullptr) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if ((*coupledTraces)[face] != nullptr) {
          // the converted trace as the cell's own, against the trace of zeros the neighbor has
          // here, with the matrix of the side of the neighbor
          krnl.faceTrace = (*coupledTraces)[face];
          krnl.faceTraceNeighbor = neighborTraces[face];
          krnl.AplusT = data.template get<LTS::NeighboringIntegration>().nAmNm1[face];
          krnl.execute(face, cellInformation.traceSides[face]);
        }
      }
    }
  }
}

/// Whether the device kernels of the faces of a cell of the configuration `Cfg` take the four
/// faces at once, with the side of each face as data (tensor::traceSide; see fusesFaces in the code
/// generator). Those of NonLinearCK take one face, with a member of their family per side, and a
/// batch of them has the cells on one side of one face (faceSideKey, internal::runFaceSideBatches).
template <typename Cfg>
constexpr bool FusesFaces = [] {
  if constexpr (requires { SolverOf<Cfg>::FusesFaces; }) {
    return SolverOf<Cfg>::FusesFaces;
  } else {
    return true;
  }
}();

/// The key of the batch of the kernel `kernelName` of the kind `kind` for the cells on side `side`
/// of their face `face`, where the kernels of the faces take one face (see FusesFaces).
inline recording::ConditionalKey
    faceSideKey(std::size_t kernelName, std::size_t kind, std::size_t face, std::size_t side) {
  return recording::ConditionalKey(kernelName, kind, face, side);
}

/// How many reals the operators of the two sides of a face take in a layer of cells of the
/// configuration `Cfg` (LTS::TraceSideOperators): on a device, whose kernels take the side of a
/// face as data (tensor::traceSide); none on the host, whose kernels take it as an index, nor where
/// the device kernels do so too (see FusesFaces).
template <typename Cfg>
constexpr std::size_t traceSideOperatorsSize() {
#ifdef ACL_DEVICE
  if constexpr (FusesFaces<Cfg>) {
    return 2 * kernels::size<tensor::traceSide<Cfg>>(0);
  } else {
    return 0;
  }
#else
  return 0;
#endif
}

/// Writes the operators of the two sides of a face, the identity and the reflection, one after the
/// other, where the device kernels that take the side as data read them (see
/// traceSideOperatorsSize).
template <typename Cfg>
void writeTraceSideOperators([[maybe_unused]] Real<Cfg>* operators) {
#ifdef ACL_DEVICE
  if constexpr (FusesFaces<Cfg>) {
    constexpr auto Size = kernels::size<tensor::traceSide<Cfg>>(0);
    for (std::size_t side = 0; side < 2; ++side) {
      std::copy_n(init::traceSideOperator<Cfg>::Values[side], Size, operators + side * Size);
    }
  }
#endif
}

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
/// batch, with the operator of the side each cell of the batch is on
/// (inner_keys::Wp::Id::TraceSide); `counted` is a pointer array of the batch. The batches run one
/// after the other on the stream of `runtime`.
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
    krnl.traceSide(face) = const_cast<const real**>(
        entry.template get<real*>(inner_keys::Wp::Id::TraceSide)->getDeviceDataPtr());
    bind(krnl, entry, face);
    krnl.streamPtr = runtime.stream();
    krnl.execute(face);
  }
}

/// The same for the kernels that take one face and the side of the face as a member of their
/// family (see FusesFaces): every batch the recorders noted under `kernelName` and `kind` for a
/// face and a side (faceSideKey) runs with the member of both, once `bind(krnl, entry, face)` has
/// handed it the batch.
template <typename Cfg, typename KernelT, typename CountedT, typename BindT>
void runFaceSideBatches(const KernelT& prototype,
                        std::size_t kernelName,
                        std::size_t kind,
                        CountedT counted,
                        recording::ConditionalTable& table,
                        parallel::runtime::StreamRuntime& runtime,
                        const BindT& bind) {
  using real = Real<Cfg>;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t side = 0; side < 2; ++side) {
      const auto key = faceSideKey(kernelName, kind, face, side);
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
      krnl.execute(face, side);
    }
  }
}
} // namespace internal

/// writeFaceTraces on the device: one kernel writes the traces of the four faces of every cell of
/// the batch the recorder noted, each face with the operator of the side its cell is on there
/// (see recording::LocalIntegrationRecorder).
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
  krnl.I = const_cast<const real**>(
      entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());
  auto** traces = entry.template get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr();
  auto** sides = const_cast<const real**>(
      entry.template get<real*>(inner_keys::Wp::Id::TraceSide)->getDeviceDataPtr());
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    krnl.faceTraces(face) = internal::ofFace(traces, face, cells);
    krnl.traceSide(face) = internal::ofFace(sides, face, cells);
  }
  auto tmpMem =
      runtime.memoryHandle<real>((KernelT::TmpMaxMemRequiredInBytes * cells) / sizeof(real));
  krnl.linearAllocator.initialize(tmpMem.get());
  krnl.streamPtr = runtime.stream();
  krnl.execute();
}

/// applyFaceCorrectors on the device: one kernel applies the correctors of the four faces of every
/// cell of the batch the recorder noted, each face with the operator of the side its cell is on
/// there (see recording::NeighIntegrationRecorder); `bindTarget(krnl, entry)` hands the kernel what
/// the cells lift into. A face that takes no corrector (appliesFaceCorrector) reads a trace of
/// zeros on both sides, which its corrector turns into nothing. The cells with a face towards a
/// neighbor of another family of configurations run once more, with the converted trace of the
/// neighbor as the own one of that face, zeros elsewhere, and the operator of the side of the
/// neighbor (NeighboringIntegrationData::nAmNm1).
template <typename Cfg, typename KernelT, typename BindTargetT>
void applyFaceCorrectorsBatched(const KernelT& prototype,
                                recording::ConditionalTable& table,
                                parallel::runtime::StreamRuntime& runtime,
                                const BindTargetT& bindTarget) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  const auto run = [&](recording::BatchTable& entry, const auto& bindOperands) {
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
      krnl.traceSide(face) = internal::ofFace(pointers(inner_keys::Wp::Id::TraceSide), face, cells);
    }
    bindOperands(krnl, pointers);
    bindTarget(krnl, entry);
    auto tmpMem =
        runtime.memoryHandle<real>((KernelT::TmpMaxMemRequiredInBytes * cells) / sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  };

  const ConditionalKey key(*KernelNames::FaceCorrector, *ComputationKind::None);
  if (table.contains(key)) {
    run(table[key], [](auto& krnl, const auto& pointers) {
      bindFaceCorrectorOperandsBatched<Cfg>(krnl,
                                            pointers(inner_keys::Wp::Id::LocalIntegrationData));
    });
  }

  const ConditionalKey coupledKey(KernelNames::FaceCorrector || KernelNames::ConfigBoundary);
  if constexpr (!NodalFlux<Cfg>) {
    if (table.contains(coupledKey)) {
      run(table[coupledKey], [](auto& krnl, const auto& pointers) {
        using Data = NeighboringIntegrationData<Cfg>;
        SEISSOL_ARRAY_OFFSET_ASSERT(Data, nAmNm1);
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          krnl.faceAplusT(face) = pointers(inner_keys::Wp::Id::NeighborIntegrationData);
          krnl.extraOffset_faceAplusT(face) = SEISSOL_ARRAY_OFFSET(Data, nAmNm1, face);
        }
      });
    }
  }
}
#endif

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACETRACES_H_
