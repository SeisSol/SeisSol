// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/LtsSetup.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <optional>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Substeps.h"

#include <Device/device.h>
#include <type_traits>
#include <variant>
#include <yateto.h>
#endif

namespace seissol::kernels {

/// Whether one kernel writes all that the cells of a layer leave on their faces (FaceOutputs). The
/// generator has it where a kernel can find what a cell holds by the number of the cell.
#ifdef ACL_DEVICE
template <typename Cfg>
inline constexpr bool MergesFaceOutputs = !std::is_void_v<kernel::gpu_faceOutputs<Cfg>>;
#else
template <typename Cfg>
inline constexpr bool MergesFaceOutputs = false;
#endif

/// What a cell writes on its faces beside the traces of its time integral, as the flags that the
/// kernel for all of it takes (KINDS in codegen/kernels/faceoutputs.py).
struct FaceWrites {
  static constexpr std::size_t Derivatives = 0;
  static constexpr std::size_t Substeps = 1;
  static constexpr std::size_t Copy = 2;
  static constexpr std::size_t Sum = 3;
  static constexpr std::size_t Displacement = 4;
  static constexpr std::size_t KindCount = 5;

  /// By whether the step starts the buffers anew, in which a neighbor with a larger time step finds
  /// the sum over its own; the face; and the kind.
  std::array<std::array<std::array<bool, KindCount>, Cell::NumFaces>, 2> flags{};

  /// Where the kernel finds a flag, from the first one on.
  static constexpr std::size_t offset(bool resetBuffers, std::size_t face, std::size_t kind) {
    return ((resetBuffers ? Cell::NumFaces : 0) + face) * KindCount + kind;
  }

  /// Whether the cell writes nothing but its traces.
  [[nodiscard]] bool none() const { return flags == decltype(flags){}; }
};
static_assert(sizeof(FaceWrites) == FaceWrites::offset(true, Cell::NumFaces, 0) * sizeof(bool));

/// The batches of a layer for what its cells write on their faces (FaceOutputs).
template <typename Cfg>
class FaceOutputBatches {
  public:
  using real = Real<Cfg>;

  /// Up to how many cells a layer takes the kernel for all outputs, if its faces need more than the
  /// traces. On an NVIDIA B200, a layer of a thousand cells then spends 5 to 9 us on its outputs in
  /// the place of 10 to 19 us; from some ten thousand cells on, the kernels apart are as fast, or
  /// faster (orders 3 to 6, in single precision).
  static constexpr std::size_t MostMergedCells = 16384;

  /// For cells with the given time integrals and time derivatives, or what a predictor without them
  /// has in their place.
  FaceOutputBatches(const std::vector<real*>& integrals, const std::vector<real*>& derivatives)
      : integrals_(integrals), derivatives_(derivatives),
        traces_(Cell::NumFaces * integrals.size()), buffers_(traces_.size()),
        displacements_(traces_.size()), writes_(integrals.size()) {}

  /// What the cell `cell` writes on its face `face`: the trace of its time integral at `trace`; at
  /// `buffer` what `type` names, if a neighbor or a fault reads something there; and by how much
  /// the step moves the face at `displacement`, unless that is null. A step integral that is read
  /// from where the trace is needs no buffer.
  void set(std::size_t cell,
           std::size_t face,
           real* trace,
           std::optional<BufferType> type,
           real* buffer,
           real* displacement) {
    const auto index = face * integrals_.size() + cell;
    traces_[index] = trace;
    auto& [adds, starts] = writes_[cell].flags;
    if (type.has_value() && buffer != trace) {
      buffers_[index] = buffer;
      switch (*type) {
      case BufferType::StepIntegrals:
        adds[face][FaceWrites::Copy] = starts[face][FaceWrites::Copy] = true;
        break;
      case BufferType::Derivatives:
        adds[face][FaceWrites::Derivatives] = starts[face][FaceWrites::Derivatives] = true;
        break;
      case BufferType::AccumulatedIntegrals:
        adds[face][FaceWrites::Sum] = starts[face][FaceWrites::Copy] = true;
        break;
      case BufferType::SubstepIntegrals:
        adds[face][FaceWrites::Substeps] = starts[face][FaceWrites::Substeps] = true;
        break;
      }
    }
    if (displacement != nullptr) {
      displacements_[index] = displacement;
      adds[face][FaceWrites::Displacement] = starts[face][FaceWrites::Displacement] = true;
    }
  }

  /// Whether the layer gains by the kernel for all outputs. That one finds the derivatives by the
  /// number of the cell, so all cells have to have them, one after the other.
  [[nodiscard]] bool merges() const {
    return MergesFaceOutputs<Cfg> && writes_.size() <= MostMergedCells &&
           std::any_of(
               writes_.begin(), writes_.end(), [](const auto& ofCell) { return !ofCell.none(); }) &&
           recording::commonDistance(derivatives_) != 0;
  }

  /// Puts the batches into `table`: one for the kernel of all outputs, if `merged`, and else one
  /// for each of the kernels.
  void record(recording::ConditionalTable& table, bool merged) const {
    using namespace seissol::recording;
    assert(!merged || MergesFaceOutputs<Cfg>);
    if (merged) {
      auto& entry =
          add(table, ConditionalKey(KernelNames::FaceTrace || KernelNames::FaceDisplacements));
      entry.set(Id::Idofs, integrals_);
      entry.set(Id::Derivatives, derivatives_);
      entry.set(Id::FaceTrace, traces_);
      entry.set(Id::FaceBuffer, buffers_);
      entry.set(Id::FaceDisplacement, displacements_);
      entry.set(Id::FaceWrites, writes_);
      return;
    }

    auto& entry = add(table, ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::None));
    entry.set(Id::Idofs, integrals_);
    entry.set(Id::FaceTrace, traces_);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      recordFaces(table,
                  ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithDerivatives, face),
                  FaceWrites::Derivatives,
                  face,
                  face + 1);
      recordFaces(table,
                  ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithSubsteps, face),
                  FaceWrites::Substeps,
                  face,
                  face + 1);
    }
    recordFaces(table,
                ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithLtsBuffers),
                FaceWrites::Sum);
    recordFaces(table,
                ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithGtsBuffers),
                FaceWrites::Copy);
    recordFaces(table, ConditionalKey(*KernelNames::FaceDisplacements), FaceWrites::Displacement);
  }

  private:
  using Id = recording::inner_keys::Wp::Id;

  static recording::BatchTable& add(recording::ConditionalTable& table,
                                    const recording::ConditionalKey& key) {
    assert(!table.contains(key));
    return table[key];
  }

  /// The batch `key` of the faces from `first` up to `last` whose cell writes `kind` there, in a
  /// step that adds to its buffers; none, if there is no such face.
  void recordFaces(recording::ConditionalTable& table,
                   const recording::ConditionalKey& key,
                   std::size_t kind,
                   std::size_t first = 0,
                   std::size_t last = Cell::NumFaces) const {
    const bool ofDerivatives = kind == FaceWrites::Derivatives || kind == FaceWrites::Substeps;
    const bool moves = kind == FaceWrites::Displacement;
    std::vector<real*> from;
    std::vector<real*> to;
    for (std::size_t cell = 0; cell < writes_.size(); ++cell) {
      for (std::size_t face = first; face < last; ++face) {
        if (writes_[cell].flags[0][face][kind]) {
          const auto index = face * writes_.size() + cell;
          from.push_back(ofDerivatives ? derivatives_[cell] : traces_[index]);
          to.push_back(moves ? displacements_[index] : buffers_[index]);
        }
      }
    }
    if (!to.empty()) {
      auto& entry = add(table, key);
      if (ofDerivatives) {
        entry.set(Id::Derivatives, from);
      } else {
        entry.set(Id::FaceTrace, from);
      }
      if (moves) {
        entry.set(Id::FaceDisplacement, to);
      } else {
        entry.set(Id::FaceBuffer, to);
      }
    }
  }

  // per cell
  std::vector<real*> integrals_;
  std::vector<real*> derivatives_;
  // per face, those of all cells one face after the other, as the kernels for four faces take them;
  // null where there is nothing
  std::vector<real*> traces_;
  std::vector<real*> buffers_;
  std::vector<real*> displacements_;
  std::vector<FaceWrites> writes_;
};

#ifdef ACL_DEVICE
/// What the cells of a layer leave on their faces after their predictor, on the device: the traces
/// of the time integral on all of them, for their own correctors and those of the neighbors at the
/// same step (LTS::FaceTraces); what else a neighbor or a fault needs (LTS::FaceBuffers, see
/// BufferType); and by how much the step moves the surface (LTS::FaceDisplacements).
///
/// Each of these has a kernel of its own, which runs over the faces that need it. In a layer with
/// few cells, though, the launch of a kernel takes longer than its work. Where the generator has
/// one for all of it, such a layer takes that one: it runs over all of its cells, which have flags
/// for what their faces need (FaceWrites). FaceOutputBatches has the choice.
template <typename Cfg>
class FaceOutputs {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const GlobalData<Cfg>& global) {
    traces_.bindGlobals(global);
    derivatives_.bindGlobals(global);
    substeps_.bindGlobals(global);
    displacements_.bindGlobals(global);
    if constexpr (MergesFaceOutputs<Cfg>) {
      all_.bindGlobals(global);
    }
  }

  /// Writes the outputs whose batches `table` has (FaceOutputBatches::record). `resetBuffers` says
  /// whether the step is the first one of those that a neighbor with a larger time step takes at
  /// once, and `substeps` are the steps of the neighbors with a smaller one within this one.
  void writeBatched(recording::ConditionalTable& table,
                    bool resetBuffers,
                    const Substeps<Cfg>& substeps,
                    parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    if constexpr (MergesFaceOutputs<Cfg>) {
      const ConditionalKey key(KernelNames::FaceTrace || KernelNames::FaceDisplacements);
      if (table.contains(key)) {
        writeAll(table[key], resetBuffers, substeps, runtime);
        return;
      }
    }
    writeFaceTracesBatched<Cfg>(traces_, table, runtime);
    writeDerivatives(table, runtime);
    writeSubsteps(table, substeps, runtime);
    writeDisplacements(table, runtime);
    writeBuffers(table, resetBuffers, runtime);
  }

  private:
  using Id = recording::inner_keys::Wp::Id;

  /// Hands a kernel the time derivatives of the cells of a batch, or what a predictor without them
  /// has in their place.
  template <typename KernelT, typename DataT>
  static void bindDerivatives(KernelT& krnl, const DataT& derivatives) {
    if constexpr (requires { krnl.spaceTimePredictor; }) {
      SEISSOL_BIND_BATCH(krnl, spaceTimePredictor, derivatives, 0);
    } else {
      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
        SEISSOL_BIND_BATCH(
            krnl, dQ, derivatives, yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i), i);
      }
    }
  }

  static_assert(yateto::numFamilyMembers<tensor::faceSubsteps<Cfg>>() == MaxSubsteps);

  /// Hands a kernel that writes the integrals over the steps `substeps` of a neighbor what these
  /// take. `bind(i, offset)` has to hand it where its output `i` goes, `offset` reals behind the
  /// start of the buffer of a face. The kernel has MaxSubsteps outputs: those that the neighbor
  /// has no step for write the integral over the last one again.
  template <typename KernelT, typename BindT>
  static void bindSubsteps(KernelT& krnl, const Substeps<Cfg>& substeps, const BindT& bind) {
    for (std::size_t i = 0; i < MaxSubsteps; ++i) {
      const auto substep = std::min(i, std::max<std::size_t>(substeps.count, 1) - 1);
      const auto& powers = substeps.coeffs[substep].state;
      for (std::size_t k = 0; k < powers.size(); ++k) {
        krnl.substepPower(i, k) = powers[k];
      }
      bind(i, substep * SolverOf<Cfg>::FaceTraceSize);
    }
  }

  /// All outputs in one kernel.
  template <typename EntryT>
  void writeAll(EntryT& entry,
                bool resetBuffers,
                const Substeps<Cfg>& substeps,
                parallel::runtime::StreamRuntime& runtime) const {
    auto krnl = all_;
    const auto cells = entry.template get<real*>(Id::Idofs)->getSize();
    krnl.numElements = cells;
    SEISSOL_BIND_BATCH(krnl, I, entry.template get<real*>(Id::Idofs)->getBatchData(), 0);
    bindDerivatives(krnl, entry.template get<real*>(Id::Derivatives)->getBatchData());

    const auto ofFace = [&](auto id, std::size_t face) {
      return internal::ofFace(entry.template get<real*>(id)->getDeviceDataPtr(), face, cells);
    };
    // (as many flags as FaceWrites::flags has, one after the other)
    const auto* writes = reinterpret_cast<const bool*>(
        entry.template get<FaceWrites>(Id::FaceWrites)->getDeviceDataPtr());
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      krnl.faceTraces(face) = ofFace(Id::FaceTrace, face);
      krnl.faceBuffers(face) = ofFace(Id::FaceBuffer, face);
      krnl.faceDisplacements(face) = ofFace(Id::FaceDisplacement, face);
      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
        krnl.faceBufferDerivatives(face, i) = ofFace(Id::FaceBuffer, face);
        krnl.extraOffset_faceBufferDerivatives(face, i) =
            yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(1, i);
      }
      bindSubsteps(krnl, substeps, [&](std::size_t i, std::size_t offset) {
        krnl.faceBufferSubsteps(face, i) = ofFace(Id::FaceBuffer, face);
        krnl.extraOffset_faceBufferSubsteps(face, i) = offset;
      });
      for (std::size_t kind = 0; kind < FaceWrites::KindCount; ++kind) {
        krnl.faceWrites(face, kind) = writes + FaceWrites::offset(resetBuffers, face, kind);
        krnl.stride_faceWrites(face, kind) = sizeof(FaceWrites) / sizeof(bool);
      }
    }

    auto tmpMem = runtime.memoryHandle<real>((decltype(krnl)::TmpMaxMemRequiredInBytes * cells) /
                                             sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  }

  /// The traces of the time derivatives, for a neighbor or a fault that evaluates them over an
  /// interval of its own.
  void writeDerivatives(recording::ConditionalTable& table,
                        parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    internal::runFaceBatches<Cfg>(
        derivatives_,
        *KernelNames::FaceTrace,
        *ComputationKind::WithDerivatives,
        Id::FaceBuffer,
        table,
        runtime,
        [](auto& krnl, auto& entry, std::size_t /*face*/) {
          bindDerivatives(krnl, entry.template get<real*>(Id::Derivatives)->getBatchData());
          bindFaceDerivativesBatched<Cfg>(
              krnl, entry.template get<real*>(Id::FaceBuffer)->getDeviceDataPtr());
        });
  }

  /// The traces of the time integral over each of the steps `substeps` that a neighbor takes within
  /// this one.
  void writeSubsteps(recording::ConditionalTable& table,
                     const Substeps<Cfg>& substeps,
                     parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    internal::runFaceBatches<Cfg>(
        substeps_,
        *KernelNames::FaceTrace,
        *ComputationKind::WithSubsteps,
        Id::FaceBuffer,
        table,
        runtime,
        [&](auto& krnl, auto& entry, std::size_t /*face*/) {
          assert(substeps.count > 0);
          bindDerivatives(krnl, entry.template get<real*>(Id::Derivatives)->getBatchData());
          bindSubsteps(krnl, substeps, [&](std::size_t i, std::size_t offset) {
            krnl.faceSubsteps(i) = entry.template get<real*>(Id::FaceBuffer)->getDeviceDataPtr();
            krnl.extraOffset_faceSubsteps(i) = offset;
          });
        });
  }

  /// By how much the step moves the faces of the surface.
  void writeDisplacements(recording::ConditionalTable& table,
                          parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    const ConditionalKey key(*KernelNames::FaceDisplacements);
    if (table.contains(key)) {
      auto& entry = table[key];
      // the kernel reads the integrated velocities as a slice of the traces of the time integral,
      // whose start the recorded pointers are
      auto krnl = displacements_;
      krnl.faceDisplacement = entry.template get<real*>(Id::FaceDisplacement)->getDeviceDataPtr();
      krnl.faceTrace =
          const_cast<const real**>(entry.template get<real*>(Id::FaceTrace)->getDeviceDataPtr());

      // Note: this kernel doesn't require tmp. memory
      krnl.numElements = entry.template get<real*>(Id::FaceDisplacement)->getSize();
      krnl.streamPtr = runtime.stream();
      krnl.execute();
    }
  }

  /// The traces of the time integral in the buffers of the faces: for a neighbor at the same step
  /// on another rank in the buffer of the face that crosses there, and accumulated over the steps
  /// that a neighbor takes at once.
  void writeBuffers(recording::ConditionalTable& table,
                    bool resetBuffers,
                    parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    auto& algorithms = ::device::DeviceInstance::instance().algorithms();
    const auto write = [&](ComputationKind kind, bool accumulate) {
      const ConditionalKey key(*KernelNames::FaceTrace, *kind);
      if (table.contains(key)) {
        auto& entry = table[key];
        const auto** traces =
            const_cast<const real**>(entry.template get<real*>(Id::FaceTrace)->getDeviceDataPtr());
        auto** buffers = entry.template get<real*>(Id::FaceBuffer)->getDeviceDataPtr();
        const auto count = entry.template get<real*>(Id::FaceBuffer)->getSize();
        if (accumulate) {
          algorithms.accumulateBatchedData(
              traces, buffers, SolverOf<Cfg>::FaceTraceSize, count, runtime.stream());
        } else {
          algorithms.streamBatchedData(
              traces, buffers, SolverOf<Cfg>::FaceTraceSize, count, runtime.stream());
        }
      }
    };
    write(ComputationKind::WithGtsBuffers, false);
    write(ComputationKind::WithLtsBuffers, !resetBuffers);
  }

  kernel::gpu_faceTraces<Cfg> traces_;
  kernel::gpu_faceDerivatives<Cfg> derivatives_;
  kernel::gpu_faceSubsteps<Cfg> substeps_;
  kernel::gpu_addVelocity<Cfg> displacements_;
  [[no_unique_address]] std::
      conditional_t<MergesFaceOutputs<Cfg>, kernel::gpu_faceOutputs<Cfg>, std::monostate> all_;
};

#endif // ACL_DEVICE

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_H_
