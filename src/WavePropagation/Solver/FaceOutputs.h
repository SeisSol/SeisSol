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
#include <cstdint>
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
/// generator has it where a kernel can find what a cell holds by the number of the cell, and ask a
/// bit of a number of the cell whether it has an output (FaceWrites).
#ifdef ACL_DEVICE
template <typename Cfg>
inline constexpr bool MergesFaceOutputs = !std::is_void_v<kernel::gpu_faceOutputs<Cfg>>;
#else
template <typename Cfg>
inline constexpr bool MergesFaceOutputs = false;
#endif

/// What a cell writes on its faces beside the traces of its time integral, as the bits of the
/// number that the kernel for all of it takes (KINDS in codegen/kernels/faceoutputs.py).
struct FaceWrites {
  static constexpr std::size_t Derivatives = 0;
  static constexpr std::size_t Substeps = 1;
  static constexpr std::size_t Copy = 2;
  static constexpr std::size_t Sum = 3;
  static constexpr std::size_t Displacement = 4;
  static constexpr std::size_t KindCount = 5;

  /// The bit for the kind `kind` on the face `face`.
  static constexpr std::uint32_t onFace(std::size_t face, std::size_t kind) {
    return std::uint32_t{1} << (face * KindCount + kind);
  }

  /// The number for a step that adds to the buffers in which a neighbor with a larger time step
  /// finds the sum over its own, and behind it the one for a step that starts them anew.
  std::array<std::uint32_t, 2> wanted{};

  /// Has the cell write what these bits say, in either step.
  void add(std::uint32_t bits) { addTo(bits, bits); }
  void addTo(std::uint32_t whenAdding, std::uint32_t whenStarting) {
    wanted[0] |= whenAdding;
    wanted[1] |= whenStarting;
  }

  /// Whether the cell writes `kind` on the face `face`, in a step that adds.
  [[nodiscard]] bool has(std::size_t face, std::size_t kind) const {
    return (wanted[0] & onFace(face, kind)) != 0;
  }

  /// Whether the cell writes nothing but its traces.
  [[nodiscard]] bool none() const { return wanted[0] == 0; }
};
static_assert(Cell::NumFaces * FaceWrites::KindCount < 32, "A number has a bit for everything.");
static_assert(sizeof(FaceWrites) == 2 * sizeof(int), "The kernels read the numbers as integers.");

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
    auto& writes = writes_[cell];
    if (type.has_value() && buffer != trace) {
      buffers_[index] = buffer;
      switch (*type) {
      case BufferType::StepIntegrals:
        writes.add(FaceWrites::onFace(face, FaceWrites::Copy));
        break;
      case BufferType::Derivatives:
        writes.add(FaceWrites::onFace(face, FaceWrites::Derivatives));
        break;
      case BufferType::AccumulatedIntegrals:
        writes.addTo(FaceWrites::onFace(face, FaceWrites::Sum),
                     FaceWrites::onFace(face, FaceWrites::Copy));
        break;
      case BufferType::SubstepIntegrals:
        writes.add(FaceWrites::onFace(face, FaceWrites::Substeps));
        break;
      }
    }
    if (displacement != nullptr) {
      displacements_[index] = displacement;
      writes.add(FaceWrites::onFace(face, FaceWrites::Displacement));
    }
  }

  /// Whether the layer gains by the kernel for all outputs. That one finds the derivatives by the
  /// number of the cell, so all cells have to have them, one after the other.
  [[nodiscard]] bool merges() const {
    return MergesFaceOutputs<Cfg> && writes_.size() <= MostMergedCells &&
           std::any_of(
               writes_.begin(), writes_.end(), [](const auto& writes) { return !writes.none(); }) &&
           recording::commonDistance(derivatives_) != 0;
  }

  /// Puts the batches into `table`: one for the kernel of all outputs, if `merged`, and else one
  /// for each of the kernels. The traces of the time integrals are left out for the cells for which
  /// `unread` says so, if there is anything in it.
  void record(recording::ConditionalTable& table,
              bool merged,
              const std::vector<bool>& unread = {}) const {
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

    std::vector<unsigned> cells;
    for (std::size_t cell = 0; cell < writes_.size(); ++cell) {
      if (unread.empty() || !unread[cell]) {
        cells.push_back(static_cast<unsigned>(cell));
      }
    }
    if (!cells.empty()) {
      std::vector<real*> traces;
      traces.reserve(Cell::NumFaces * cells.size());
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        for (const auto cell : cells) {
          traces.push_back(traces_[face * writes_.size() + cell]);
        }
      }
      auto& entry = add(table, ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::None));
      entry.set(Id::Idofs, integrals_);
      entry.set(Id::FaceTrace, traces);
      entry.set(inner_keys::Indices::Id::Cells, cells);
    }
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
        if (writes_[cell].has(face, kind)) {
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
/// BufferType); and by how much the step moves the surface (LTS::FaceDisplacements). And where the
/// correctors of a neighbor read integrals of the whole cell instead, those of them that the
/// predictor does not write (recording::IntegralExchange).
///
/// Each of these has a kernel of its own, which runs over the faces that need it. In a layer with
/// few cells, though, the launch of a kernel takes longer than its work. Where the generator has
/// one for all of it, such a layer takes that one, if all of its cells write out their time
/// derivatives (see SEISSOL_KEEP_DERIVATIVES): it runs over all of them, and a number of each says
/// what its faces need (FaceWrites). FaceOutputBatches has the choice.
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
    if constexpr (ReadsNeighborIntegrals<Cfg>) {
      substepIntegrals_.bindGlobals(global);
    }
  }

  /// Writes the outputs whose batches `table` has (FaceOutputBatches::record, and
  /// recording::LocalIntegrationRecorder for the integrals). `resetBuffers` says whether the step
  /// is the first one of those that a neighbor with a larger time step takes at once, and
  /// `substeps` are the steps of the neighbors with a smaller one within this one.
  void writeBatched(recording::ConditionalTable& table,
                    bool resetBuffers,
                    const Substeps<Cfg>& substeps,
                    parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    writeIntegrals(table, resetBuffers, substeps, runtime);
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

  /// Hands a kernel that writes the time integrals of the cells of the batch `entry` over the steps
  /// `substeps` of their neighbors what these take, and where they go.
  template <typename KernelT, typename EntryT>
  static void bindSubstepIntegrals(KernelT& krnl, EntryT& entry, const Substeps<Cfg>& substeps) {
    auto** integrals = entry.template get<real*>(Id::IntegralsForNeighbors)->getDeviceDataPtr();
    bindSubsteps(krnl, substeps, [&](std::size_t i, std::size_t substep) {
      krnl.substepIntegrals(i) = integrals;
      krnl.extraOffset_substepIntegrals(i) = substep * SolverOf<Cfg>::IntegralsSize;
    });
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

  /// The time integrals of whole cells for the correctors of their neighbors: over each of the
  /// steps `substeps`, for the cells whose predictor has written the derivatives; and summed up
  /// over the steps that a neighbor takes at once.
  void writeIntegrals(recording::ConditionalTable& table,
                      bool resetBuffers,
                      const Substeps<Cfg>& substeps,
                      parallel::runtime::StreamRuntime& runtime) const {
    using namespace seissol::recording;
    if constexpr (ReadsNeighborIntegrals<Cfg>) {
      const ConditionalKey substepsKey(*KernelNames::NeighborIntegrals,
                                       *ComputationKind::WithSubsteps);
      if (table.contains(substepsKey)) {
        assert(substeps.count > 0);
        auto& entry = table[substepsKey];
        auto krnl = substepIntegrals_;
        krnl.numElements = entry.template get<real*>(Id::Derivatives)->getSize();
        bindDerivatives(krnl, entry.template get<real*>(Id::Derivatives)->getBatchData());
        bindSubstepIntegrals(krnl, entry, substeps);
        auto tmpMem = runtime.memoryHandle<real>(
            (decltype(krnl)::TmpMaxMemRequiredInBytes * krnl.numElements) / sizeof(real));
        krnl.linearAllocator.initialize(tmpMem.get());
        krnl.streamPtr = runtime.stream();
        krnl.execute(substepsMember(substeps.count));
      }

      const ConditionalKey sumsKey(*KernelNames::NeighborIntegrals,
                                   *ComputationKind::WithLtsBuffers);
      if (table.contains(sumsKey)) {
        auto& entry = table[sumsKey];
        addTo(entry.template get<real*>(Id::Idofs),
              entry.template get<real*>(Id::IntegralsForNeighbors),
              SolverOf<Cfg>::IntegralsSize,
              !resetBuffers,
              runtime);
      }
    }
  }

  /// Copies `size` reals from each place of the one table to that in the other one, or adds them to
  /// what is there if it `accumulates`.
  template <typename TableT>
  static void addTo(TableT* from,
                    TableT* to,
                    std::size_t size,
                    bool accumulates,
                    parallel::runtime::StreamRuntime& runtime) {
    auto& algorithms = ::device::DeviceInstance::instance().algorithms();
    const auto** sources = const_cast<const real**>(from->getDeviceDataPtr());
    auto** targets = to->getDeviceDataPtr();
    if (accumulates) {
      algorithms.accumulateBatchedData(sources, targets, size, to->getSize(), runtime.stream());
    } else {
      algorithms.streamBatchedData(sources, targets, size, to->getSize(), runtime.stream());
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
    static_assert(
        faceDerivativeOffset<Cfg>(yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>()) <=
            SolverOf<Cfg>::FaceDerivativesSize,
        "A face has room for the traces of all derivatives.");
    krnl.wantedOutputs = reinterpret_cast<const int*>(
                             entry.template get<FaceWrites>(Id::FaceWrites)->getDeviceDataPtr()) +
                         (resetBuffers ? 1 : 0);
    krnl.stride_wantedOutputs = sizeof(FaceWrites) / sizeof(int);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      krnl.faceTraces(face) = ofFace(Id::FaceTrace, face);
      krnl.faceBuffers(face) = ofFace(Id::FaceBuffer, face);
      krnl.faceDisplacements(face) = ofFace(Id::FaceDisplacement, face);
      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
        krnl.faceBufferDerivatives(face, i) = ofFace(Id::FaceBuffer, face);
        krnl.extraOffset_faceBufferDerivatives(face, i) = faceDerivativeOffset<Cfg>(i);
      }
      bindSubsteps(krnl, substeps, [&](std::size_t i, std::size_t substep) {
        krnl.faceBufferSubsteps(face, i) = ofFace(Id::FaceBuffer, face);
        krnl.extraOffset_faceBufferSubsteps(face, i) = substep * SolverOf<Cfg>::FaceTraceSize;
      });
    }

    auto tmpMem = runtime.memoryHandle<real>((decltype(krnl)::TmpMaxMemRequiredInBytes * cells) /
                                             sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute(substepsMember(substeps.count));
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
          bindSubsteps(krnl, substeps, [&](std::size_t i, std::size_t substep) {
            krnl.faceSubsteps(i) = entry.template get<real*>(Id::FaceBuffer)->getDeviceDataPtr();
            krnl.extraOffset_faceSubsteps(i) = substep * SolverOf<Cfg>::FaceTraceSize;
          });
        },
        substepsMember(substeps.count));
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
    const auto write = [&](ComputationKind kind, bool accumulates) {
      const ConditionalKey key(*KernelNames::FaceTrace, *kind);
      if (table.contains(key)) {
        auto& entry = table[key];
        addTo(entry.template get<real*>(Id::FaceTrace),
              entry.template get<real*>(Id::FaceBuffer),
              SolverOf<Cfg>::FaceTraceSize,
              accumulates,
              runtime);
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
  [[no_unique_address]] std::conditional_t<ReadsNeighborIntegrals<Cfg>,
                                           kernel::gpu_substepIntegrals<Cfg>,
                                           std::monostate> substepIntegrals_;
};

#endif // ACL_DEVICE

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_H_
