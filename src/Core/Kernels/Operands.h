// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_KERNELS_OPERANDS_H_
#define SEISSOL_SRC_CORE_KERNELS_OPERANDS_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/OperandOf.h" // IWYU pragma: export
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <tuple>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Parallel/Runtime/Stream.h"

#include <Device/device.h>
#endif

/**
 * Hands the generated kernels their operands.
 *
 * Which tensors a kernel asks its caller for depends on the medium, the order, and on how a cell
 * carries its medium. So a kernel names them itself (`visitOperands`, see yateto::KernelOperand),
 * and bindOperands looks for each of them in the sources it is given:
 *
 *   kernels::bindOperands<Cfg>(krnl,
 *                              kernels::heldBy(data.template get<LTS::LocalIntegration>()),
 *                              kernels::operand<tensor::Q>(update),
 *                              kernels::operand<tensor::I>(timeIntegrated));
 *
 * A record of a storage says itself where it holds an operand (heldBy, see OperandOf); a single
 * operand gets its place from the caller (operand). On a device, a kernel runs for a batch of
 * cells, and a place is a variable of the batch, which the recorders fill:
 *
 *   kernels::bindOperandsBatched<Cfg>(
 *       krnl,
 *       batch,
 *       kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData),
 *       kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
 *       kernels::operand<tensor::I>(inner_keys::Wp::Id::Idofs));
 *
 * An operand that no source has does not compile. What the kernel does not ask for is not looked
 * at, so the sources can name what the kernels of all configurations take together. If several
 * sources have an operand, the first one hands it over. The constants of a kernel are none of its
 * operands here: they come from bindGlobals.
 */
namespace seissol::kernels {

/// Where a kernel on a device finds an operand: what the cells of a batch have in `data`, from the
/// entry `offset` on.
template <typename DataT>
struct BatchPlace {
  recording::BatchData<DataT> data;
  std::size_t offset{0};
};

/// A variable of a batch with one entry per face and cell, those of all cells for the first face
/// first (see recording::LocalIntegrationRecorder); the first index of an operand is the face.
template <typename Tag>
struct PerFace {};

template <typename Tag>
constexpr PerFace<Tag> perFace(recording::BatchVariable<Tag> /*variable*/) {
  return {};
}

namespace operands {

/// whether a type is a PerFace
template <typename T>
struct IsPerFace : std::false_type {};
template <typename Tag>
struct IsPerFace<PerFace<Tag>> : std::true_type {};

/// Where the member `index` of a family of tensors starts whose members lie one after the other,
/// in entries.
template <typename TensorT>
constexpr std::size_t offsetInFamily() {
  return 0;
}
template <typename TensorT>
constexpr std::size_t offsetInFamily(std::size_t index) {
  return yateto::computeFamilySize<TensorT>(1, index);
}

/// The member `index` of an array, a pointer to its entries, or a container of them.
template <typename ValueT>
decltype(auto) memberOf(const ValueT& values, std::size_t index) {
  return values[index];
}
template <typename ValueT>
decltype(auto) memberOf(const ValueT& values, std::size_t first, std::size_t second) {
  return values[first][second];
}

/// An array that stands for a tensor is as long as this one at least. (Of a pointer, this cannot
/// be told.)
template <typename TensorT, typename PlaceT, typename... IndexT>
void checkLength([[maybe_unused]] IndexT... index) {
  if constexpr (std::is_array_v<std::remove_reference_t<PlaceT>>) {
    assert(std::extent_v<std::remove_reference_t<PlaceT>> >= TensorT::size(index...) &&
           "what is handed to a kernel is shorter than the tensor it stands for");
  }
}

/// What the variable `variable` of a batch holds of each of its cells.
template <typename Cfg, typename Tag>
BatchPlace<Real<Cfg>> placeOf(recording::BatchTable* batch,
                              recording::BatchVariable<Tag> variable) {
  auto* entries = batch == nullptr ? nullptr : batch->get<Real<Cfg>*>(variable);
  if (entries == nullptr) {
    logError() << "A kernel asks for a variable of the cells of a batch which has not been "
                  "recorded for it.";
  }
  return {entries->getBatchData(), 0};
}
template <typename Cfg, typename DataT>
BatchPlace<DataT> placeOf(recording::BatchTable* /*batch*/, const BatchPlace<DataT>& place) {
  return place;
}
template <typename Cfg, typename DataT>
BatchPlace<DataT> placeOf(recording::BatchTable* /*batch*/,
                          const recording::BatchData<DataT>& data) {
  return {data, 0};
}
/// a table with a pointer for every cell
template <typename Cfg, typename DataT>
BatchPlace<DataT> placeOf(recording::BatchTable* /*batch*/, DataT** table) {
  return {recording::BatchData<DataT>{.table = table}, 0};
}

/// The operands `TensorT` alone, whose place or value their caller names (see operand).
template <typename ValueT, template <typename> class... TensorT>
struct Named {
  ValueT value;

  template <typename Cfg, typename OperandT, typename... IndexT>
  static constexpr bool has() {
    return (std::is_same_v<typename OperandT::Tensor, TensorT<Cfg>> || ...);
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] decltype(auto) onHost(OperandT /*operand*/, IndexT... index) const {
    if constexpr (std::is_invocable_v<const ValueT&, IndexT...>) {
      return value(index...);
    } else if constexpr (sizeof...(IndexT) == 0) {
      return value;
    } else if constexpr (OperandT::Use != yateto::Access::Value && std::is_pointer_v<ValueT> &&
                         std::is_arithmetic_v<std::remove_pointer_t<ValueT>>) {
      return value + offsetInFamily<typename OperandT::Tensor>(index...);
    } else {
      return memberOf(value, index...);
    }
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] auto
      inBatch(recording::BatchTable* batch, OperandT /*operand*/, IndexT... index) const {
    if constexpr (std::is_invocable_v<const ValueT&, IndexT...>) {
      return placeOf<Cfg>(batch, value(index...));
    } else if constexpr (IsPerFace<ValueT>::value) {
      return ofFace<Cfg>(batch, value, index...);
    } else {
      auto place = placeOf<Cfg>(batch, value);
      place.offset += offsetInFamily<typename OperandT::Tensor>(index...);
      return place;
    }
  }

  private:
  template <typename Cfg, typename Tag>
  static auto
      ofFace(recording::BatchTable* batch, PerFace<Tag> /*variable*/, std::size_t face = 0) {
    auto place = placeOf<Cfg>(batch, recording::BatchVariable<Tag>{});
    const auto cells = place.data.size / Cell::NumFaces;
    // (the entries of a face need not lie as those of the next one do)
    using DataT = std::remove_reference_t<decltype(*place.data.array)>;
    place.data =
        recording::BatchData<DataT>{.table = place.data.table + face * cells, .size = cells};
    return place;
  }
};

/// The operands that a record of a storage holds, on the host.
template <typename RecordT, std::size_t Given>
struct HeldByRecord {
  const RecordT& record;
  std::array<std::size_t, Given> given;

  template <typename Cfg, typename OperandT, typename... IndexT>
  static constexpr bool has() {
    return hasWith<OperandT, IndexT...>(std::make_index_sequence<Given>());
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] decltype(auto) onHost(OperandT operand, IndexT... index) const {
    return at(record, given, operand, std::make_index_sequence<Given>(), index...);
  }

  template <typename OperandT, std::size_t... I, typename... IndexT>
  static decltype(auto) at(const RecordT& record,
                           const std::array<std::size_t, Given>& given,
                           OperandT operand,
                           std::index_sequence<I...> /*given*/,
                           IndexT... index) {
    return record.at(operand, std::get<I>(given)..., index...);
  }

  private:
  template <typename OperandT, typename... IndexT, std::size_t... I>
  static constexpr bool hasWith(std::index_sequence<I...> /*given*/) {
    return requires(const RecordT& held,
                    const std::array<std::size_t, Given>& before,
                    IndexT... index) { held.at(OperandT{}, std::get<I>(before)..., index...); };
  }
};

/// The same for the records of a batch of cells, which a variable of the batch points to.
template <typename RecordT, typename VariableT, std::size_t Given>
struct HeldInBatch {
  using Record = HeldByRecord<RecordT, Given>;
  VariableT variable;
  std::array<std::size_t, Given> given;

  template <typename Cfg, typename OperandT, typename... IndexT>
  static constexpr bool has() {
    return Record::template has<Cfg, OperandT, IndexT...>();
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] auto
      inBatch(recording::BatchTable* batch, OperandT operand, IndexT... index) const {
    auto place = placeOf<Cfg>(batch, variable);
    if (place.data.first == nullptr) {
      // a batch without cells
      return place;
    }
    // where the first record has the operand: an address on the device, which nothing here reads
    const auto& record = *reinterpret_cast<const RecordT*>(place.data.first);
    decltype(auto) held =
        Record::at(record, given, operand, std::make_index_sequence<Given>(), index...);
    checkLength<typename OperandT::Tensor, decltype(held)>(index...);
    const Real<Cfg>* start = held;
    place.offset += static_cast<std::size_t>(start - place.data.first);
    return place;
  }
};

/// The operands that lie as `LayoutT` says from `place` on, on the host or in the cells of a batch.
template <typename LayoutT, typename ValueT, std::size_t Given>
struct LaidOut {
  ValueT value;
  std::array<std::size_t, Given> given;

  template <typename Cfg, typename OperandT, typename... IndexT>
  static constexpr bool has() {
    return hasWith<OperandT, IndexT...>(std::make_index_sequence<Given>());
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] auto onHost(OperandT operand, IndexT... index) const {
    return value + offsetOf(operand, std::make_index_sequence<Given>(), index...);
  }

  template <typename Cfg, typename OperandT, typename... IndexT>
  [[nodiscard]] auto
      inBatch(recording::BatchTable* batch, OperandT operand, IndexT... index) const {
    auto place = placeOf<Cfg>(batch, value);
    place.offset += offsetOf(operand, std::make_index_sequence<Given>(), index...);
    return place;
  }

  private:
  template <typename OperandT, std::size_t... I, typename... IndexT>
  [[nodiscard]] std::size_t
      offsetOf(OperandT operand, std::index_sequence<I...> /*given*/, IndexT... index) const {
    return LayoutT::offsetOf(operand, std::get<I>(given)..., index...);
  }

  template <typename OperandT, typename... IndexT, std::size_t... I>
  static constexpr bool hasWith(std::index_sequence<I...> /*given*/) {
    return requires(const std::array<std::size_t, Given>& before, IndexT... index) {
      LayoutT::offsetOf(OperandT{}, std::get<I>(before)..., index...);
    };
  }
};

/// The position of the first of the sources that has an operand; their number if none does.
template <typename Cfg, typename OperandT, typename... IndexT>
struct SourceOf {
  template <typename... SourceT>
  static constexpr std::size_t among() {
    std::size_t position = 0;
    static_cast<void>(
        ((SourceT::template has<Cfg, OperandT, IndexT...>() || (++position, false)) || ...));
    return position;
  }
};

/// The type of an index as the sources take it, whatever the kernel names it with. (Not an alias:
/// one that does not use its argument loses the pack in the host code that nvcc writes.)
template <typename T>
struct IndexOf {
  using Type = std::size_t;
};

/// What a kernel shows its operands to (`visitOperands`): takes each from the first source that has
/// it.
template <typename Cfg, typename... SourceT>
class Binder {
  public:
  explicit Binder(recording::BatchTable* batch, const SourceT&... sources)
      : batch_(batch), sources_(sources...) {}

  /// An operand of a kernel of the host, or a scalar of any kernel.
  template <typename TensorT, yateto::Access Use, typename MemberT, typename... IndexT>
  void operator()(yateto::KernelOperand<TensorT, Use> operand, MemberT& member, IndexT... index) {
    using Operand = yateto::KernelOperand<TensorT, Use>;
    constexpr auto Source =
        SourceOf<Cfg, Operand, typename IndexOf<IndexT>::Type...>::template among<SourceT...>();
    static_assert(Source < sizeof...(SourceT), "no source hands the kernel this operand");
    if constexpr (Source < sizeof...(SourceT)) {
      const auto& source = std::get<Source>(sources_);
      if constexpr (Use == yateto::Access::Value) {
        member = static_cast<MemberT>(
            source.template onHost<Cfg>(operand, static_cast<std::size_t>(index)...));
      } else {
        decltype(auto) place =
            source.template onHost<Cfg>(operand, static_cast<std::size_t>(index)...);
        checkLength<TensorT, decltype(place)>(index...);
        member = place;
      }
    }
  }

  /// An operand of a kernel of the device.
  template <typename TensorT, yateto::Access Use, typename PointerT, typename... IndexT>
  void operator()(yateto::KernelOperand<TensorT, Use> operand,
                  yateto::BatchMember<PointerT> member,
                  IndexT... index) {
    using Operand = yateto::KernelOperand<TensorT, Use>;
    constexpr auto Source =
        SourceOf<Cfg, Operand, typename IndexOf<IndexT>::Type...>::template among<SourceT...>();
    static_assert(Source < sizeof...(SourceT), "no source hands the kernel this operand");
    if constexpr (Source < sizeof...(SourceT)) {
      put<Use>(std::get<Source>(sources_).template inBatch<Cfg>(
                   batch_, operand, static_cast<std::size_t>(index)...),
               member);
    }
  }

  /// How many cells the operands have been recorded for; 0 if they come from elsewhere.
  [[nodiscard]] std::size_t cells() const { return cells_; }

  private:
  template <yateto::Access Use, typename DataT, typename PointerT>
  void put(const BatchPlace<DataT>& place, yateto::BatchMember<PointerT>& member) {
    static_assert(Use != yateto::Access::Write || !std::is_const_v<DataT>,
                  "a kernel writes what it may only read");
    if constexpr (std::is_pointer_v<std::remove_pointer_t<PointerT>>) {
      member.data = const_cast<PointerT>(place.data.table);
      member.extraOffset = static_cast<int>(place.offset);
    } else {
      // where the generator addresses what the cells of a layer hold by the number of the cell (see
      // codegen/kernels/addressing.py)
      assert(member.stride != nullptr);
      member.data = place.data.requireArray() + place.offset;
      *member.stride = place.data.distance;
    }
    if (place.data.size > 0) {
      assert((cells_ == 0 || cells_ == place.data.size) &&
             "the operands of a kernel have been recorded for different batches");
      cells_ = place.data.size;
    }
  }

  recording::BatchTable* batch_;
  std::tuple<const SourceT&...> sources_;
  std::size_t cells_{0};
};

} // namespace operands

/**
 * The operand `TensorT`, e.g. tensor::Q, at `value`: a pointer or an array; for a batch, a variable
 * of it, or a table of pointers; for a scalar, its value. The members of a family lie one after the
 * other behind a pointer (or in the variable), are the entries of an array of them, or what a
 * function makes of their index. Several tensors can share the place, where it depends on the
 * configuration which of them its kernel asks for.
 */
template <template <typename> class... TensorT, typename ValueT>
operands::Named<std::decay_t<ValueT>, TensorT...> operand(ValueT&& value) {
  return {std::forward<ValueT>(value)};
}

/// The operands that the record `record` of a storage holds (see OperandOf), for the indices
/// `given` that it asks for before the one of the operand, e.g. a face.
template <typename RecordT, typename... GivenT>
operands::HeldByRecord<RecordT, sizeof...(GivenT)> heldBy(const RecordT& record, GivenT... given) {
  return {record, {static_cast<std::size_t>(given)...}};
}

/// The same for the records `RecordT` of a batch, which the variable `variable` points to, or a
/// table of pointers.
template <typename RecordT, typename Tag, typename... GivenT>
operands::HeldInBatch<RecordT, recording::BatchVariable<Tag>, sizeof...(GivenT)>
    heldBy(recording::BatchVariable<Tag> variable, GivenT... given) {
  return {variable, {static_cast<std::size_t>(given)...}};
}

/// The operands that lie as `LayoutT` says (`LayoutT::offsetOf`, in entries, with the arguments of
/// `at`), from `value` on: a pointer, or a variable of a batch.
template <typename LayoutT, typename ValueT, typename... GivenT>
operands::LaidOut<LayoutT, ValueT, sizeof...(GivenT)> laidOutAs(ValueT value, GivenT... given) {
  return {value, {static_cast<std::size_t>(given)...}};
}

/// What the variable `variable` holds of the cells of the batch `batch`, from the entry `offset`
/// on: for an operand whose members do not all lie in one variable.
template <typename Cfg, typename Tag>
BatchPlace<Real<Cfg>> placeIn(recording::BatchTable& batch,
                              recording::BatchVariable<Tag> variable,
                              std::size_t offset = 0) {
  auto place = operands::placeOf<Cfg>(&batch, variable);
  place.offset = offset;
  return place;
}

/// Hands the kernel `krnl` of the configuration `Cfg` its operands from `sources`: on the host, or
/// for a batch whose tables the caller has at hand (and whose size it states itself).
template <typename Cfg, typename KernelT, typename... SourceT>
void bindOperands(KernelT& krnl, const SourceT&... sources) {
  operands::Binder<Cfg, SourceT...> binder(nullptr, sources...);
  krnl.visitOperands(binder);
}

/// Hands the kernel `krnl` for a device its operands for the batch `batch`, and the number of the
/// cells of it.
template <typename Cfg, typename KernelT, typename... SourceT>
void bindOperandsBatched(KernelT& krnl, recording::BatchTable& batch, const SourceT&... sources) {
  operands::Binder<Cfg, SourceT...> binder(&batch, sources...);
  krnl.visitOperands(binder);
  krnl.numElements = binder.cells();
}

#ifdef ACL_DEVICE
/// Runs the kernel `krnl` for its batch on the stream `stream`, with the temporary memory it takes;
/// of a family of kernels, the member `index`.
template <typename Cfg, typename KernelT, typename... IndexT>
void runBatched(KernelT& krnl, void* stream, IndexT... index) {
  auto& api = device::DeviceInstance::instance().api();
  void* tmpMem = nullptr;
  if constexpr (KernelT::TmpMaxMemRequiredInBytes > 0) {
    tmpMem = api.allocMemAsync(KernelT::TmpMaxMemRequiredInBytes * krnl.numElements, stream);
  }
  krnl.linearAllocator.initialize(reinterpret_cast<Real<Cfg>*>(tmpMem));
  krnl.streamPtr = stream;
  krnl.execute(index...);
  if (tmpMem != nullptr) {
    api.freeMemAsync(tmpMem, stream);
  }
}

/// The same on the stream of `runtime`.
template <typename Cfg, typename KernelT, typename... IndexT>
void runBatched(KernelT& krnl, parallel::runtime::StreamRuntime& runtime, IndexT... index) {
  runBatched<Cfg>(krnl, runtime.stream(), index...);
}
#endif

} // namespace seissol::kernels

#endif // SEISSOL_SRC_CORE_KERNELS_OPERANDS_H_
