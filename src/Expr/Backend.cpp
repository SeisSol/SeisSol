// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Expr/Backend.h"

#include "Expr/Binding.h"
#include "Expr/Branches.h"
#include "Expr/Cost.h"
#include "Expr/Expand.h"
#include "Expr/Interp.h"
#include "Expr/Ir.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Expr/Rewrite.h"
#include "Expr/RtcCpu.h"
#include "Expr/RtcGpuDriver.h"
#include "Expr/SubnormalNumbers.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/GridFactory.h"
#include "Reader/Scripting/DataTable.h"
#include "utils/logger.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <queue>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace seissol::expr {

namespace {

using reader::datafield::Grid;
using reader::datafield::GridStore;
using reader::scripting::DataTable;
using reader::scripting::DataType;

// --- grid sampling seam -----------------------------------------------------

/// Interp.h's GridArrays over a GridStore: the array of each grid of a program (by GridId), read
/// where the instructions of a written-out lookup ask for it, which is where its window currently
/// lies.
class StoreArrays final : public GridArrays {
  public:
  /// `raise` and `values`: how what a check finds is reported (reportFailure(), and
  /// failedCheckMessage()).
  StoreArrays(const Program& program,
              std::vector<std::size_t> storeIds,
              GridStore& store,
              bool raise = false,
              PointValues values = {})
      : program_(&program), store_(&store), storeIds_(std::move(storeIds)), raise_(raise),
        values_(std::move(values)) {}

  [[nodiscard]] const reader::datafield::ArrayView& array(GridId grid) const override {
    const reader::datafield::ArrayView* view =
        store_->get(storeIds_.at(static_cast<std::size_t>(grid))).arrayView();
    if (view == nullptr) {
      logError() << "expr: the grid" << pathOf(grid) << "keeps no array to sample.";
    }
    return *view;
  }

  void report(GridId grid, CheckKind kind) const override {
    reportFailure(checkMessage(kind, pathOf(grid)), raise_);
  }

  void failed(std::int32_t check,
              std::size_t point,
              const std::vector<double>& inputs) const override {
    reportFailure(failedCheckMessage(*program_, check, point, inputs, values_), raise_);
  }

  private:
  [[nodiscard]] std::string pathOf(GridId grid) const {
    return program_->grids().at(static_cast<std::size_t>(grid)).label();
  }

  const Program* program_;
  GridStore* store_;
  std::vector<std::size_t> storeIds_; // GridId -> GridStore index
  bool raise_{false};
  PointValues values_;
};

/// The grids of other arrays, for a perturbed evaluation (Perturbation), which reports nothing: a
/// value it moves may lie beyond what a check allows where that of the program does not.
class QuietArrays final : public GridArrays {
  public:
  explicit QuietArrays(const GridArrays& arrays) : arrays_(&arrays) {}

  [[nodiscard]] const reader::datafield::ArrayView& array(GridId grid) const override {
    return arrays_->array(grid);
  }
  void report(GridId /*grid*/, CheckKind /*kind*/) const override {}
  void failed(std::int32_t /*check*/,
              std::size_t /*point*/,
              const std::vector<double>& /*inputs*/) const override {}

  private:
  const GridArrays* arrays_;
};

// --- table seam -------------------------------------------------------------

// Interp.h's TileIo over raw bases, for run(KernelArgs). The permutation and
// every stride still come from the Binding; only the bases move.
template <typename T>
class RawTileIo final : public TileIo<T> {
  public:
  RawTileIo(const Binding& binding, const KernelArgs& args) : binding_(&binding), args_(&args) {}

  void gather(std::size_t first, std::size_t count, T* dst) const override {
    binding_->gatherFrom(args_->inputs, args_->inputCount, first, count, dst);
  }

  void scatter(std::size_t first, std::size_t count, const T* src) override {
    binding_->scatterTo(args_->outputs, args_->outputCount, first, count, src);
  }

  [[nodiscard]] ContractOperands contraction(MatrixId matrix, BlockId block) const override {
    const auto m = static_cast<std::size_t>(matrix);
    const auto b = static_cast<std::size_t>(block);
    return binding_->contraction(
        matrix,
        block,
        m < args_->matrixCount && args_->matrices != nullptr ? args_->matrices[m] : nullptr,
        b < args_->blockCount && args_->blocks != nullptr ? args_->blocks[b] : nullptr);
  }

  [[nodiscard]] const std::size_t* points(std::size_t first) const override {
    return binding_->permutation().empty() ? nullptr : binding_->permutation().data() + first;
  }

  void gatherState(std::size_t first, std::size_t count, T* dst) const override {
    binding_->gatherState(args_->states, args_->stateCount, first, count, dst);
  }

  void scatterState(std::size_t first, std::size_t count, const T* src) override {
    binding_->scatterState(args_->states, args_->stateCount, first, count, src);
  }

  private:
  const Binding* binding_;
  const KernelArgs* args_;
};

// Interp.h's TileIo over a (Binding, DataTable) pair. Two lines, as Interp.h
// predicted: Binding already produces exactly the dst[channel * count + lane]
// layout the interpreter wants, and already resolves the permutation.
template <typename T>
class BoundTileIo final : public TileIo<T> {
  public:
  BoundTileIo(const Binding& binding, const DataTable& table)
      : binding_(&binding), table_(&table) {}

  void gather(std::size_t first, std::size_t count, T* dst) const override {
    binding_->gather(*table_, first, count, dst);
  }

  void scatter(std::size_t first, std::size_t count, const T* src) override {
    binding_->scatter(*table_, first, count, src);
  }

  [[nodiscard]] ContractOperands contraction(MatrixId matrix, BlockId block) const override {
    return binding_->contraction(matrix, block);
  }

  [[nodiscard]] const std::size_t* points(std::size_t first) const override {
    return binding_->permutation().empty() ? nullptr : binding_->permutation().data() + first;
  }

  void gatherState(std::size_t first, std::size_t count, T* dst) const override {
    binding_->gatherState(nullptr, 0, first, count, dst);
  }

  void scatterState(std::size_t first, std::size_t count, const T* src) override {
    binding_->scatterState(nullptr, 0, first, count, src);
  }

  private:
  const Binding* binding_;
  const DataTable* table_;
};

// --- interpreter kernel -----------------------------------------------------

std::vector<PointRange> toPointRanges(const Binding& binding) {
  std::vector<PointRange> ranges;
  ranges.reserve(binding.groupRanges().size());
  for (const auto& range : binding.groupRanges()) {
    ranges.push_back(PointRange{.begin = range.begin, .end = range.end});
  }
  return ranges;
}

template <typename T>
class InterpreterKernel final : public Kernel {
  public:
  InterpreterKernel(const Program& program,
                    Binding& binding,
                    LoweredProgram lowered,
                    std::unique_ptr<StoreArrays> grids,
                    const InterpreterOptions& options)
      : program_(program), binding_(&binding), lowered_(std::move(lowered)),
        grids_(std::move(grids)), options_(options),
        interpreter_(program_, lowered_, grids_.get(), options),
        partitions_(toPointRanges(binding)), needsPrecompute_(lowered_.hasPrecompute()) {}

  void precompute(const DataTable& table) override {
    if (!needsPrecompute_) {
      return;
    }
    const BoundTileIo<T> io(*binding_, table);
    interpreter_.precompute(io, binding_->numPoints(), persistent(), partitions_);
    precomputed_ = true;
  }

  void run(const KernelArgs& args) override {
    if (!binding_->hostAddressable()) {
      logError() << "expr: this program has a computed column, so it cannot be evaluated from raw "
                    "bases; call run(table) instead.";
      return;
    }
    guardPrecompute();
    RawTileIo<T> io(*binding_, args);
    // One range, exactly what was asked for. The group partitioning is NOT
    // applied here: the caller has already chosen the range, and re-imposing
    // partitions over it would evaluate points outside it.
    const std::vector<PointRange> range{
        PointRange{.begin = args.first, .end = args.first + args.count}};
    interpreter_.run(io, binding_->numPoints(), persistent(), range);
  }

  void run(const DataTable& table) override {
    guardPrecompute();
    BoundTileIo<T> io(*binding_, table);
    // the tiles of the partitions, spread over the threads where the call is not made by one
    std::vector<PointRange> tiles;
    const std::size_t numPoints = binding_->numPoints();
    for (const auto& range : partitions_.empty()
                                 ? std::vector<PointRange>{{.begin = 0, .end = numPoints}}
                                 : partitions_) {
      for (std::size_t first = range.begin; first < range.end; first += interpreter_.tileSize()) {
        tiles.push_back(PointRange{first, std::min(range.end, first + interpreter_.tileSize())});
      }
    }
    if (!spreadOverThreads(tiles.size())) {
      interpreter_.run(io, numPoints, persistent(), partitions_);
      return;
    }
#ifdef _OPENMP
    // one interpreter per thread, whose tiles are its own; what one throws leaves the region
    // after it, that of the first tile
    threads_.resize(static_cast<std::size_t>(omp_get_max_threads()));
    std::size_t failed = tiles.size();
    std::exception_ptr failure;
#pragma omp parallel
    {
      auto& mine = threads_[static_cast<std::size_t>(omp_get_thread_num())];
      if (mine == nullptr) {
        mine = std::make_unique<TileInterpreter<T>>(program_, lowered_, grids_.get(), options_);
      }
      std::vector<PointRange> one(1);
#pragma omp for schedule(static)
      for (std::size_t t = 0; t < tiles.size(); ++t) {
        one[0] = tiles[t];
        try {
          mine->run(io, numPoints, persistent(), one);
        } catch (...) {
#pragma omp critical(seissol_expr_interpreter_failure)
          if (t < failed) {
            failed = t;
            failure = std::current_exception();
          }
        }
      }
    }
    if (failure != nullptr) {
      std::rethrow_exception(failure);
    }
#endif
  }

  [[nodiscard]] BackendKind kind() const override { return BackendKind::Interpreter; }

  private:
  void guardPrecompute() const {
    if (needsPrecompute_ && !precomputed_) {
      // Not a warning: the hoisted slots would be read as whatever the
      // allocation zeroed them to, which is a plausible-looking wrong answer
      // rather than a crash.
      logError() << "expr: the kernel has a precompute stage that was never run; call "
                    "Kernel::precompute() from prepare().";
    }
  }

  T* persistent();

  /// kept for the interpreters of the threads, which read it as the first does
  Program program_;
  Binding* binding_;
  LoweredProgram lowered_;
  std::unique_ptr<StoreArrays> grids_;
  InterpreterOptions options_;
  TileInterpreter<T> interpreter_;
  std::vector<std::unique_ptr<TileInterpreter<T>>> threads_;
  std::vector<PointRange> partitions_;
  bool needsPrecompute_{false};
  bool precomputed_{false};
};

template <>
double* InterpreterKernel<double>::persistent() {
  return binding_->persistentF64();
}
template <>
float* InterpreterKernel<float>::persistent() {
  return binding_->persistentF32();
}

/// The grids of `store` at `ids` (by GridId) checked against how `program` samples them
/// (gridUses()): an array each, with the dimensions and the components its lookups have. A
/// written-out lookup reads the elements its offsets name, so a mismatch is an error before the
/// first sample, and the configuration's: the script and the file do not agree.
void checkGrids(const Program& program, GridStore& store, const std::vector<std::size_t>& ids) {
  const std::vector<GridUse> uses = gridUses(program);
  for (std::size_t grid = 0; grid < uses.size(); ++grid) {
    const GridUse& use = uses[grid];
    if (use.dimensions == 0) {
      continue;
    }
    const std::string& path = program.grids()[grid].path;
    const reader::datafield::ArrayView* view = store.get(ids.at(grid)).arrayView();
    if (view == nullptr) {
      logError() << "expr: the grid" << path << "keeps no array to sample.";
      continue;
    }
    if (static_cast<std::int32_t>(view->dimensions) != use.dimensions) {
      logError() << "expr: a lookup on the grid" << path << "passes" << use.dimensions
                 << "coordinates, but the grid has" << view->dimensions << "dimensions.";
    }
    if (use.components > static_cast<std::int32_t>(view->components)) {
      logError() << "expr: a lookup on the grid" << path << "requests component"
                 << use.components - 1 << "of" << view->components << ".";
    }
  }
}

/// The same options with the architecture dropped, for handing to a DIFFERENT
/// backend than the one `arch` was meant for. See the note on BackendOptions::arch.
BackendOptions forFallback(const BackendOptions& options) {
  BackendOptions fallback = options;
  fallback.arch.clear();
  return fallback;
}

std::unique_ptr<Kernel> makeInterpreter(const Program& program,
                                        Binding& binding,
                                        GridStore& grids,
                                        const std::vector<std::size_t>& ids,
                                        const BackendOptions& options) {
  // once, at its first use: the reference has to compute as IEEE 754 says
  static const bool Checked = [] {
    const std::string fault = interpreterFault();
    if (!fault.empty()) {
      logError() << "expr: the interpreter of the scripts is built with optimizations that change "
                    "values ("
                 << fault.c_str()
                 << "); cmake/ieee_math.cmake has the options that keep a compiler from them.";
    }
    return true;
  }();
  static_cast<void>(Checked);
  LoweredProgram lowered = lower(program, options.lowering);
  if (!options.quiet) {
    logInfo()
        << "expr: interpreter kernel --" << lowered.summary().c_str() << "--"
        << cost(program, lowered, program.computeType()).summary(program.computeType()).c_str();
  }

  binding.allocatePersistent(program, lowered.persistentSlotCount());
  // the arrays of the grids, and who receives what the checks find
  auto arrays =
      ids.empty() && program.checks().empty()
          ? nullptr
          : std::make_unique<StoreArrays>(program, ids, grids, options.raise, options.pointValues);

  InterpreterOptions interpreterOptions;
  interpreterOptions.tileSize = options.tileSize;

  // in the type the data moves in, which the instructions compute from in theirs
  std::unique_ptr<Kernel> kernel;
  if (lowered.dataType() == ComputeType::F32) {
    kernel = std::make_unique<InterpreterKernel<float>>(
        program, binding, std::move(lowered), std::move(arrays), interpreterOptions);
  } else {
    kernel = std::make_unique<InterpreterKernel<double>>(
        program, binding, std::move(lowered), std::move(arrays), interpreterOptions);
  }
  return kernel;
}

// --- the check of a compiled backend -----------------------------------------

/// What the check of the first call of a compiled backend does where it deviates from the
/// interpreter: SEISSOL_EXPR_CHECK=error (the default) stops the run, `warn` warns, `off` skips the
/// check.
enum class CheckPolicy : std::uint8_t { Off, Warn, Error };

CheckPolicy checkPolicy() {
  const char* env = std::getenv("SEISSOL_EXPR_CHECK");
  const std::string value = env != nullptr ? env : "";
  if (value == "off") {
    return CheckPolicy::Off;
  }
  if (value == "warn") {
    return CheckPolicy::Warn;
  }
  if (!value.empty() && value != "error") {
    logWarning() << "SEISSOL_EXPR_CHECK is" << value
                 << "; error, warn or off decide what a compiled kernel that deviates from the "
                    "interpreter at its first call does.";
  }
  return CheckPolicy::Error;
}

std::vector<std::size_t> spreadPoints(std::size_t first, std::size_t count) {
  constexpr std::size_t Sample = 64;
  std::vector<std::size_t> points;
  if (count <= Sample) {
    for (std::size_t i = 0; i < count; ++i) {
      points.push_back(first + i);
    }
    return points;
  }
  for (std::size_t k = 0; k < Sample; ++k) {
    points.push_back(first + k * (count - 1) / (Sample - 1));
  }
  return points;
}

/// Interp.h's TileIo over the points of a sample: the inputs each point reads, as the binding reads
/// them for the call (from its table or from the bases of its arguments), and the outputs, kept.
template <typename T>
class SampleTileIo final : public TileIo<T> {
  public:
  /// `states`, for a program with state: the states of the points of the call from `first` before
  /// it, [state][point - first], which the next states follow the outputs in `outputs`.
  SampleTileIo(const Binding& binding,
               const DataTable* table,
               const KernelArgs* args,
               const std::vector<std::size_t>& points,
               std::vector<double>& outputs,
               std::size_t outputCount,
               const std::vector<double>* states = nullptr,
               std::size_t first = 0,
               std::size_t count = 0)
      : binding_(&binding), table_(table), args_(args), points_(points), outputs_(&outputs),
        outputCount_(outputCount), inputs_(binding.inputs().size()), states_(states), first_(first),
        count_(count) {
    // the point each lane is, past the permutation, as a contraction reads it
    for (const std::size_t point : points) {
      permuted_.push_back(binding.permutation().empty() ? point : binding.permutation()[point]);
    }
  }

  void gather(std::size_t first, std::size_t count, T* dst) const override {
    for (std::size_t lane = 0; lane < count; ++lane) {
      const std::size_t point = points_[first + lane];
      if (table_ != nullptr) {
        binding_->gather(*table_, point, 1, inputs_.data());
      } else {
        binding_->gatherFrom(args_->inputs, args_->inputCount, point, 1, inputs_.data());
      }
      for (std::size_t i = 0; i < inputs_.size(); ++i) {
        dst[i * count + lane] = inputs_[i];
      }
    }
  }

  void scatter(std::size_t first, std::size_t count, const T* src) override {
    for (std::size_t o = 0; o < outputCount_; ++o) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        (*outputs_)[o * points_.size() + first + lane] = static_cast<double>(src[o * count + lane]);
      }
    }
  }

  [[nodiscard]] ContractOperands contraction(MatrixId matrix, BlockId block) const override {
    if (args_ == nullptr) {
      return binding_->contraction(matrix, block);
    }
    const auto m = static_cast<std::size_t>(matrix);
    const auto b = static_cast<std::size_t>(block);
    return binding_->contraction(
        matrix,
        block,
        m < args_->matrixCount && args_->matrices != nullptr ? args_->matrices[m] : nullptr,
        b < args_->blockCount && args_->blocks != nullptr ? args_->blocks[b] : nullptr);
  }

  [[nodiscard]] const std::size_t* points(std::size_t first) const override {
    return permuted_.data() + first;
  }

  void gatherState(std::size_t first, std::size_t count, T* dst) const override {
    const std::size_t states = states_ == nullptr || count_ == 0 ? 0 : states_->size() / count_;
    for (std::size_t s = 0; s < states; ++s) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        dst[s * count + lane] =
            static_cast<T>((*states_)[s * count_ + points_[first + lane] - first_]);
      }
    }
  }

  void scatterState(std::size_t first, std::size_t count, const T* src) override {
    const std::size_t states = states_ == nullptr || count_ == 0 ? 0 : states_->size() / count_;
    for (std::size_t s = 0; s < states; ++s) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        (*outputs_)[(outputCount_ + s) * points_.size() + first + lane] =
            static_cast<double>(src[s * count + lane]);
      }
    }
  }

  private:
  const Binding* binding_;
  const DataTable* table_;
  const KernelArgs* args_;
  const std::vector<std::size_t>& points_;
  std::vector<std::size_t> permuted_;
  std::vector<double>* outputs_;
  std::size_t outputCount_;
  mutable std::vector<T> inputs_;
  const std::vector<double>* states_;
  std::size_t first_;
  std::size_t count_;
};

/// Interp.h's TileIo over the values of the points of a sample: their inputs, given, and their
/// outputs, kept -- for what a backend on a device read back.
template <typename T>
class ValuesTileIo final : public TileIo<T> {
  public:
  /// `states`, for a program with state: its states before, [state][point], which the next states
  /// follow the outputs in `outputs`. `rows`: which points of a call these are, for the message of
  /// one that does not meet a check, and for `contraction`, which gives the operands of a
  /// contraction (PoolOperands), for a program with some.
  ValuesTileIo(const std::vector<double>& inputs,
               std::size_t inputCount,
               std::size_t points,
               std::vector<double>& outputs,
               std::size_t outputCount,
               const std::vector<double>* states = nullptr,
               const std::vector<std::size_t>* rows = nullptr,
               const std::function<ContractOperands(MatrixId, BlockId)>* contraction = nullptr)
      : inputs_(&inputs), inputCount_(inputCount), points_(points), outputs_(&outputs),
        outputCount_(outputCount), states_(states), rows_(rows), contraction_(contraction) {}

  [[nodiscard]] ContractOperands contraction(MatrixId matrix, BlockId block) const override {
    if (contraction_ == nullptr || !*contraction_) {
      return TileIo<T>::contraction(matrix, block);
    }
    return (*contraction_)(matrix, block);
  }

  [[nodiscard]] const std::size_t* points(std::size_t first) const override {
    return rows_ == nullptr ? nullptr : rows_->data() + first;
  }

  void gatherState(std::size_t first, std::size_t count, T* dst) const override {
    const std::size_t states = states_ == nullptr || points_ == 0 ? 0 : states_->size() / points_;
    for (std::size_t s = 0; s < states; ++s) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        dst[s * count + lane] = static_cast<T>((*states_)[s * points_ + first + lane]);
      }
    }
  }

  void scatterState(std::size_t first, std::size_t count, const T* src) override {
    const std::size_t states = states_ == nullptr || points_ == 0 ? 0 : states_->size() / points_;
    for (std::size_t s = 0; s < states; ++s) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        (*outputs_)[(outputCount_ + s) * points_ + first + lane] =
            static_cast<double>(src[s * count + lane]);
      }
    }
  }

  void gather(std::size_t first, std::size_t count, T* dst) const override {
    for (std::size_t i = 0; i < inputCount_; ++i) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        dst[i * count + lane] = static_cast<T>((*inputs_)[i * points_ + first + lane]);
      }
    }
  }

  void scatter(std::size_t first, std::size_t count, const T* src) override {
    for (std::size_t o = 0; o < outputCount_; ++o) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        (*outputs_)[o * points_ + first + lane] = static_cast<double>(src[o * count + lane]);
      }
    }
  }

  private:
  const std::vector<double>* inputs_;
  std::size_t inputCount_;
  std::size_t points_;
  std::vector<double>* outputs_;
  std::size_t outputCount_;
  const std::vector<double>* states_;
  const std::vector<std::size_t>* rows_;
  const std::function<ContractOperands(MatrixId, BlockId)>* contraction_;
};

/// The states of `count` points from `first`, [state][point], read as the kernels keep them: in
/// the type the program moves its data in (Binding::dataType()).
void gatherStates(const Binding& binding,
                  void* const* bases,
                  std::size_t baseCount,
                  std::size_t first,
                  std::size_t count,
                  double* dst) {
  if (binding.dataType() == ComputeType::F32) {
    std::vector<float> values(binding.states().size() * count);
    binding.gatherState(bases, baseCount, first, count, values.data());
    std::copy(values.begin(), values.end(), dst);
  } else {
    binding.gatherState(bases, baseCount, first, count, dst);
  }
}

/// What the record of a program keeps of the later calls of its kernels (the specification's last
/// call): at the points of its sample, in the point space of the binding of the call that chose
/// them, the inputs and the states before the last call that reached them, and what the kernel gave
/// there. Every checked kernel of the same binding updates it -- those of the other threads, which
/// share it, as well.
struct Tracker {
  std::mutex mutex;
  Program program;
  /// the contractions of the program, and the program with them as inputs, which evaluates the last
  /// call again
  Contractions contractions;
  Program core;
  BackendKind kind{BackendKind::Interpreter};
  const Binding* binding{nullptr};
  GridStore* grids{nullptr};
  Record record;
  std::filesystem::path path;
  /// the points of the sample in the binding, sorted, and their index in record.sample
  std::vector<std::size_t> points;
  std::vector<std::size_t> sample;
  /// per point: the inputs, then the states before; the outputs, then the next states
  std::vector<std::vector<double>> inputs;
  std::vector<std::vector<double>> values;
  /// the types the outputs are stored in (storedTypes())
  std::vector<DataType> stored;
  /// the calls after the first that reached a point of the sample
  std::size_t calls{0};
  /// the first point of the call the sample is of, and whether a kernel follows the sample already
  std::size_t callFirst{0};
  bool followed{false};
  /// whether the record has a last call which its file does not have yet: one of a kernel on a GPU,
  /// compared when it was (reportLaterComparison())
  bool unwritten{false};
};

/// The values of contractions at points of a call that the host reads, [contraction][point]
/// (defined below).
std::vector<double> contractionValues(const Program& program,
                                      const Contractions& contractions,
                                      const Binding& binding,
                                      const DataTable* table,
                                      const KernelArgs* args,
                                      const std::vector<std::size_t>& points,
                                      GridStore& grids);

/// The tracker of the record of `program` on `kind`, where the binding of its sample is `binding`.
std::shared_ptr<Tracker>
    trackerOf(const Program& program, BackendKind kind, const Binding* binding);

/// A compiled kernel, checked at its first call (the specification's check of a backend): at a
/// sample of the points of the call, the interpreter evaluates the program as written -- nothing
/// hoisted, so that a hoisted value is checked as well -- from the inputs the call read, and the
/// backend has to give the same bits, as the compiled CPU kernels do. The largest deviation per
/// output goes to the log; a deviation is an error (SEISSOL_EXPR_CHECK).
///
/// Not checked: a call whose outputs cannot be read back (a computed column).
class CheckedKernel final : public Kernel {
  public:
  CheckedKernel(std::unique_ptr<Kernel> inner,
                const Program& program,
                Binding& binding,
                GridStore& grids)
      : inner_(std::move(inner)), program_(program), binding_(&binding), grids_(&grids) {}

  void precompute(const DataTable& table) override { inner_->precompute(table); }

  void run(const DataTable& table) override {
    const SubnormalNumbers subnormal;
    if (checked_) {
      runTracked(&table, nullptr);
      return;
    }
    const auto states = statesBefore(nullptr);
    inner_->run(table);
    checked_ = true;
    compare(&table, nullptr, states);
  }

  void run(const KernelArgs& args) override {
    const SubnormalNumbers subnormal;
    if (checked_) {
      runTracked(nullptr, &args);
      return;
    }
    const auto states = statesBefore(&args);
    inner_->run(args);
    checked_ = true;
    compare(nullptr, &args, states);
  }

  [[nodiscard]] BackendKind kind() const override { return inner_->kind(); }

  private:
  /// For a program with state, the states of the points of the call before it, [state][point -
  /// first], which the interpreter starts from; empty for a call too large to keep them.
  [[nodiscard]] std::vector<double> statesBefore(const KernelArgs* args) const {
    constexpr std::size_t MaxValues = std::size_t{1} << 24;
    const std::size_t states = program_.state().size();
    const std::size_t first = args != nullptr ? args->first : 0;
    const std::size_t count = args != nullptr ? args->count : binding_->numPoints();
    if (states == 0 || states * count > MaxValues) {
      return {};
    }
    std::vector<double> values(states * count);
    gatherStates(*binding_,
                 args != nullptr ? args->states : nullptr,
                 args != nullptr ? args->stateCount : 0,
                 first,
                 count,
                 values.data());
    return values;
  }

  void compare(const DataTable* table, const KernelArgs* args, const std::vector<double>& states) {
    const auto comparison =
        compareWithInterpreter(program_, *binding_, *grids_, table, args, false, &states);
    if (comparison.has_value()) {
      reportComparison(program_, inner_->kind(), *comparison, binding_, grids_);
    }
  }

  /// A call after the first: where it reaches points of the sample of the record, what they read
  /// before it and what the kernel gave there.
  void runTracked(const DataTable* table, const KernelArgs* args) {
    if (!looked_) {
      looked_ = true;
      tracker_ = trackerOf(program_, inner_->kind(), binding_);
    }
    const std::size_t first = table != nullptr ? 0 : args->first;
    const std::size_t count = table != nullptr ? binding_->numPoints() : args->count;
    const auto run = [&]() {
      if (table != nullptr) {
        inner_->run(*table);
      } else {
        inner_->run(*args);
      }
    };
    if (tracker_ == nullptr) {
      run();
      return;
    }
    const auto& points = tracker_->points;
    const auto lower = std::lower_bound(points.begin(), points.end(), first);
    const auto upper = std::lower_bound(lower, points.end(), first + count);
    if (lower == upper ||
        !samePoints(*binding_,
                    args,
                    tracker_->record
                        .sample[tracker_->sample[static_cast<std::size_t>(lower - points.begin())]]
                        .identity,
                    *lower)) {
      run();
      return;
    }
    const std::size_t inputCount = binding_->inputs().size();
    const std::size_t stateCount = program_.state().size();
    const std::size_t outputCount = program_.outputs().size();
    void* const* stateBases = args != nullptr ? args->states : nullptr;
    const std::size_t stateBaseCount = args != nullptr ? args->stateCount : 0;
    std::vector<double> value(std::max({inputCount, stateCount, outputCount, std::size_t{1}}));
    std::vector<std::vector<double>> before;
    for (auto point = lower; point != upper; ++point) {
      auto& read = before.emplace_back();
      if (table != nullptr) {
        binding_->gather(*table, *point, 1, value.data());
      } else {
        binding_->gatherFrom(args->inputs, args->inputCount, *point, 1, value.data());
      }
      read.assign(value.begin(), value.begin() + static_cast<std::ptrdiff_t>(inputCount));
      if (stateCount > 0) {
        gatherStates(*binding_, stateBases, stateBaseCount, *point, 1, value.data());
        read.insert(
            read.end(), value.begin(), value.begin() + static_cast<std::ptrdiff_t>(stateCount));
      }
    }
    run();
    // the values of the contractions, between the inputs and the states before
    if (!tracker_->contractions.nodes.empty()) {
      const std::vector<std::size_t> reached(lower, upper);
      const auto values = contractionValues(
          program_, tracker_->contractions, *binding_, table, args, reached, *grids_);
      const std::size_t contractionCount = tracker_->contractions.nodes.size();
      for (std::size_t j = 0; j < reached.size(); ++j) {
        std::vector<double> formed(contractionCount);
        for (std::size_t c = 0; c < contractionCount; ++c) {
          formed[c] = values[c * reached.size() + j];
        }
        before[j].insert(before[j].begin() + static_cast<std::ptrdiff_t>(inputCount),
                         formed.begin(),
                         formed.end());
      }
    }
    std::vector<std::vector<double>> after;
    for (auto point = lower; point != upper; ++point) {
      auto& gave = after.emplace_back();
      const bool read = table != nullptr
                            ? binding_->gatherOutputs(*table, *point, 1, value.data())
                            : binding_->gatherOutputsFrom(
                                  args->outputs, args->outputCount, *point, 1, value.data());
      if (!read) {
        return;
      }
      gave.assign(value.begin(), value.begin() + static_cast<std::ptrdiff_t>(outputCount));
      if (stateCount > 0) {
        gatherStates(*binding_, stateBases, stateBaseCount, *point, 1, value.data());
        gave.insert(
            gave.end(), value.begin(), value.begin() + static_cast<std::ptrdiff_t>(stateCount));
      }
    }
    const std::lock_guard<std::mutex> lock(tracker_->mutex);
    const auto offset = static_cast<std::size_t>(lower - points.begin());
    for (std::size_t j = 0; j < before.size(); ++j) {
      tracker_->inputs[offset + j] = std::move(before[j]);
      tracker_->values[offset + j] = std::move(after[j]);
    }
    ++tracker_->calls;
  }

  std::unique_ptr<Kernel> inner_;
  Program program_;
  Binding* binding_;
  GridStore* grids_;
  bool checked_{false};
  bool looked_{false};
  std::shared_ptr<Tracker> tracker_;
};

bool recording();

/// An interpreter kernel with a sample of its first call taken, for the evaluation record.
std::unique_ptr<Kernel> recorded(std::unique_ptr<Kernel> kernel,
                                 const Program& program,
                                 Binding& binding,
                                 GridStore& grids) {
  if (kernel == nullptr || !recording() || !binding.hostAddressable()) {
    return kernel;
  }
  return std::make_unique<CheckedKernel>(std::move(kernel), program, binding, grids);
}

/// `kernel`, checked at its first call where SEISSOL_EXPR_CHECK allows.
std::unique_ptr<Kernel> checked(std::unique_ptr<Kernel> kernel,
                                const Program& program,
                                Binding& binding,
                                GridStore& grids,
                                const std::vector<std::size_t>& ids,
                                ComputeType dataType) {
  if (kernel == nullptr || checkPolicy() == CheckPolicy::Off || !binding.hostAddressable()) {
    return kernel;
  }
  static_cast<void>(ids);
  static_cast<void>(dataType);
  return std::make_unique<CheckedKernel>(std::move(kernel), program, binding, grids);
}

} // namespace

namespace {

double ulpOf(double x) {
  const double magnitude = std::fabs(x);
  if (!std::isfinite(magnitude)) {
    return std::numeric_limits<double>::infinity();
  }
  return std::nextafter(magnitude, std::numeric_limits<double>::infinity()) - magnitude;
}

std::string hexOf(double x) {
  std::array<char, 64> buffer{};
  std::snprintf(buffer.data(), buffer.size(), "%a", x);
  return buffer.data();
}

/// The size of the pool of a call on the host, from which the sample of the record is chosen and
/// on which the backend is checked.
constexpr std::size_t PoolSize = 4096;
/// The points of the smallest hash in the sample.
constexpr std::size_t SmallestHashes = 64;

/// The threads a scan of `count` points of the first call spreads over: as many as OpenMP has where
/// the call is not made inside a parallel region and has enough points; one otherwise.
std::size_t threadsFor(std::size_t count) {
#ifdef _OPENMP
  constexpr std::size_t PointsPerThread = std::size_t{1} << 16;
  if (omp_in_parallel() == 0 && count >= 2 * PointsPerThread) {
    return std::max<std::size_t>(
        1,
        std::min<std::size_t>(static_cast<std::size_t>(omp_get_max_threads()),
                              count / PointsPerThread));
  }
#else
  static_cast<void>(count);
#endif
  return 1;
}

std::size_t threadIndex() {
#ifdef _OPENMP
  return static_cast<std::size_t>(omp_get_thread_num());
#else
  return 0;
#endif
}

/// The closed pool of a call of `count` points from `first`: its `size` points of the smallest
/// hashes of their identity (all of them, for fewer), in the order of the call, with their
/// identities.
CallPool poolOf(std::size_t first,
                std::size_t count,
                std::size_t size,
                const std::function<std::uint64_t(std::size_t)>& identity) {
  // per thread the `size` smallest hashes of its points, the largest of them on top; then those of
  // all threads
  using Hashed = std::pair<std::uint64_t, std::size_t>;
  const std::size_t threads = threadsFor(count);
  std::vector<std::vector<Hashed>> heaps(threads);
#pragma omp parallel num_threads(static_cast<int>(threads)) if (threads > 1)
  {
    auto& heap = heaps[threadIndex()];
#pragma omp for schedule(static)
    for (std::size_t point = first; point < first + count; ++point) {
      const std::uint64_t hash = splitMix64(identity(point));
      if (heap.size() < size) {
        heap.emplace_back(hash, point);
        std::push_heap(heap.begin(), heap.end());
      } else if (hash < heap.front().first) {
        std::pop_heap(heap.begin(), heap.end());
        heap.back() = Hashed{hash, point};
        std::push_heap(heap.begin(), heap.end());
      }
    }
  }
  std::vector<Hashed> smallest;
  for (auto& heap : heaps) {
    smallest.insert(smallest.end(), heap.begin(), heap.end());
  }
  if (smallest.size() > size) {
    std::nth_element(
        smallest.begin(), smallest.begin() + static_cast<std::ptrdiff_t>(size - 1), smallest.end());
    smallest.resize(size);
  }
  CallPool pool;
  pool.scope.callPoints = count;
  pool.scope.closedAll = count <= size;
  pool.scope.bound = 0;
  for (const auto& [hash, point] : smallest) {
    pool.scope.bound = std::max(pool.scope.bound, hash);
    pool.points.push_back(point);
  }
  std::sort(pool.points.begin(), pool.points.end());
  for (const std::size_t point : pool.points) {
    pool.identities.push_back(identity(point));
  }
  pool.scope.closed = pool.points.size();
  return pool;
}

/// Adds to `pool` the points that the rules over all points of the call choose (the specification's
/// "Evaluation record"): per group the two points of the smallest hash of their identity; per
/// output the points of its smallest and of its largest value, by what the backend wrote, and of
/// two equal values the one of the smaller hash. `readOutputs(first, count, dst)` reads what the
/// backend wrote ([output][point]), false where it cannot; `readInputs(first, count, dst)` the
/// inputs ([input][point], in the order of Program::inputs()). Nothing is added, and the scope
/// stays the pool, where the outputs cannot be read.
template <typename ReadOutputs, typename ReadInputs>
void scanCall(const Program& program,
              std::size_t first,
              std::size_t count,
              const std::function<std::uint64_t(std::size_t)>& identity,
              const ReadOutputs& readOutputs,
              const ReadInputs& readInputs,
              CallPool& pool) {
  constexpr std::size_t Chunk = 1024;
  constexpr std::size_t None = std::numeric_limits<std::size_t>::max();
  struct Candidate {
    std::uint64_t hash{0};
    std::size_t point{None};
    double value{0.0};
  };
  const std::size_t outputs = program.outputs().size();
  const std::size_t inputs = program.inputs().size();
  const auto group = std::find_if(program.inputs().begin(),
                                  program.inputs().end(),
                                  [](const VarSpec& input) { return input.name == "group"; });
  const bool grouped = group != program.inputs().end();
  const auto groupColumn = static_cast<std::size_t>(group - program.inputs().begin());

  // what a thread finds over its chunks: per output the points of the smallest and the largest
  // value, per group the two of the smallest hash, the smaller first
  struct Found {
    std::vector<Candidate> smallest;
    std::vector<Candidate> largest;
    std::map<double, std::array<Candidate, 2>> groups;
    bool unreadable{false};
  };
  const auto lower = [](const Candidate& a, const Candidate& b) {
    return b.point == None || a.value < b.value || (a.value == b.value && a.hash < b.hash);
  };
  const auto higher = [](const Candidate& a, const Candidate& b) {
    return b.point == None || a.value > b.value || (a.value == b.value && a.hash < b.hash);
  };
  const auto keepTwo = [](std::array<Candidate, 2>& two, const Candidate& candidate) {
    if (two[0].point == None || candidate.hash < two[0].hash) {
      two[1] = two[0];
      two[0] = candidate;
    } else if (two[1].point == None || candidate.hash < two[1].hash) {
      two[1] = candidate;
    }
  };
  const std::size_t chunks = (count + Chunk - 1) / Chunk;
  const std::size_t threads = threadsFor(count);
  std::vector<Found> founds(threads);
#pragma omp parallel num_threads(static_cast<int>(threads)) if (threads > 1)
  {
    Found& found = founds[threadIndex()];
    found.smallest.assign(outputs, Candidate{});
    found.largest.assign(outputs, Candidate{});
    std::vector<double> values(outputs * Chunk);
    std::vector<double> read(grouped ? inputs * Chunk : 0);
#pragma omp for schedule(static)
    for (std::size_t c = 0; c < chunks; ++c) {
      const std::size_t from = first + c * Chunk;
      const std::size_t n = std::min(Chunk, first + count - from);
      if (found.unreadable || !readOutputs(from, n, values.data())) {
        found.unreadable = true;
        continue;
      }
      if (grouped) {
        readInputs(from, n, read.data());
      }
      for (std::size_t lane = 0; lane < n; ++lane) {
        const std::size_t point = from + lane;
        const std::uint64_t hash = splitMix64(identity(point));
        for (std::size_t o = 0; o < outputs; ++o) {
          const double value = values[o * n + lane];
          if (std::isnan(value)) {
            continue;
          }
          const Candidate candidate{hash, point, value};
          if (lower(candidate, found.smallest[o])) {
            found.smallest[o] = candidate;
          }
          if (higher(candidate, found.largest[o])) {
            found.largest[o] = candidate;
          }
        }
        if (grouped) {
          const double key = read[groupColumn * n + lane];
          if (!std::isnan(key)) {
            keepTwo(found.groups[key], Candidate{hash, point, key});
          }
        }
      }
    }
  }
  // the threads together
  std::vector<Candidate> smallest(outputs);
  std::vector<Candidate> largest(outputs);
  std::map<double, std::array<Candidate, 2>> groups;
  for (const auto& found : founds) {
    if (found.unreadable) {
      return;
    }
    for (std::size_t o = 0; o < outputs && o < found.smallest.size(); ++o) {
      if (found.smallest[o].point != None && lower(found.smallest[o], smallest[o])) {
        smallest[o] = found.smallest[o];
      }
      if (found.largest[o].point != None && higher(found.largest[o], largest[o])) {
        largest[o] = found.largest[o];
      }
    }
    for (const auto& [key, two] : found.groups) {
      for (const auto& candidate : two) {
        if (candidate.point != None) {
          keepTwo(groups[key], candidate);
        }
      }
    }
  }

  std::set<std::size_t> chosen(pool.points.begin(), pool.points.end());
  const auto add = [&](const Candidate& candidate) {
    if (candidate.point != None) {
      chosen.insert(candidate.point);
    }
  };
  for (std::size_t o = 0; o < outputs; ++o) {
    add(smallest[o]);
    add(largest[o]);
  }
  for (const auto& [key, two] : groups) {
    static_cast<void>(key);
    add(two[0]);
    add(two[1]);
  }
  pool.points.assign(chosen.begin(), chosen.end());
  pool.identities.clear();
  for (const std::size_t point : pool.points) {
    pool.identities.push_back(identity(point));
  }
  pool.scope.scanned = true;
}

/// The interpreter's outputs at the points of the pool into `outputs`, [output][point], in the
/// type the program moves its data in, through the TileIo `makeIo` makes for them; perturbed, and
/// with the decisions of the selects, as `options` asks.
template <typename T, typename MakeIo>
void interpretAt(const Program& program,
                 const LoweredProgram& lowered,
                 const GridArrays* arrays,
                 std::size_t points,
                 const InterpreterOptions& options,
                 const MakeIo& makeIo,
                 std::vector<double>& outputs) {
  // the outputs, then the next states
  outputs.assign((program.outputs().size() + program.state().size()) * points, 0.0);
  const auto io = makeIo(outputs);
  TileInterpreter<T> interpreter(program, lowered, arrays, options);
  std::vector<T> persistent(1, T(0));
  interpreter.run(*io, points, persistent.data());
}

/// The values of the contractions `contractions` of `program` at `points` points, [contraction]
/// [point], as the interpreter forms them from what `makeIo(T, results)` gives, the TileIo of the
/// points that reads and writes in T: what a record keeps of a program with contractions, which it
/// replays with them as inputs.
template <typename MakeIo>
std::vector<double> contractionValues(const Program& program,
                                      const Contractions& contractions,
                                      std::size_t points,
                                      GridStore& grids,
                                      const MakeIo& makeIo) {
  std::vector<double> values;
  if (contractions.nodes.empty() || points == 0) {
    return values;
  }
  const Program part = program.withRoots(contractions.names, contractions.nodes);
  const LoweredProgram lowered = lower(part, LowerOptions{});
  const auto ids = internGrids(part, grids);
  const StoreArrays arrays(part, ids, grids);
  const GridArrays* sampled = ids.empty() ? nullptr : &arrays;
  const auto run = [&](auto tag) {
    using T = decltype(tag);
    const auto make = [&](std::vector<double>& results) { return makeIo(tag, results); };
    interpretAt<T>(part, lowered, sampled, points, InterpreterOptions{}, make, values);
  };
  if (lowered.dataType() == ComputeType::F32) {
    run(0.0F);
  } else {
    run(0.0);
  }
  return values;
}

/// The same at `points` of a call, from the operands the binding gives for it.
std::vector<double> contractionValues(const Program& program,
                                      const Contractions& contractions,
                                      const Binding& binding,
                                      const DataTable* table,
                                      const KernelArgs* args,
                                      const std::vector<std::size_t>& points,
                                      GridStore& grids) {
  return contractionValues(
      program, contractions, points.size(), grids, [&](auto tag, std::vector<double>& results) {
        return std::make_unique<SampleTileIo<decltype(tag)>>(
            binding, table, args, points, results, contractions.nodes.size());
      });
}

/// How a backend computes otherwise than the interpreter, which the evaluations that give its
/// tolerances allow for; and the types its outputs are stored in (storedTypes()).
struct BackendArithmetic {
  std::vector<DataType> stored;
  /// with a maths library of its own, on a device; otherwise, it gives the bits of the interpreter
  bool perturbed{false};
  /// contracts products into sums (LowerOptions::contract)
  bool contracted{false};
  /// with the functions of OpenCL C, which are off by more in binary32 (openClUlps())
  bool openCl{false};
  /// by up to how many ulp a division or a square root in binary32 is off
  int quotientUlps{0};
};

/// What the interpreter gives at the pool: its outputs, the branches of its selects, and, from
/// perturbed evaluations that compute as the backend does (`arithmetic`), the tolerance of each
/// value and the unstable points.
struct PoolReference {
  std::vector<double> outputs;
  /// the outputs as their columns store them, which those of the backend are compared with
  std::vector<double> stored;
  std::map<std::size_t, std::vector<std::uint8_t>> branches;
  std::vector<double> tolerance;
  std::vector<bool> unstable;
};

/// What a column of the type `type` gives back of `value` once it is stored there.
double storedIn(DataType type, double value) {
  switch (type) {
  case DataType::F32:
    return static_cast<double>(static_cast<float>(value));
  case DataType::I32:
  case DataType::I64:
    // (which has no zero of a sign)
    return std::trunc(value) + 0.0;
  case DataType::F64:
    break;
  }
  return value;
}

/// How far apart the numbers of the type `type` lie at `value`, where it has fewer than binary64.
double spacingIn(DataType type, double value) {
  switch (type) {
  case DataType::F32: {
    using Limits = std::numeric_limits<float>;
    const float magnitude = std::fabs(static_cast<float>(value));
    if (!std::isfinite(magnitude)) {
      return 0.0;
    }
    const int exponent =
        magnitude >= Limits::min() ? std::ilogb(magnitude) : Limits::min_exponent - 1;
    return std::ldexp(1.0, exponent + 1 - Limits::digits);
  }
  case DataType::I32:
  case DataType::I64:
    return 1.0;
  case DataType::F64:
    break;
  }
  return 0.0;
}

template <typename T, typename MakeIo>
PoolReference interpret(const Program& program,
                        const GridArrays* arrays,
                        std::size_t points,
                        const MakeIo& makeIo,
                        const std::vector<double>& backend,
                        const BackendArithmetic& arithmetic) {
  // R = 8, and more while a value of the backend lies beyond its tolerance: where two functions
  // cancel, a few draws may all do so; and where the last rounding of a value hides what a function
  // is off by, few draws show it. Of the million values of a filter (a thousand states at a
  // thousand points), one in a hundred comparisons has some that take more than 50 runs.
  constexpr int Runs = 8;
  constexpr int MostRuns = 512;
  constexpr double Spread = 2.0;
  LowerOptions lowering;
  lowering.contract = arithmetic.contracted;
  const LoweredProgram lowered = lower(program, lowering);
  PoolReference reference;
  std::vector<std::uint64_t> decisions(points, 0);
  InterpreterOptions options;
  options.asWritten = true;
  options.decisions = &decisions;
  options.branches = &reference.branches;
  interpretAt<T>(program, lowered, arrays, points, options, makeIo, reference.outputs);
  reference.stored = reference.outputs;
  const std::size_t storedValues = std::min(arithmetic.stored.size() * points, backend.size());
  for (std::size_t v = 0; v < storedValues; ++v) {
    reference.stored[v] = storedIn(arithmetic.stored[v / points], reference.outputs[v]);
  }
  reference.unstable.assign(points, false);
  if (!arithmetic.perturbed) {
    return reference;
  }
  // where the columns round the values, two that hardly differ may go up and down
  std::vector<double> rounding(reference.outputs.size(), 0.0);
  for (std::size_t v = 0; v < storedValues; ++v) {
    const DataType type = arithmetic.stored[v / points];
    if (type != DataType::F32 || std::is_same_v<T, double>) {
      rounding[v] = spacingIn(type, reference.outputs[v]);
    }
  }
  // of a number below the smallest normal one, a device may make zero
  reference.tolerance = rounding;
  for (std::size_t v = 0; v < reference.tolerance.size(); ++v) {
    const bool narrow = std::is_same_v<T, float> ||
                        (v < storedValues && arithmetic.stored[v / points] == DataType::F32);
    reference.tolerance[v] =
        std::max(reference.tolerance[v],
                 narrow ? static_cast<double>(std::numeric_limits<float>::min())
                        : std::numeric_limits<double>::min());
  }
  const auto beyond = [&] {
    for (std::size_t v = 0; v < backend.size(); ++v) {
      if (std::fabs(backend[v] - reference.stored[v]) > reference.tolerance[v]) {
        return true;
      }
    }
    return false;
  };
  std::optional<QuietArrays> quiet;
  if (arrays != nullptr) {
    quiet.emplace(*arrays);
  }
  std::vector<double> values;
  for (int run = 0; run < Runs || (run < MostRuns && beyond()); ++run) {
    std::vector<std::uint64_t> moved(points, 0);
    InterpreterOptions perturbation;
    perturbation.decisions = &moved;
    perturbation.perturbation.on = true;
    perturbation.perturbation.seed = splitMix64(static_cast<std::uint64_t>(run) + 1);
    perturbation.perturbation.openCl = arithmetic.openCl;
    perturbation.perturbation.quotientUlps = arithmetic.quotientUlps;
    interpretAt<T>(
        program, lowered, quiet ? &*quiet : nullptr, points, perturbation, makeIo, values);
    for (std::size_t v = 0; v < values.size(); ++v) {
      const double deviation = std::fabs(values[v] - reference.outputs[v]);
      if (!std::isnan(deviation)) {
        reference.tolerance[v] = std::max(reference.tolerance[v], rounding[v] + Spread * deviation);
      }
    }
    for (std::size_t k = 0; k < points; ++k) {
      reference.unstable[k] = reference.unstable[k] || moved[k] != decisions[k];
    }
  }
  return reference;
}

/// The comparison of the backend with the reference at the pool `callPool` (with the inputs and
/// the backend's outputs there), judged at every point of the pool, and the sample of the record
/// chosen from it (the specification's "Evaluation record"): the 64 points of the smallest hash;
/// in every group the two of the smallest; per output the points of its smallest and its largest
/// value, by what the backend wrote; per select the point of the smallest hash in the closed pool
/// where it takes its first branch and the one where it does not; per output the point where the
/// backend deviates most; and up to 64 of the unstable points.
template <typename MakeFloat, typename MakeDouble>
BackendComparison compareAt(const Program& program,
                            GridStore& grids,
                            const CallPool& callPool,
                            const std::vector<double>& inputs,
                            const std::vector<double>& backend,
                            const MakeFloat& makeFloat,
                            const MakeDouble& makeDouble,
                            const BackendArithmetic& arithmetic) {
  const auto& points = callPool.points;
  const auto& identities = callPool.identities;
  const std::size_t pool = points.size();
  const std::size_t outputs = program.outputs().size();
  // the values judged: the outputs, then the next states
  const std::size_t rows = outputs + program.state().size();
  const auto rowName = [&](std::size_t o) {
    return o < outputs ? program.outputs()[o].name
                       : "next(" + program.state()[o - outputs].name + ")";
  };
  // where an output, or a next value, comes from
  const auto sourcesOfRow = [&](std::size_t o) {
    if (o < outputs) {
      return program.sourcesOfOutput(o);
    }
    const auto& state = program.state()[o - outputs];
    std::vector<SourcePosition> positions = program.sourcesOfNode(state.root);
    for (const auto& source : program.sources()) {
      if (source.what == SourceOf::What::State && source.name == state.name) {
        positions.push_back(source.position);
      }
    }
    return positions;
  };
  const auto ids = internGrids(program, grids);
  const StoreArrays arrays(program, ids, grids);
  const GridArrays* sampled = ids.empty() && program.checks().empty() ? nullptr : &arrays;
  const PoolReference reference =
      lower(program, LowerOptions{}).dataType() == ComputeType::F32
          ? interpret<float>(program, sampled, pool, makeFloat, backend, arithmetic)
          : interpret<double>(program, sampled, pool, makeDouble, backend, arithmetic);

  BackendComparison comparison;
  comparison.stored = arithmetic.stored;
  comparison.perturbed = arithmetic.perturbed;
  comparison.compared = pool;
  comparison.scope = callPool.scope;
  std::vector<std::uint64_t> hashes(pool);
  for (std::size_t k = 0; k < pool; ++k) {
    hashes[k] = splitMix64(identities[k]);
  }
  // the pool, in the order of the hashes of the identities
  std::vector<std::size_t> byHash(pool);
  for (std::size_t k = 0; k < pool; ++k) {
    byHash[k] = k;
  }
  std::sort(byHash.begin(), byHash.end(), [&](std::size_t a, std::size_t b) {
    return hashes[a] < hashes[b];
  });

  // judged at every point of the pool
  std::vector<bool> chosen(pool, false);
  std::vector<double> worstOfOutput(rows, 0.0);
  std::vector<std::size_t> worstPoint(rows, pool);
  double worstUlps = 0.0;
  for (std::size_t o = 0; o < rows; ++o) {
    for (std::size_t k = 0; k < pool; ++k) {
      const double a = backend[o * pool + k];
      const double r = reference.stored[o * pool + k];
      if (std::memcmp(&a, &r, sizeof(double)) == 0 || (std::isnan(a) && std::isnan(r))) {
        continue;
      }
      const double deviation = std::fabs(a - r);
      if (arithmetic.perturbed && deviation == 0.0) {
        // zeros of either sign
        continue;
      }
      if (!(deviation <= worstOfOutput[o])) {
        worstOfOutput[o] = deviation;
        worstPoint[o] = k;
      }
      if (arithmetic.perturbed) {
        const double tolerance = reference.tolerance[o * pool + k];
        const double ratio =
            tolerance > 0.0 ? deviation / tolerance : std::numeric_limits<double>::infinity();
        comparison.worstRatio = std::max(comparison.worstRatio, ratio);
        if (deviation <= tolerance) {
          continue;
        }
      }
      ++comparison.deviating;
      const double ulps = deviation / std::max(ulpOf(r), ulpOf(a));
      if (comparison.worst.empty() || ulps > worstUlps || std::isnan(ulps)) {
        worstUlps = ulps;
        comparison.worst = "`" + rowName(o) + "` at point " + std::to_string(points[k]) + " is " +
                           hexOf(a) + ", the interpreter's " + hexOf(r) + fromText(sourcesOfRow(o));
      }
    }
  }

  // the sample
  for (std::size_t i = 0; i < (callPool.followed ? pool : std::min(SmallestHashes, pool)); ++i) {
    chosen[byHash[i]] = true;
  }
  const auto group = std::find_if(program.inputs().begin(),
                                  program.inputs().end(),
                                  [](const VarSpec& input) { return input.name == "group"; });
  if (group != program.inputs().end()) {
    const auto column = static_cast<std::size_t>(group - program.inputs().begin());
    std::map<double, int> taken;
    for (const std::size_t k : byHash) {
      if (taken[inputs[column * pool + k]]++ < 2) {
        chosen[k] = true;
      }
    }
  }
  // by what the backend wrote, as scanCall() chooses over all points
  for (std::size_t o = 0; o < outputs; ++o) {
    std::size_t smallest = pool;
    std::size_t largest = pool;
    for (const std::size_t k : byHash) {
      const double value = backend[o * pool + k];
      if (std::isnan(value)) {
        continue;
      }
      if (smallest == pool || value < backend[o * pool + smallest]) {
        smallest = k;
      }
      if (largest == pool || value > backend[o * pool + largest]) {
        largest = k;
      }
    }
    for (const std::size_t k : {smallest, largest, worstPoint[o]}) {
      if (k < pool) {
        chosen[k] = true;
      }
    }
  }
  // and where the next state deviates most
  for (std::size_t o = outputs; o < rows; ++o) {
    if (worstPoint[o] < pool) {
      chosen[worstPoint[o]] = true;
    }
  }
  // from the closed pool: the points of the smallest hashes, which come first
  const auto closed = [&](std::size_t k) {
    return callPool.scope.closedAll || hashes[k] <= callPool.scope.bound;
  };
  for (const auto& [select, taken] : reference.branches) {
    static_cast<void>(select);
    for (const std::uint8_t branch : {std::uint8_t{1}, std::uint8_t{0}}) {
      for (const std::size_t k : byHash) {
        if (!closed(k)) {
          break;
        }
        if (k < taken.size() && taken[k] == branch) {
          chosen[k] = true;
          break;
        }
      }
    }
  }
  comparison.grids = gridRecordsOf(program, grids);
  // per grid, the points of the closed pool beyond its volume, and the two of the smallest hash
  const auto clamps = clampsAt(program, grids, inputs, pool);
  for (std::size_t g = 0; g < clamps.size(); ++g) {
    if (clamps[g].axes.empty()) {
      continue;
    }
    const auto& desc = program.grids()[g];
    ClampCount count;
    count.grid = desc.name.empty() ? desc.path : desc.name;
    count.axes.assign(clamps[g].axes.size(), {0, 0, 0});
    int taken = 0;
    for (const std::size_t k : byHash) {
      if (!closed(k)) {
        break;
      }
      ++count.of;
      bool beyond = false;
      for (std::size_t d = 0; d < clamps[g].axes.size(); ++d) {
        const std::uint8_t sides = clamps[g].axes[d][k];
        count.axes[d][0] += (sides & GridClamps::Below) != 0 ? 1 : 0;
        count.axes[d][1] += (sides & GridClamps::Above) != 0 ? 1 : 0;
        count.axes[d][2] += (sides & GridClamps::Undefined) != 0 ? 1 : 0;
        beyond = beyond || sides != 0;
      }
      if (beyond && taken < 2) {
        chosen[k] = true;
        ++taken;
      }
    }
    comparison.clamps.push_back(std::move(count));
  }
  std::size_t unstable = 0;
  for (const std::size_t k : byHash) {
    if (reference.unstable[k]) {
      comparison.unstable.push_back(points[k]);
      comparison.unstableIdentities.push_back(identities[k]);
      if (unstable++ < SmallestHashes) {
        chosen[k] = true;
      }
    }
  }

  // and their values, in the order of the call
  std::vector<std::size_t> sample;
  for (std::size_t k = 0; k < pool; ++k) {
    if (chosen[k]) {
      sample.push_back(k);
    }
  }
  const std::size_t inputCount = pool == 0 ? 0 : inputs.size() / pool;
  const std::size_t n = sample.size();
  comparison.points.resize(n);
  comparison.identities.resize(n);
  comparison.inputs.assign(inputCount * n, 0.0);
  comparison.interpreter.assign(rows * n, 0.0);
  comparison.backend.assign(rows * n, 0.0);
  if (arithmetic.perturbed) {
    comparison.tolerance.assign(rows * n, 0.0);
  }
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t k = sample[j];
    comparison.points[j] = points[k];
    comparison.identities[j] = identities[k];
    for (std::size_t i = 0; i < inputCount; ++i) {
      comparison.inputs[i * n + j] = inputs[i * pool + k];
    }
    for (std::size_t o = 0; o < rows; ++o) {
      comparison.interpreter[o * n + j] = reference.outputs[o * pool + k];
      comparison.backend[o * n + j] = backend[o * pool + k];
      if (arithmetic.perturbed) {
        comparison.tolerance[o * n + j] = reference.tolerance[o * pool + k];
      }
    }
  }
  return comparison;
}

std::string fingerprintOf(const Program& program) {
  std::array<char, 32> buffer{};
  std::snprintf(buffer.data(),
                buffer.size(),
                "%016llx",
                static_cast<unsigned long long>(program.fingerprint()));
  return buffer.data();
}

} // namespace

void reportFailure(const std::string& message, bool raise) {
  if (raise) {
    throw EvaluationError(message);
  }
  // the first of the threads that find something ends the run, the others wait for that
  static std::mutex mutex;
  const std::lock_guard<std::mutex> lock(mutex);
  logError() << message.c_str();
}

std::string failedCheckMessage(const Program& program,
                               std::int32_t check,
                               std::size_t point,
                               const std::vector<double>& inputs,
                               const PointValues& values) {
  const auto& spec = program.checks().at(static_cast<std::size_t>(check));
  const auto reads = channelsRead(program, {spec.root});
  std::string where;
  std::set<std::string> shown;
  const auto show = [&](const std::string& name, double value) {
    if (!shown.insert(name).second) {
      return;
    }
    // a whole number, such as that of a cell, in full
    const bool whole = std::abs(value) < 1e15 && value == std::trunc(value);
    std::array<char, 32> text{};
    std::snprintf(text.data(), text.size(), whole ? "%.0f" : "%.9g", value);
    where += (where.empty() ? "" : ", ") + name + " = " + text.data();
  };
  // what the check reads, then where and when the point is
  for (const bool read : {true, false}) {
    for (std::size_t i = 0; i < inputs.size() && i < program.inputs().size(); ++i) {
      const std::string& input = program.inputs()[i].name;
      const auto given = spec.names.find(input);
      const std::string& name = given != spec.names.end() ? given->second : input;
      const bool place = name == "x" || name == "y" || name == "z" || name == "t";
      if (read ? reads.count(input) > 0 : place) {
        show(name, inputs[i]);
      }
    }
  }
  if (values) {
    for (const auto& [name, value] : values(point)) {
      show(name, value);
    }
  }
  return "expr: " + spec.message + " -- point " + std::to_string(point) +
         " of the call does not meet the check of the program" +
         fromText(program.sourcesOfNode(spec.root)) +
         (where.empty() ? std::string() : " (" + where + ")");
}

void reportFailedPoints(const Program& program,
                        const Binding& binding,
                        GridStore& grids,
                        const DataTable* table,
                        const KernelArgs* args,
                        std::size_t first,
                        std::size_t count,
                        bool raise,
                        const PointValues& values) {
  std::vector<std::size_t> points(count);
  for (std::size_t k = 0; k < count; ++k) {
    points[k] = first + k;
  }
  std::vector<double> states(program.state().size() * count);
  if (!states.empty()) {
    gatherStates(binding,
                 args != nullptr ? args->states : nullptr,
                 args != nullptr ? args->stateCount : 0,
                 first,
                 count,
                 states.data());
  }
  const LoweredProgram lowered = lower(program, LowerOptions{});
  const StoreArrays arrays(program, internGrids(program, grids), grids, raise, values);
  std::vector<double> results;
  const auto run = [&](auto tag) {
    using T = decltype(tag);
    const auto makeIo = [&](std::vector<double>& values) {
      return std::make_unique<SampleTileIo<T>>(
          binding, table, args, points, values, program.outputs().size(), &states, first, count);
    };
    interpretAt<T>(program, lowered, &arrays, count, InterpreterOptions{}, makeIo, results);
  };
  if (lowered.dataType() == ComputeType::F32) {
    run(0.0F);
  } else {
    run(0.0);
  }
  // the interpreter gives the bits of the compiled kernel, or one of the two is wrong
  reportFailure("expr: the compiled kernel finds that one of the points " + std::to_string(first) +
                    " to " + std::to_string(first + count - 1) +
                    " of its call does not meet a check of the program, " +
                    firstCheckText(program) + " say; the interpreter finds none.",
                raise);
}

std::vector<std::size_t> samplePoints(std::size_t first, std::size_t count) {
  return spreadPoints(first, count);
}

bool backendChecks() { return checkPolicy() != CheckPolicy::Off; }

bool spreadOverThreads(std::size_t tiles) {
#ifdef _OPENMP
  return omp_in_parallel() == 0 && omp_get_max_threads() > 1 &&
         tiles >= 4 * static_cast<std::size_t>(omp_get_max_threads());
#else
  static_cast<void>(tiles);
  return false;
#endif
}

namespace {

struct Records {
  std::mutex mutex;
  std::string directory;
  std::vector<std::string> build;
  int rank{0};
  std::set<std::string> written;
  /// by program and backend, what the records keep of later calls
  std::map<std::string, std::shared_ptr<Tracker>> trackers;
  /// by program, what a consumer evaluates it for (recordSource())
  std::map<std::string, std::string> sources;
};

Records& records() {
  static Records Instance;
  return Instance;
}

bool recording() {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  return !state.directory.empty();
}

void writeText(const std::filesystem::path& path, const std::string& text) {
  std::ofstream file(path);
  file << text;
  if (!file) {
    logWarning() << "expr: could not write the evaluation record" << path.string();
  }
}

/// The evaluation record of `program` on the `kind` backend, once per program and backend; with
/// `binding`, which the points of its sample are of, a tracker of its later calls.
void writeRecord(const Program& program,
                 BackendKind kind,
                 const BackendComparison& found,
                 const Binding* binding,
                 GridStore* grids) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  if (state.directory.empty()) {
    return;
  }
  const std::string fingerprint = fingerprintOf(program);
  const std::string backend = seissol::expr::name(kind);
  const std::string key = fingerprint + "-" + backend;
  if (!state.written.insert(key).second) {
    // of the first calls of the kernels of one binding, that of the first points, so that the
    // sample does not depend on which finishes first -- while no kernel follows it yet
    const auto tracked = state.trackers.find(key);
    if (tracked == state.trackers.end() || tracked->second->binding != binding ||
        tracked->second->followed || found.callFirst >= tracked->second->callFirst) {
      return;
    }
    state.trackers.erase(tracked);
  }
  Record record = recordOf(program, backend, found, state.build, state.rank);
  if (const auto source = state.sources.find(fingerprint); source != state.sources.end()) {
    record.head.emplace_back("source", source->second);
  }
  const std::filesystem::path path =
      std::filesystem::path(state.directory) / (key + "-r" + std::to_string(state.rank) + ".txt");
  writeText(path, printRecord(record));
  // kept, for what the later calls and the consumers add to the record
  auto tracker = std::make_shared<Tracker>();
  tracker->program = program;
  tracker->contractions = contractionsOf(program);
  tracker->core = tracker->contractions.nodes.empty()
                      ? program
                      : contractionsAsInputs(program, tracker->contractions);
  tracker->kind = kind;
  tracker->binding = binding;
  tracker->stored = binding != nullptr ? storedTypes(*binding) : std::vector<DataType>{};
  tracker->grids = grids;
  tracker->path = path;
  std::vector<std::pair<std::size_t, std::size_t>> points;
  for (std::size_t k = 0; k < record.sample.size(); ++k) {
    points.emplace_back(record.sample[k].point, k);
  }
  std::sort(points.begin(), points.end());
  for (const auto& [point, k] : points) {
    tracker->points.push_back(point);
    tracker->sample.push_back(k);
  }
  tracker->inputs.resize(points.size());
  tracker->values.resize(points.size());
  tracker->callFirst = found.callFirst;
  tracker->record = std::move(record);
  state.trackers.emplace(key, std::move(tracker));
}

std::shared_ptr<Tracker>
    trackerOf(const Program& program, BackendKind kind, const Binding* binding) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  const auto found = state.trackers.find(fingerprintOf(program) + "-" + seissol::expr::name(kind));
  if (found == state.trackers.end() || binding == nullptr || found->second->binding != binding) {
    return nullptr;
  }
  found->second->followed = true;
  return found->second;
}

/// The trackers of the records of `program`, of every backend.
std::vector<std::shared_ptr<Tracker>> trackersOf(Records& state, const Program& program) {
  const std::string prefix = fingerprintOf(program) + "-";
  std::vector<std::shared_ptr<Tracker>> found;
  for (const auto& [key, tracker] : state.trackers) {
    if (key.compare(0, prefix.size(), prefix) == 0) {
      found.push_back(tracker);
    }
  }
  return found;
}

} // namespace

void recordSource(const Program& program, const std::string& source) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  state.sources[fingerprintOf(program)] = source;
}

std::vector<std::uint64_t> recordedIdentities(const Program& program) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  std::set<std::uint64_t> identities;
  for (const auto& tracker : trackersOf(state, program)) {
    const std::lock_guard<std::mutex> trackerLock(tracker->mutex);
    for (const auto& point : tracker->record.sample) {
      identities.insert(point.identity);
    }
  }
  return {identities.begin(), identities.end()};
}

void recordConsumer(const Program& program,
                    const std::string& title,
                    const std::vector<std::string>& names,
                    const std::map<std::uint64_t, std::vector<double>>& rows) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  for (const auto& tracker : trackersOf(state, program)) {
    const std::lock_guard<std::mutex> trackerLock(tracker->mutex);
    Record& record = tracker->record;
    Record::Layer layer{.title = title, .names = names, .rows = {}};
    for (const auto& point : record.sample) {
      const auto found = rows.find(point.identity);
      if (found != rows.end() && found->second.size() == names.size()) {
        layer.rows.emplace(point.identity, found->second);
      }
    }
    const auto kept =
        std::find_if(record.consumers.begin(),
                     record.consumers.end(),
                     [&](const Record::Layer& other) { return other.title == title; });
    if (kept == record.consumers.end()) {
      record.consumers.push_back(std::move(layer));
    } else if (kept->names != names) {
      *kept = std::move(layer);
    } else {
      // a consumer that evaluates the program for some of the points at a time: the points of each
      for (auto& [identity, values] : layer.rows) {
        kept->rows.insert_or_assign(identity, std::move(values));
      }
    }
    writeText(tracker->path, printRecord(record));
  }
}

void finishRecords() {
  const SubnormalNumbers subnormal;
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  for (auto& [key, tracker] : state.trackers) {
    static_cast<void>(key);
    const std::lock_guard<std::mutex> trackerLock(tracker->mutex);
    if (tracker->unwritten) {
      tracker->unwritten = false;
      writeText(tracker->path, printRecord(tracker->record));
    }
    if (tracker->calls == 0) {
      continue;
    }
    Record& record = tracker->record;
    const Program& program = tracker->program;
    const std::size_t inputCount = record.inputs.size();
    const std::size_t stateCount = record.states.size();
    const std::size_t rows = record.rows();
    // the points the later calls reached, with what they read and what the kernel gave
    record.lastCall.clear();
    for (std::size_t j = 0; j < tracker->points.size(); ++j) {
      if (tracker->inputs[j].size() != inputCount + stateCount ||
          tracker->values[j].size() != rows) {
        continue;
      }
      Record::Point point = record.sample[tracker->sample[j]];
      point.inputs = tracker->inputs[j];
      point.interpreter = tracker->values[j];
      point.backend = record.backendValues ? tracker->values[j] : std::vector<double>();
      point.tolerance.clear();
      record.lastCall.push_back(std::move(point));
    }
    const std::size_t n = record.lastCall.size();
    std::string outcome;
    // evaluated again by the interpreter, with the contractions as inputs
    if (tracker->kind != BackendKind::Interpreter && n > 0) {
      std::vector<double> inputs(inputCount * n);
      std::vector<double> states(stateCount * n);
      for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t i = 0; i < inputCount; ++i) {
          inputs[i * n + k] = record.lastCall[k].inputs[i];
        }
        for (std::size_t q = 0; q < stateCount; ++q) {
          states[q * n + k] = record.lastCall[k].inputs[inputCount + q];
        }
      }
      const auto values = interpretValues(
          tracker->core, *tracker->grids, inputs, n, nullptr, states.empty() ? nullptr : &states);
      std::size_t deviating = 0;
      for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t o = 0; o < rows; ++o) {
          const double interpreted = values[o * n + k];
          const double expected =
              o < tracker->stored.size() ? storedIn(tracker->stored[o], interpreted) : interpreted;
          const double gave = record.lastCall[k].backend[o];
          if (std::memcmp(&expected, &gave, sizeof(double)) != 0 &&
              !(std::isnan(expected) && std::isnan(gave))) {
            ++deviating;
          }
          record.lastCall[k].interpreter[o] = interpreted;
        }
      }
      outcome =
          deviating == 0 ? "the same bits" : "deviates at " + std::to_string(deviating) + " values";
      if (deviating > 0) {
        logWarning() << "expr: the" << seissol::expr::name(tracker->kind) << "kernel of program"
                     << fingerprintOf(program).c_str() << "deviates from the interpreter at"
                     << deviating
                     << "values of the last call that reached the points of its record.";
      }
    } else if (tracker->kind != BackendKind::Interpreter) {
      outcome = "no point";
    } else {
      outcome = "the interpreter";
    }
    setLastCall(record, tracker->calls, outcome);
    writeText(tracker->path, printRecord(record));
  }
}

void setRecordDirectory(const std::string& directory,
                        const std::vector<std::string>& build,
                        int rank) {
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  state.directory = directory;
  state.build = build;
  state.rank = rank;
  if (!directory.empty()) {
    std::error_code error;
    std::filesystem::create_directories(directory, error);
    if (error) {
      logWarning() << "expr: could not create the directory of the evaluation records" << directory
                   << ":" << error.message();
      state.directory.clear();
    }
  }
}

void reportComparison(const Program& program,
                      BackendKind kind,
                      const BackendComparison& found,
                      const Binding* binding,
                      GridStore* grids) {
  writeRecord(program, kind, found, binding, grids);
  if (kind == BackendKind::Interpreter) {
    // compared with itself: only for its record
    return;
  }
  const std::string name = seissol::expr::name(kind);
  const std::string unstable =
      found.unstable.empty()
          ? std::string()
          : "; " + std::to_string(found.unstable.size()) +
                " of them unstable, where a perturbed evaluation decides a select otherwise";
  if (found.deviating == 0) {
    std::string how = found.perturbed && found.worstRatio > 0.0
                          ? "is within the tolerance of the interpreter, at most " +
                                std::to_string(found.worstRatio) + " of it,"
                          : "gives the bits of the interpreter";
    logInfo() << "expr: the" << name.c_str() << "kernel of program"
              << fingerprintOf(program).c_str() << how.c_str() << "at" << found.compared
              << ("points of its first call" + unstable + ".").c_str();
    return;
  }
  const std::string what = "the " + name + " kernel of program " + fingerprintOf(program) +
                           " deviates from the interpreter" +
                           (found.perturbed ? " beyond its tolerance" : "") + " at " +
                           std::to_string(found.deviating) + " values of its first call" +
                           unstable + "; the largest, " + found.worst;
  if (checkPolicy() == CheckPolicy::Error) {
    logError() << "expr:" << what.c_str()
               << ". SEISSOL_EXPR_CHECK=warn lets the run go on with the compiled kernel.";
  } else {
    logWarning() << "expr:" << what.c_str();
  }
}

void reportLaterComparison(const Program& program,
                           BackendKind kind,
                           const BackendComparison& found,
                           const Binding* binding,
                           std::size_t calls) {
  const std::string name = seissol::expr::name(kind);
  const std::string fingerprint = fingerprintOf(program);
  if (found.deviating > 0) {
    logWarning() << "expr: the" << name.c_str() << "kernel of program" << fingerprint.c_str()
                 << "deviates from the interpreter beyond its tolerance at" << found.deviating
                 << ("values of the call " + std::to_string(calls) +
                     " after its first one; the largest, " + found.worst + ".")
                        .c_str();
  }
  auto& state = records();
  const std::lock_guard<std::mutex> lock(state.mutex);
  const auto tracked = state.trackers.find(fingerprint + "-" + name);
  if (tracked == state.trackers.end() || binding == nullptr ||
      tracked->second->binding != binding) {
    // the record is of a kernel of another binding, or there is none
    return;
  }
  const std::lock_guard<std::mutex> trackerLock(tracked->second->mutex);
  Record& record = tracked->second->record;
  auto points = samplePointsOf(record, found);
  if (!std::equal(points.begin(),
                  points.end(),
                  record.sample.begin(),
                  record.sample.end(),
                  [](const auto& a, const auto& b) { return a.identity == b.identity; })) {
    return;
  }
  record.lastCall = std::move(points);
  setLastCall(record, calls, checkText(found));
  // the file at the end (finishRecords()), but for a deviation, after which there may be none
  tracked->second->unwritten = found.deviating == 0;
  if (found.deviating > 0) {
    writeText(tracked->second->path, printRecord(record));
  }
}

std::vector<DataType> storedTypes(const Binding& binding) {
  std::vector<DataType> types;
  for (const auto& column : binding.outputs()) {
    types.push_back(column.tableType);
  }
  return types;
}

std::optional<BackendComparison> compareWithInterpreter(const Program& program,
                                                        const Binding& binding,
                                                        GridStore& grids,
                                                        const DataTable* table,
                                                        const KernelArgs* args,
                                                        bool perturbed,
                                                        const std::vector<double>* states) {
  const std::size_t first = table != nullptr ? 0 : args->first;
  const std::size_t count = table != nullptr ? binding.numPoints() : args->count;
  const std::size_t stateCount = program.state().size();
  if (count == 0 ||
      (stateCount > 0 && (states == nullptr || states->size() != stateCount * count))) {
    return std::nullopt;
  }
  // the identities of the points: the call's, where it gives them, else the table's
  const bool given = args != nullptr && args->identity != nullptr;
  const std::function<std::uint64_t(std::size_t)> identity =
      given ? std::function<std::uint64_t(std::size_t)>([args](std::size_t point) {
        return args->identity(args->identityContext, point);
      })
            : std::function<std::uint64_t(std::size_t)>(
                  [&binding](std::size_t point) { return binding.identity(point); });
  CallPool callPool = poolOf(first, count, PoolSize, identity);
  callPool.scope.globalIdentities = given || binding.identified();
  // the groups and the extreme values over all points of the call
  scanCall(
      program,
      first,
      count,
      identity,
      [&](std::size_t from, std::size_t n, double* dst) {
        return table != nullptr
                   ? binding.gatherOutputs(*table, from, n, dst)
                   : binding.gatherOutputsFrom(args->outputs, args->outputCount, from, n, dst);
      },
      [&](std::size_t from, std::size_t n, double* dst) {
        if (table != nullptr) {
          binding.gather(*table, from, n, dst);
        } else {
          binding.gatherFrom(args->inputs, args->inputCount, from, n, dst);
        }
      },
      callPool);
  const auto& points = callPool.points;
  const std::size_t pool = points.size();
  const std::size_t outputs = program.outputs().size();
  const std::size_t inputCount = binding.inputs().size();

  // what the backend wrote at the pool and the next states, and the inputs and the states before
  std::vector<double> backend((outputs + stateCount) * pool, 0.0);
  std::vector<double> inputs((inputCount + stateCount) * pool, 0.0);
  std::vector<double> value(std::max({outputs, inputCount, stateCount}));
  void* const* stateBases = args != nullptr ? args->states : nullptr;
  const std::size_t stateBaseCount = args != nullptr ? args->stateCount : 0;
  for (std::size_t k = 0; k < pool; ++k) {
    if (stateCount > 0) {
      gatherStates(binding, stateBases, stateBaseCount, points[k], 1, value.data());
      for (std::size_t s = 0; s < stateCount; ++s) {
        backend[(outputs + s) * pool + k] = value[s];
        inputs[(inputCount + s) * pool + k] = (*states)[s * count + points[k] - first];
      }
    }
    const bool read = table != nullptr
                          ? binding.gatherOutputs(*table, points[k], 1, value.data())
                          : binding.gatherOutputsFrom(
                                args->outputs, args->outputCount, points[k], 1, value.data());
    if (!read) {
      return std::nullopt;
    }
    for (std::size_t o = 0; o < outputs; ++o) {
      backend[o * pool + k] = value[o];
    }
    if (table != nullptr) {
      binding.gather(*table, points[k], 1, value.data());
    } else {
      binding.gatherFrom(args->inputs, args->inputCount, points[k], 1, value.data());
    }
    for (std::size_t i = 0; i < inputCount; ++i) {
      inputs[i * pool + k] = value[i];
    }
  }

  // the values of the contractions, which a record replays as inputs, between the inputs and the
  // states
  const Contractions contractions = contractionsOf(program);
  if (!contractions.nodes.empty()) {
    const auto values =
        contractionValues(program, contractions, binding, table, args, points, grids);
    inputs.insert(inputs.begin() + static_cast<std::ptrdiff_t>(inputCount * pool),
                  values.begin(),
                  values.end());
  }

  // the interpreter reads the inputs as the call did, through the binding, and the states as they
  // were before it
  const auto makeIo = [&](auto tag) {
    using T = decltype(tag);
    return [&](std::vector<double>& results) -> std::unique_ptr<TileIo<T>> {
      return std::make_unique<SampleTileIo<T>>(
          binding, table, args, points, results, outputs, states, first, count);
    };
  };
  const auto makeFloat = makeIo(0.0F);
  const auto makeDouble = makeIo(0.0);
  BackendArithmetic arithmetic;
  arithmetic.stored = storedTypes(binding);
  arithmetic.perturbed = perturbed;
  arithmetic.contracted = perturbed;
  auto comparison =
      compareAt(program, grids, callPool, inputs, backend, makeFloat, makeDouble, arithmetic);
  comparison.callFirst = first;
  return comparison;
}

std::optional<BackendComparison> compareValues(const Program& program,
                                               GridStore& grids,
                                               const CallPool& pool,
                                               const std::vector<double>& inputs,
                                               const std::vector<double>& backend,
                                               BackendKind kind,
                                               bool strict,
                                               const std::vector<DataType>& stored,
                                               const PoolOperands& operands) {
  const SubnormalNumbers subnormal;
  const auto& points = pool.points;
  const std::size_t stateCount = program.state().size();
  const Contractions contractions = contractionsOf(program);
  if (points.empty() || operands.states.size() != stateCount * points.size() ||
      (!contractions.nodes.empty() && !operands.contraction)) {
    return std::nullopt;
  }
  const std::size_t inputCount = program.inputs().size();
  const std::size_t outputs = program.outputs().size();
  // what a record has of a point: its inputs, the values of the contractions, and the states before
  std::vector<double> reads = inputs;
  const auto formed = contractionValues(
      program, contractions, points.size(), grids, [&](auto tag, std::vector<double>& results) {
        return std::make_unique<ValuesTileIo<decltype(tag)>>(inputs,
                                                             inputCount,
                                                             points.size(),
                                                             results,
                                                             contractions.nodes.size(),
                                                             nullptr,
                                                             &points,
                                                             &operands.contraction);
      });
  reads.insert(reads.end(), formed.begin(), formed.end());
  reads.insert(reads.end(), operands.states.begin(), operands.states.end());
  const auto makeIo = [&](auto tag) {
    using T = decltype(tag);
    return [&](std::vector<double>& results) -> std::unique_ptr<TileIo<T>> {
      return std::make_unique<ValuesTileIo<T>>(inputs,
                                               inputCount,
                                               points.size(),
                                               results,
                                               outputs,
                                               &operands.states,
                                               &points,
                                               &operands.contraction);
    };
  };
  const auto makeFloat = makeIo(0.0F);
  const auto makeDouble = makeIo(0.0);
  BackendArithmetic arithmetic;
  arithmetic.stored = stored;
  arithmetic.perturbed = true;
  arithmetic.contracted = !strict;
  arithmetic.openCl = kind == BackendKind::RtcOpenCl;
  // what OpenCL asks for in binary32, 2.5 and 3 ulp, unless its build asks for more
  arithmetic.quotientUlps = kind == BackendKind::RtcOpenCl && !strict ? 3 : 0;
  return compareAt(program, grids, pool, reads, backend, makeFloat, makeDouble, arithmetic);
}

bool samePoints(const Binding& binding,
                const KernelArgs* args,
                std::uint64_t identity,
                std::size_t point) {
  if (args == nullptr) {
    return true;
  }
  if (args->identity != nullptr) {
    return args->identity(args->identityContext, point) == identity;
  }
  if (args->fixedPoints) {
    return true;
  }
  for (std::size_t i = 0; i < args->inputCount && i < binding.inputs().size(); ++i) {
    const auto& view = binding.inputs()[i].view;
    // one value for all points moves no point
    const bool single =
        view.has_value() && (view->uniform || (view->byteStride == 0 && view->index == nullptr &&
                                               view->pointStride == 0));
    if (args->inputs != nullptr && args->inputs[i] != nullptr && !single) {
      return false;
    }
  }
  for (std::size_t o = 0; o < args->outputCount; ++o) {
    if (args->outputs != nullptr && args->outputs[o] != nullptr) {
      return false;
    }
  }
  return true;
}

std::vector<double> interpretValues(const Program& program,
                                    GridStore& grids,
                                    const std::vector<double>& inputs,
                                    std::size_t points,
                                    std::map<std::size_t, std::vector<std::uint8_t>>* branches,
                                    const std::vector<double>* states,
                                    bool raise) {
  const SubnormalNumbers subnormal;
  const std::size_t outputs = program.outputs().size();
  const auto ids = internGrids(program, grids);
  const StoreArrays arrays(program, ids, grids, raise);
  // the checks of the program report through the arrays too, where it samples no grid
  const GridArrays* sampled = ids.empty() && program.checks().empty() ? nullptr : &arrays;
  const LoweredProgram lowered = lower(program, LowerOptions{});
  InterpreterOptions options;
  options.branches = branches;
  std::vector<double> results;
  const auto run = [&](auto tag) {
    using T = decltype(tag);
    const auto makeIo = [&](std::vector<double>& values) {
      return std::make_unique<ValuesTileIo<T>>(
          inputs, program.inputs().size(), points, values, outputs, states);
    };
    interpretAt<T>(program, lowered, sampled, points, options, makeIo, results);
  };
  if (lowered.dataType() == ComputeType::F32) {
    run(0.0F);
  } else {
    run(0.0);
  }
  return results;
}

void scanValues(const Program& program,
                std::size_t first,
                std::size_t count,
                const std::function<std::uint64_t(std::size_t)>& identity,
                const std::vector<std::vector<double>>& outputs,
                const std::vector<double>& groups,
                CallPool& pool) {
  const auto group = std::find_if(program.inputs().begin(),
                                  program.inputs().end(),
                                  [](const VarSpec& input) { return input.name == "group"; });
  const auto groupColumn = static_cast<std::size_t>(group - program.inputs().begin());
  if (outputs.size() != program.outputs().size() ||
      (group != program.inputs().end() && groups.size() < count)) {
    return;
  }
  scanCall(
      program,
      first,
      count,
      identity,
      [&](std::size_t from, std::size_t n, double* dst) {
        for (std::size_t o = 0; o < outputs.size(); ++o) {
          if (outputs[o].size() < count) {
            return false;
          }
          std::copy_n(
              outputs[o].begin() + static_cast<std::ptrdiff_t>(from - first), n, dst + o * n);
        }
        return true;
      },
      [&](std::size_t from, std::size_t n, double* dst) {
        if (group != program.inputs().end()) {
          std::copy_n(
              groups.begin() + static_cast<std::ptrdiff_t>(from - first), n, dst + groupColumn * n);
        }
      },
      pool);
}

bool GridRecord::Axis::operator==(const Axis& other) const {
  const auto bits = [](double value) {
    std::uint64_t word = 0;
    std::memcpy(&word, &value, sizeof(word));
    return word;
  };
  return file.dimension == other.file.dimension && file.units == other.file.units &&
         file.positive == other.file.positive && file.standardName == other.file.standardName &&
         bits(min) == bits(other.min) && bits(spacing) == bits(other.spacing) &&
         knots == other.knots && bits(max) == bits(other.max) && nodes == other.nodes &&
         slices == other.slices;
}

bool GridRecord::operator==(const GridRecord& other) const {
  return grid == other.grid && path == other.path && inlined == other.inlined &&
         sha256 == other.sha256 && variable == other.variable && components == other.components &&
         axes == other.axes;
}

std::vector<GridRecord> gridRecordsOf(const Program& program, GridStore& grids) {
  std::vector<GridRecord> records;
  const auto ids = internGrids(program, grids);
  for (std::size_t g = 0; g < program.grids().size(); ++g) {
    if (ids[g] == NoStoreGrid) {
      continue;
    }
    const auto& desc = program.grids()[g];
    const reader::datafield::Grid& grid = grids.get(ids[g]);
    GridRecord record;
    record.grid = desc.name.empty() ? desc.path : desc.name;
    record.path = desc.path;
    record.inlined = desc.kind == reader::datafield::GridKind::Inline;
    record.sha256 = grids.fileHash(ids[g]);
    record.variable = desc.variable;
    record.components = desc.componentNames;
    reader::datafield::GridGeometry geometry;
    grid.geometry(geometry);
    const auto files = grid.axisInfo();
    for (std::size_t d = 0; d < geometry.dimensions; ++d) {
      GridRecord::Axis axis;
      if (d < files.size()) {
        axis.file = files[d];
      }
      axis.min = geometry.min[d];
      axis.spacing = geometry.delta[d];
      axis.nodes = geometry.num[d];
      if (desc.axisOf(d) == reader::datafield::AxisKind::Knots) {
        const auto* view = grid.arrayView();
        axis.knots = true;
        axis.spacing = 0.0;
        if (view != nullptr && view->knots[d] != nullptr && view->num[d] > 0) {
          axis.max = view->knots[d][view->num[d] - 1];
        }
      }
      if (desc.timeAxis.has_value() && static_cast<std::size_t>(*desc.timeAxis) == d) {
        axis.slices = grids.timeSlicesOf(ids[g]);
      }
      record.axes.push_back(axis);
    }
    records.push_back(std::move(record));
  }
  return records;
}

std::vector<GridClamps> clampsAt(const Program& program,
                                 GridStore& grids,
                                 const std::vector<double>& inputs,
                                 std::size_t points) {
  // the lookups the program evaluates, and whether a coordinate reads a contraction
  const Arena& arena = program.arena();
  std::vector<NodeId> stack = program.roots();
  for (const auto& state : program.state()) {
    stack.push_back(state.root);
  }
  for (const auto& check : program.checks()) {
    stack.push_back(check.root);
  }
  std::vector<char> seen(arena.size(), 0);
  std::vector<NodeId> lookups;
  bool contracts = false;
  std::vector<NodeId> kids;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || seen[static_cast<std::size_t>(id)] != 0) {
      continue;
    }
    seen[static_cast<std::size_t>(id)] = 1;
    const Node& node = arena[id];
    if (node.kind == Kind::Lookup) {
      lookups.push_back(id);
    }
    contracts = contracts || node.kind == Kind::Contract;
    arena.children(id, kids);
    stack.insert(stack.end(), kids.begin(), kids.end());
  }
  if (lookups.empty() || contracts || points == 0) {
    return {};
  }
  std::sort(lookups.begin(), lookups.end());

  // a program of the coordinates of every lookup, on the inputs of the program, and on its states
  // where `inputs` has them after the inputs
  const bool withStates =
      !program.state().empty() &&
      inputs.size() == (program.inputs().size() + program.state().size()) * points;
  if (!program.state().empty() && !withStates) {
    return {};
  }
  Program probe;
  probe.setComputeType(program.computeType());
  for (const auto& input : program.inputs()) {
    probe.addInput(input.name, input.type);
  }
  if (withStates) {
    for (const auto& state : program.state()) {
      probe.addInput(state.name, reader::scripting::DataType::F64);
    }
  }
  std::vector<NodeId> coordinates;
  for (const NodeId lookup : lookups) {
    const Node& node = arena[lookup];
    const NodeId* args = arena.args(node);
    coordinates.insert(coordinates.end(), args, args + node.argCount);
  }
  // and where the program uses each sample: one beyond the volume counts only there (Branches.h)
  std::vector<NodeId> conditions;
  for (std::size_t id = 0; id < seen.size(); ++id) {
    const Node& node = arena[static_cast<NodeId>(id)];
    if (seen[id] != 0 && node.kind == Kind::PW && node.fn == Fn::Select) {
      conditions.push_back(node.a);
    }
  }
  std::vector<NodeId> wanted = coordinates;
  wanted.insert(wanted.end(), conditions.begin(), conditions.end());
  const auto imported = importNodes(probe, program, wanted);
  for (std::size_t c = 0; c < coordinates.size(); ++c) {
    probe.addOutput("c" + std::to_string(c), reader::scripting::DataType::F64, imported[c]);
  }
  std::unordered_map<NodeId, NodeId> conditionIn;
  for (std::size_t c = 0; c < conditions.size(); ++c) {
    conditionIn.emplace(conditions[c], imported[coordinates.size() + c]);
  }
  Reach reach(
      program,
      probe.arena(),
      [&](NodeId condition) { return conditionIn.at(condition); },
      ValueType::Real);
  for (std::size_t l = 0; l < lookups.size(); ++l) {
    const NodeId used =
        reach.masked(lookups[l], probe.arena().konst(1.0), probe.arena().konst(0.0));
    probe.addOutput("u" + std::to_string(l), reader::scripting::DataType::F64, used);
  }
  const auto values = interpretValues(probe, grids, inputs, points);

  // their sides, by the geometry of the arrays the kernels sample, as Expand.cpp locates them
  const auto ids = internGrids(program, grids);
  std::vector<GridClamps> clamps(program.grids().size());
  std::size_t c = 0;
  for (std::size_t l = 0; l < lookups.size(); ++l) {
    const NodeId lookup = lookups[l];
    const double* used = values.data() + (coordinates.size() + l) * points;
    const Node& node = arena[lookup];
    const auto grid = static_cast<std::size_t>(node.grid);
    const reader::datafield::ArrayView* view = grids.get(ids.at(grid)).arrayView();
    auto& axes = clamps[grid].axes;
    axes.resize(std::max<std::size_t>(axes.size(), node.argCount));
    for (std::int32_t d = 0; d < node.argCount; ++d, ++c) {
      auto& sides = axes[static_cast<std::size_t>(d)];
      sides.resize(points, 0);
      if (view == nullptr) {
        continue;
      }
      const auto axis = static_cast<std::size_t>(d);
      const double top = static_cast<double>(view->num[axis]) - 1.0;
      const double* knots = view->knots[axis];
      for (std::size_t k = 0; k < points; ++k) {
        const double x = values[c * points + k];
        if (used[k] == 0.0) {
          continue;
        }
        if (knots != nullptr) {
          // an axis of knots: beyond its first and its last knot
          if (std::isnan(x)) {
            sides[k] |= GridClamps::Undefined;
          } else if (x < knots[0]) {
            sides[k] |= GridClamps::Below;
          } else if (view->num[axis] > 0 && x > knots[view->num[axis] - 1]) {
            sides[k] |= GridClamps::Above;
          }
          continue;
        }
        const double raw = (x - view->min[axis]) * view->deltaInv[axis];
        if (std::isnan(raw)) {
          sides[k] |= GridClamps::Undefined;
        } else if (raw < 0.0 && view->before[axis] == 0) {
          sides[k] |= GridClamps::Below;
        } else if (raw > top && view->after[axis] == 0) {
          sides[k] |= GridClamps::Above;
        }
      }
    }
  }
  return clamps;
}

CallPool devicePool(std::size_t first,
                    std::size_t count,
                    const std::function<std::uint64_t(std::size_t)>& identity,
                    bool globalIdentities,
                    std::size_t size) {
  CallPool pool = poolOf(first, count, size, identity);
  pool.scope.globalIdentities = globalIdentities;
  return pool;
}

std::vector<std::size_t> internGrids(const Program& program, GridStore& grids) {
  std::vector<std::size_t> ids;
  ids.reserve(program.grids().size());
  bool sampled = false;
  for (const auto& desc : program.grids()) {
    // data on the mesh is bound per cell by the consumer, through input channels; the store has
    // nothing of it to open (NoStoreGrid), and no lookup reads it
    if (!reader::datafield::sampledAtCoordinates(desc.kind)) {
      ids.push_back(NoStoreGrid);
      continue;
    }
    ids.push_back(grids.intern(desc));
    sampled = true;
  }
  if (sampled) {
    // a no-op for grids that are open and sized already (GridStore::load())
    grids.load();
  }
  // a file that names its components otherwise than the program, which reads them by position:
  // once per grid and names
  static std::mutex mutex;
  static std::set<std::string> warned;
  for (std::size_t grid = 0; grid < ids.size(); ++grid) {
    if (ids[grid] == NoStoreGrid) {
      continue;
    }
    const auto& desc = program.grids()[grid];
    const std::string warning = reader::datafield::componentNamesWarning(
        desc.componentNames, grids.get(ids[grid]).componentNamesInFile());
    if (warning.empty()) {
      continue;
    }
    const std::lock_guard lock(mutex);
    if (warned.insert(desc.sourceKey() + '\x1d' + warning).second) {
      const std::string message = "expr: the grid of the variable " + desc.variable + " in " +
                                  desc.path + " -- " + warning + ". Is that what the file holds?";
      logWarning() << message.c_str();
    }
  }
  return ids;
}

bool KnownGrids::complete() const {
  return std::none_of(
      arrays.begin(), arrays.end(), [](const auto* array) { return array == nullptr; });
}

std::function<const reader::datafield::ArrayView*(GridId)> KnownGrids::view() const {
  return [known = arrays](GridId grid) { return known.at(static_cast<std::size_t>(grid)); };
}

KnownGrids loadKnownGrids(const Program& program, GridStore& grids, std::size_t mostValues) {
  const auto unknownFor = [&](const reader::datafield::GridDesc& desc) -> std::string {
    if (!reader::datafield::sampledAtCoordinates(desc.kind)) {
      return "it is data on the mesh";
    }
    if (desc.timeDependent()) {
      return "it is time-dependent";
    }
    std::error_code error;
    if (!desc.path.empty() && !std::filesystem::exists(desc.path, error)) {
      return "its file does not exist";
    }
    const auto values = reader::datafield::fileValuesOf(desc);
    if (values.has_value() && *values > mostValues) {
      return "it has " + std::to_string(*values) + " values";
    }
    return {};
  };

  KnownGrids known;
  std::vector<std::size_t> ids;
  for (const auto& desc : program.grids()) {
    known.unknown.push_back(unknownFor(desc));
    ids.push_back(known.unknown.back().empty() ? grids.intern(desc) : NoStoreGrid);
  }
  grids.load();
  for (const std::size_t id : ids) {
    known.arrays.push_back(id == NoStoreGrid ? nullptr : grids.get(id).arrayView());
  }
  return known;
}

const char* name(BackendKind kind) {
  switch (kind) {
  case BackendKind::Interpreter:
    return "interpreter";
  case BackendKind::RtcCpu:
    return "rtc-cpu";
  case BackendKind::RtcCuda:
    return "rtc-cuda";
  case BackendKind::RtcHip:
    return "rtc-hip";
  case BackendKind::RtcOpenCl:
    return "rtc-opencl";
  case BackendKind::Texture:
    return "texture";
  case BackendKind::Distributed:
    return "distributed";
  }
  return "unknown";
}

std::unique_ptr<Kernel> makeKernel(const Program& program,
                                   Binding& binding,
                                   GridStore& grids,
                                   const BackendOptions& options) {
  // for the constants in the text of a kernel
  const SubnormalNumbers subnormal;
  // A kernel is called whenever its consumer runs it. One that keeps to an interval of the program
  // makes it of the parts it calls (stepsOf(), outputsOfStates()), which have none.
  if (program.callInterval().has_value()) {
    throw std::invalid_argument("the program is to be called every " +
                                std::to_string(*program.callInterval()) +
                                ", which its consumer does not keep to");
  }
  // The grids before any kernel: every backend samples them as they lie in the store, the device
  // backends from copies they make of them, and all check them against the program first.
  const auto ids = internGrids(program, grids);
  if (!ids.empty()) {
    checkGrids(program, grids, ids);
  }
  switch (options.preferred) {
  case BackendKind::Interpreter:
    return recorded(
        makeInterpreter(program, binding, grids, ids, options), program, binding, grids);
  case BackendKind::RtcCpu: {
    LoweredProgram lowered = lower(program, options.lowering);
    const ComputeType dataType = lowered.dataType();
    auto kernel = makeRtcCpuKernel(program, binding, std::move(lowered), options, &grids, ids);
    if (kernel != nullptr) {
      return checked(std::move(kernel), program, binding, grids, ids, dataType);
    }
    if (!options.allowFallback) {
      logError() << "expr: the compiled CPU backend is unusable and fallback was disabled.";
      return nullptr;
    }
    return recorded(
        makeInterpreter(program, binding, grids, ids, options), program, binding, grids);
  }
  case BackendKind::RtcCuda:
  case BackendKind::RtcHip:
  case BackendKind::RtcOpenCl: {
    // with products contracted into sums, but where the kernel or the run asks for arithmetic as
    // written
    BackendOptions device = options;
    device.lowering.contract = !options.strict && !scriptSettings().strict;
    LoweredProgram lowered = lower(program, device.lowering);
    auto kernel = makeRtcGpuKernel(program,
                                   binding,
                                   std::move(lowered),
                                   device,
                                   options.preferred == BackendKind::RtcCuda  ? GpuTarget::Cuda
                                   : options.preferred == BackendKind::RtcHip ? GpuTarget::Hip
                                                                              : GpuTarget::OpenCl,
                                   grids,
                                   ids);
    if (kernel != nullptr) {
      return kernel;
    }
    if (!options.allowFallback) {
      logError() << "expr: backend" << name(options.preferred)
                 << "is unusable and fallback was disabled.";
      return nullptr;
    }
    // The device path declines for reasons the model author can act on -- a
    // grid without an array, a computed column, a host pointer -- and
    // makeRtcGpuKernel has already named which. Trying the compiled CPU kernel
    // before the interpreter, because most of those reasons do not apply to it.
    LoweredProgram cpuLowering = lower(program, options.lowering);
    const ComputeType dataType = cpuLowering.dataType();
    auto cpu = makeRtcCpuKernel(
        program, binding, std::move(cpuLowering), forFallback(options), &grids, ids);
    if (cpu != nullptr) {
      return checked(std::move(cpu), program, binding, grids, ids, dataType);
    }
    return recorded(makeInterpreter(program, binding, grids, ids, forFallback(options)),
                    program,
                    binding,
                    grids);
  }
  case BackendKind::Texture:
    return makeTextureKernel(program, binding, grids);
  case BackendKind::Distributed:
    return makeDistributedKernel(program, binding, grids);
  }
  logError() << "expr: unknown backend requested.";
  return nullptr;
}

std::unique_ptr<Kernel>
    makeTextureKernel(const Program& /*program*/, Binding& /*binding*/, GridStore& /*grids*/) {
  // See the deferral note in Backend.h: fp32-only with interpolation weights
  // quantised to 8-9 subpixel bits, which breaks CPU/GPU reproducibility.
  logError() << "expr: the texture backend is not implemented.";
  return nullptr;
}

std::unique_ptr<Kernel>
    makeDistributedKernel(const Program& /*program*/, Binding& /*binding*/, GridStore& /*grids*/) {
  // See the deferral note in Backend.h: needs the sub-box/halo analysis on
  // Lookup coordinate arguments before it can be correct.
  logError() << "expr: the distributed backend is not implemented.";
  return nullptr;
}

} // namespace seissol::expr
