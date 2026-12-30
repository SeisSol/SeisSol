// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EasiReader.h"

#include "Core/Data/DataTable.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/Parallel/OpenMP.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <easi/Component.h>
#include <easi/Query.h>
#include <easi/ResultAdapter.h>
#include <easi/YAMLParser.h>
#include <easi/util/Slice.h>
#include <easi/util/Vector.h>
#include <exception>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef USE_ASAGI
// completes the type of the reader of ASAGI files, as the destructor of the pointer that holds it
// needs
#include <easi/util/AsagiReader.h> // IWYU pragma: keep
#else
// Without ASAGI, the reader of ASAGI files the parser takes is never made; the empty class
// completes its type, as the destructor of the pointer that holds it needs (as in
// Features/InitialConditions/EasiFields.cpp).
namespace easi {
class AsagiReader {};
} // namespace easi
#endif

// From easi 1.5.0 on, the dimensions of a model have names, and a model may depend on the time
// (see Features/InitialConditions/EasiFields.cpp); before, they are the three x, y, z.
#if defined(EASI_VERSION_MAJOR) && (EASI_VERSION_MAJOR > 1 || EASI_VERSION_MINOR >= 5)
#define SEISSOL_EASI_NAMED_DIMENSIONS
#endif

namespace seissol::data {

namespace {

/// The points of a query that are read at once: a batch-computed column is asked once per chunk.
constexpr std::size_t QueryChunkSize = 4096;

#ifdef EASI_CONCURRENT_EVALUATION
// Several threads may evaluate a model at once: each takes batches of the points, whose values stay
// in its cache. So everything runs in parallel, also the components that use one thread.
constexpr bool ConcurrentBatches = true;
constexpr std::size_t BatchSize = 2048;
#else
// One batch after the other, and only the components that use several threads by themselves run in
// parallel. easi counts the coordinates of its points with 32 bits, and they are copied as double.
constexpr bool ConcurrentBatches = false;
constexpr std::size_t BatchSize = std::size_t{1} << 20;
#endif

/// The threads that evaluate batches at once. ASAGI knows the threads that opened its files, and
/// only those may read from them.
std::size_t batchThreads([[maybe_unused]] const easi::AsagiReader* asagiReader) {
  const std::size_t threads = ConcurrentBatches ? OpenMP::threadCount() : 1;
#ifdef USE_ASAGI
  if (asagiReader != nullptr && asagiReader->numberOfThreads() > 0) {
    return std::min(threads, std::size_t{asagiReader->numberOfThreads()});
  }
#endif
  return threads;
}

/// Calls function(first, count) for chunks of the points [0, size), with the given number of
/// threads. An exception must not leave a parallel region: that of the first chunk with one is
/// thrown after it.
template <typename F>
void forChunks(std::size_t size, std::size_t chunkSize, std::size_t threads, const F& function) {
  if (threads <= 1) {
    // no parallel region: the function may have ones of its own
    for (std::size_t first = 0; first < size; first += chunkSize) {
      function(first, std::min(chunkSize, size - first));
    }
    return;
  }

  const std::size_t chunks = (size + chunkSize - 1) / chunkSize;
  std::exception_ptr error;
  std::size_t errorChunk = chunks;
#pragma omp parallel for schedule(dynamic) num_threads(threads)
  for (std::size_t chunk = 0; chunk < chunks; ++chunk) {
    const std::size_t first = chunk * chunkSize;
    try {
      function(first, std::min(chunkSize, size - first));
    } catch (...) {
#pragma omp critical(seissol_easi_reader_error)
      {
        if (chunk < errorChunk) {
          error = std::current_exception();
          errorChunk = chunk;
        }
      }
    }
  }
  if (error) {
    std::rethrow_exception(error);
  }
}

/// What easi throws as it evaluates a model.
class EvaluationError : public std::runtime_error {
  using std::runtime_error::runtime_error;
};

template <typename T>
void readRangeAs(const DataEntry& entry, std::size_t first, std::size_t count, double* out) {
  std::vector<T> values(count);
  entry.getValues<T>(first, count, values.data());
  for (std::size_t i = 0; i < count; ++i) {
    out[i] = static_cast<double>(values[i]);
  }
}

/// The values of [first, first + count) of `entry`, converted to double.
void readRange(const DataEntry& entry, std::size_t first, std::size_t count, double* out) {
  switch (entry.datatype) {
  case DataType::F32:
    readRangeAs<float>(entry, first, count, out);
    return;
  case DataType::F64:
    entry.getValues<double>(first, count, out);
    return;
  case DataType::I32:
    readRangeAs<std::int32_t>(entry, first, count, out);
    return;
  case DataType::I64:
    readRangeAs<std::int64_t>(entry, first, count, out);
    return;
  }
}

// helper class to be independent from adapting single structs/arrays only
class MixedResultsAdapter : public easi::ResultAdapter {
  public:
  MixedResultsAdapter(const std::vector<DataEntry>& entries,
                      const std::vector<std::string>& provided)
      : entries_(entries) {

    std::unordered_map<std::string, bool> providedMap;
    for (const auto& provide : provided) {
      providedMap[provide] = true;
    }

    for (std::size_t i = 0; i < entries.size(); ++i) {
      if (entries[i].direction != Direction::In) {
        indices_[entries[i].name] = i;
        if (!providedMap.contains(entries[i].name)) {
          logError() << "Easi script output parameter not found:" << entries[i].name;
        }
      }
    }
  }

  MixedResultsAdapter(std::size_t base,
                      const std::vector<DataEntry>& entries,
                      const std::vector<std::size_t>& indices)
      : base_(base), entries_(entries) {
    for (const auto& i : indices) {
      indices_[entries[i].name] = i;
    }
  }

  ~MixedResultsAdapter() override = default;

  /// The adapter for the points from `base` on.
  [[nodiscard]] MixedResultsAdapter startingAt(std::size_t base) const {
    auto adapter = *this;
    adapter.base_ = base;
    return adapter;
  }

  void set(const std::string& parameter,
           const easi::Vector<unsigned>& index,
           const easi::Slice<double>& value) override {
    // a model may supply more than the table asks for -- the plasticity in the file of the
    // material, or the parameters of another source time function of a fault -- as the adapters of
    // easi allow
    const auto found = indices_.find(parameter);
    if (found == indices_.end()) {
      return;
    }
    const auto& entry = entries_[found->second];

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < value.size(); ++i) {
      const auto localIndex = base_ + index(i);
      entry.setValueAs(localIndex, value(i));
    }
  }
  [[nodiscard]] bool isSubset(const std::set<std::string>& parameters) const override {
    const auto myParams = this->parameters();
    return std::ranges::all_of(myParams,
                               [&](const auto& param) { return parameters.contains(param); });
  }
  ResultAdapter* subsetAdapter(const std::set<std::string>& subset) override {
    std::vector<std::size_t> subIndices;
    for (const auto& [_, index] : indices_) {
      if (subset.contains(entries_[index].name)) {
        subIndices.emplace_back(index);
      }
    }
    return new MixedResultsAdapter(base_, entries_, subIndices);
  }
  [[nodiscard]] unsigned numberOfParameters() const override { return indices_.size(); }
  [[nodiscard]] std::set<std::string> parameters() const override {
    std::set<std::string> params;
    for (const auto& [_, index] : indices_) {
      params.insert(entries_[index].name);
    }
    return params;
  }

  private:
  std::size_t base_{};
  const std::vector<DataEntry>& entries_;
  std::unordered_map<std::string, std::size_t> indices_;
};
} // namespace

EasiReader::~EasiReader() = default;

EasiReader::EasiReader(const std::string& script,
                       const std::vector<std::string>& inVars,
                       const EasiContext& context)
    : asagiReader_(makeAsagiReader(context)), script_(script) {
  const auto dimensionNames = std::set<std::string>(inVars.begin(), inVars.end());
  inVars_ = std::vector<std::string>(dimensionNames.begin(), dimensionNames.end());
#ifdef SEISSOL_EASI_NAMED_DIMENSIONS
  parser_ = std::make_unique<easi::YAMLParser>(dimensionNames, asagiReader_.get());
#else
  if (dimensionNames != std::set<std::string>{"x", "y", "z"}) {
    logError() << "The easi model" << script << "needs other dimensions than x, y, z, which easi"
               << "supports from version 1.5.0 on.";
  }
  parser_ = std::make_unique<easi::YAMLParser>(3, asagiReader_.get(), 'x');
#endif

  try {
    components_ = std::unique_ptr<easi::Component>(parser_->parse(script));
  } catch (const std::exception& error) {
    logError() << "Error while parsing easi file" << script << ":" << std::string(error.what());
  }

  const auto outVarsPre = components_->suppliedParameters();
  outVars_ = std::vector<std::string>(outVarsPre.begin(), outVarsPre.end());
}

EasiReader::EasiReader(std::unique_ptr<easi::Component> component,
                       std::string script,
                       const std::vector<std::string>& inVars)
    : components_(std::move(component)), script_(std::move(script)) {
  const auto dimensionNames = std::set<std::string>(inVars.begin(), inVars.end());
  inVars_ = std::vector<std::string>(dimensionNames.begin(), dimensionNames.end());
  const auto outVarsPre = components_->suppliedParameters();
  outVars_ = std::vector<std::string>(outVarsPre.begin(), outVarsPre.end());
}

std::size_t EasiReader::batchSize() { return BatchSize; }

void EasiReader::call(const DataTable& table) {
  const auto& entries = table.dataEntries();

  // a "magic" entry for easi; will _not_ be considered as input/output
  std::optional<std::size_t> groupEntry;

  std::unordered_map<std::string, std::size_t> inVarMap;
  for (std::size_t i = 0; i < inVars_.size(); ++i) {
    inVarMap[inVars_[i]] = i;
  }
  std::vector<std::size_t> inVarToEntry(inVars_.size());
  std::vector<bool> found(inVars_.size());

  for (std::size_t i = 0; i < entries.size(); ++i) {
    const auto& entry = entries[i];
    if (entry.name == "group") {
      // special behavior: group is int
      groupEntry = i;
    }
    if (inVarMap.contains(entry.name)) {
      const auto index = inVarMap.at(entry.name);
      inVarToEntry[index] = i;
      found[index] = true;
    }
  }

  for (std::size_t i = 0; i < inVars_.size(); ++i) {
    if (!found[i]) {
      logError() << "Error while loading easi script input parameters:" << inVars_[i]
                 << "not found.";
    }
  }

  if (table.numPoints() == 0) {
    return;
  }

  const MixedResultsAdapter results(entries, outVars_);

  const auto evaluateBatch = [&](std::size_t base, std::size_t size) {
    // A new query for each batch: the maps of easi put their own coordinates into it.
    easi::Query query(size, inVars_.size());

    const std::size_t readThreads = ConcurrentBatches ? 1 : OpenMP::threadCount();
    forChunks(size, QueryChunkSize, readThreads, [&](std::size_t first, std::size_t count) {
      std::vector<double> values(count);
      for (std::size_t i = 0; i < inVars_.size(); ++i) {
        readRange(entries[inVarToEntry[i]], base + first, count, values.data());
        for (std::size_t point = 0; point < count; ++point) {
          query.x(first + point, i) = values[point];
        }
      }
      if (groupEntry.has_value()) {
        readRange(entries[groupEntry.value()], base + first, count, values.data());
        for (std::size_t point = 0; point < count; ++point) {
          query.group(first + point) = static_cast<int>(values[point]);
        }
      }
    });

    auto adapter = results.startingAt(base);
    try {
      components_->evaluate(query, adapter);
    } catch (const std::exception& error) {
      throw EvaluationError(error.what());
    }
  };

  try {
    forChunks(table.numPoints(), BatchSize, batchThreads(asagiReader_.get()), evaluateBatch);
  } catch (const EvaluationError& error) {
    logError() << "Error while applying easi file" << script_ << ":" << std::string(error.what());
  }
}

} // namespace seissol::data
