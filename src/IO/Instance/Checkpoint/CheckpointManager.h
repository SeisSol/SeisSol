// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_
#define SEISSOL_SRC_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_

#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "IO/Datatype/Datatype.h"
#include "IO/Datatype/Inference.h"
#include "IO/Writer/Instructions/Data.h"
#include "Memory/Tree/LTSTree.h"
#include "Memory/Tree/Layer.h"

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::writer {
class Writer;
} // namespace seissol::io::writer

namespace seissol::io::instance::checkpoint {

struct CheckpointVariable {
  std::string name;
  void* data{nullptr};
  std::shared_ptr<datatype::Datatype> datatype;
  std::shared_ptr<datatype::Datatype> memoryDatatype;
  std::optional<std::function<void(void*, const void*)>> pack;
  std::optional<std::function<void(void*, const void*)>> unpack;
  /// A checkpoint may lack it; it then keeps what it holds.
  bool optional{false};
  /// What the values mean beyond their type, a fingerprint say: string attributes of the dataset,
  /// by name (an empty one is left out). A checkpoint is read into the variable only where `admit`
  /// accepts what it says of its values -- the values of the same attributes there, in the same
  /// order, empty where it lacks one --, which it does the same way on all ranks; else the
  /// variable keeps what it holds, as without the dataset.
  std::vector<std::pair<std::string, std::string>> meaning;
  std::function<bool(const std::vector<std::string>&)> admit;
};

struct CheckpointTree {
  std::string name;
  std::size_t cells{};
  std::vector<std::size_t> ids;
  std::vector<CheckpointVariable> variables;
};

class CheckpointManager {
  public:
  /// The configuration of the data to checkpoint, the one of the run: the datasets hold its reals,
  /// and its order is stored with them.
  void setConfig(ConfigId config) { config_ = config; }

  template <typename VarmapT>
  void registerTree(const std::string& name,
                    initializer::Storage<VarmapT>& storage,
                    const std::vector<std::size_t>& ids) {
    dataRegistry_[&storage].name = name;
    dataRegistry_[&storage].cells = storage.size(Ghost);
    dataRegistry_[&storage].ids = ids;
  }

  template <typename StorageT, typename VarmapT>
  void registerData(const std::string& name, initializer::Storage<VarmapT>& storage) {
    const auto& info = storage.template info<StorageT>();
    if (info.mask != initializer::LayerMask(Ghost)) {
      logError() << "Invalid layer mask for a checkpointing variable (i.e.: NYI).";
    }
    // The values of all layers go into one dataset, of the type the configuration holds them in.
    // A variable added with a count holds that many values for every cell, one after the other
    // (see Storage::add), and the dataset holds them as one value per cell all the same.
    dispatchConfig(config_, [&](auto cfg) {
      using ValueT = initializer::StorageType<StorageT, decltype(cfg)>;
      const auto datatype = perCellDatatype(datatype::inferDatatype<ValueT>(), info.count);
      dataRegistry_[&storage].variables.emplace_back(CheckpointVariable{
          name, storage.template var<StorageT>(), datatype, datatype, {}, {}, false, {}, {}});
    });
  }

  /// `count` values of type T per cell at `data`, laid out as the cells of `storage`, in a dataset
  /// that a checkpoint may lack -- for data whose layout is decided at run time --, with what the
  /// values mean and whether those of a checkpoint are read (see CheckpointVariable::meaning).
  template <typename T, typename VarmapT>
  void registerOptionalArray(const std::string& name,
                             initializer::Storage<VarmapT>& storage,
                             T* data,
                             std::size_t count,
                             std::vector<std::pair<std::string, std::string>> meaning = {},
                             std::function<bool(const std::vector<std::string>&)> admit = {}) {
    const auto type = std::make_shared<datatype::ArrayDatatype>(datatype::inferDatatype<T>(),
                                                                std::vector<std::size_t>{count});
    dataRegistry_[&storage].variables.emplace_back(CheckpointVariable{
        name, data, type, type, {}, {}, true, std::move(meaning), std::move(admit)});
  }

  template <typename S, typename T, typename VarmapT>
  void registerTransformedData(const std::string& name,
                               initializer::Storage<VarmapT>& storage,
                               initializer::Variable<T> var,
                               const std::function<void(void*, const void*)>& pack,
                               const std::function<void(void*, const void*)>& unpack) {
    if (var.mask != initializer::LayerMask(Ghost)) {
      logError() << "Invalid layer mask for a checkpointing variable (i.e.: NYI).";
    }
    dataRegistry_[&storage].variables.emplace_back(CheckpointVariable{name,
                                                                      storage.var(var),
                                                                      datatype::inferDatatype<S>(),
                                                                      datatype::inferDatatype<T>(),
                                                                      pack,
                                                                      unpack});
  }

  template <std::size_t Pad, std::size_t Nopad, typename T, std::size_t Npad, typename VarmapT>
  void registerPaddedData(const std::string& name,
                          initializer::Storage<VarmapT>& storage,
                          initializer::Variable<T[Npad]> var) {
    constexpr std::size_t Lines = (Npad / Pad);
    constexpr std::size_t Nnopad = Lines * Nopad;
    constexpr std::size_t Nmin = Nopad < Pad ? Nopad : Pad;
    using Tpad = T[Npad];
    using Tnopad = T[Nnopad];
    registerTransformedData<Tnopad, Tpad>(
        name,
        storage,
        var,
        [](void* nopadV, const void* padV) {
          auto* nopad = reinterpret_cast<T*>(nopadV);
          const auto* pad = reinterpret_cast<const T*>(padV);
          for (std::size_t i = 0; i < Lines; ++i) {
            std::memcpy(nopad + i * Nopad, pad + i * Pad, Nmin * sizeof(T));
            if constexpr (Pad < Nopad) {
              std::memset(nopad + i * Nopad + Pad, 0, Nopad - Pad);
            }
          }
        },
        [](void* padV, const void* nopadV) {
          const auto* nopad = reinterpret_cast<const T*>(nopadV);
          auto* pad = reinterpret_cast<T*>(padV);
          for (std::size_t i = 0; i < Lines; ++i) {
            std::memcpy(pad + i * Pad, nopad + i * Nopad, Nmin * sizeof(T));
            if constexpr (Pad > Nopad) {
              std::memset(pad + i * Pad + Nopad, 0, Pad - Nopad);
            }
          }
        });
  }

  std::function<writer::Writer(const std::string&, std::size_t, double)> makeWriter();

  double loadCheckpoint(const std::string& file);

  private:
  /// The type of what a cell holds of a variable: `count` values of `type`, as one array whose
  /// leading extent is that count, so that a checkpoint records how many values a cell holds.
  static std::shared_ptr<datatype::Datatype>
      perCellDatatype(const std::shared_ptr<datatype::Datatype>& type, std::size_t count);

  std::map<void*, CheckpointTree> dataRegistry_;
  ConfigId config_{};
};

} // namespace seissol::io::instance::checkpoint

#endif // SEISSOL_SRC_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_
