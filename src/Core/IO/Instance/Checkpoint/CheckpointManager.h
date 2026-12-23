// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_
#define SEISSOL_SRC_CORE_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>
#include <map>
#include <string>
#include <utils/logger.h>

namespace seissol::io::reader::file {
class Hdf5Reader;
} // namespace seissol::io::reader::file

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
};

struct CheckpointStorage {
  std::string name;
  std::size_t cells{};
  std::vector<std::size_t> ids;
  std::vector<CheckpointVariable> variables;
};

class CheckpointManager {
  public:
  /// The version of the format of a checkpoint, which docs/checkpointing.rst describes. Checkpoints
  /// of before the versions state none.
  static constexpr std::size_t FormatVersion = 1;

  /// The configuration of the data to checkpoint, the one of the run: the datasets hold its reals,
  /// and its name is stored with them.
  void setConfig(ConfigId config) { config_ = config; }

  /// The simulations of the run. Together with the ones a cell of the configuration fuses, they
  /// decide which copy of a cell or face a data point is, and so a checkpoint restarts the
  /// simulations it was written with only.
  void setSimulations(std::size_t simulationCount) { simulationCount_ = simulationCount; }

  /// The number of the friction law of the run; a checkpoint of another one restarts it only as
  /// far as both have the same variables.
  void setFrictionLaw(std::size_t frictionLaw) { frictionLaw_ = frictionLaw; }

  void registerStorage(const std::string& name,
                       initializer::Storage& storage,
                       const std::vector<std::size_t>& ids) {
    dataRegistry_[&storage].name = name;
    dataRegistry_[&storage].cells = storage.size(Ghost);
    dataRegistry_[&storage].ids = ids;
  }

  template <typename StorageT>
  void registerData(const std::string& name, initializer::Storage& storage) {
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
      dataRegistry_[&storage].variables.emplace_back(
          CheckpointVariable{name, storage.template var<StorageT>(), datatype, datatype, {}, {}});
    });
  }

  template <typename S, typename T>
  void registerTransformedData(const std::string& name,
                               initializer::Storage& storage,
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

  template <std::size_t Pad, std::size_t Nopad, typename T, std::size_t Npad>
  void registerPaddedData(const std::string& name,
                          initializer::Storage& storage,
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
  /// Whether this build and this run can read what the open checkpoint states about its data.
  void checkFormat(reader::file::Hdf5Reader& reader) const;

  /// Whether the open checkpoint holds the coefficients of the basis that this build computes in.
  static void checkBasis(reader::file::Hdf5Reader& reader);

  /// Whether the open checkpoint was written in a configuration, and by a run of simulations, whose
  /// data this run can start from.
  void checkConfig(reader::file::Hdf5Reader& reader) const;

  /// The type of what a cell holds of a variable: `count` values of `type`, as one array whose
  /// leading extent is that count, so that a checkpoint records how many values a cell holds.
  static std::shared_ptr<datatype::Datatype>
      perCellDatatype(const std::shared_ptr<datatype::Datatype>& type, std::size_t count);

  std::map<void*, CheckpointStorage> dataRegistry_;
  ConfigId config_{};
  std::size_t simulationCount_{1};
  std::size_t frictionLaw_{0};
};

} // namespace seissol::io::instance::checkpoint

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_
