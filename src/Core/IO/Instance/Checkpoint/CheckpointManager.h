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
#include "Core/Common/ConfigValue.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"

#include <cassert>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::reader::file {
class Hdf5Reader;
} // namespace seissol::io::reader::file

namespace seissol::io::writer {
class Writer;
} // namespace seissol::io::writer

namespace seissol::io::instance::checkpoint {

/// A variable in a checkpoint: the name of its dataset, the place of its values (those of the first
/// cell or face of a CheckpointStorage, which the ones of the others follow), and the type of all
/// that a cell holds of it.
struct CheckpointVariable {
  std::string name;
  /// where the values of each part of the cells start (see CheckpointStorage)
  std::vector<void*> data;
  std::shared_ptr<datatype::Datatype> datatype;
};

/// The cells (or faces) of a storage that compute in one configuration, or in a companion of it,
/// which holds them alike (see groupedByBase).
struct CheckpointStorage {
  /// Those of one of these configurations.
  struct Part {
    // the first layer of the configuration; its other ones follow it in the memory (see Storage)
    initializer::Layer* firstLayer{nullptr};
    std::size_t cells{};
  };

  const initializer::Storage* storage{nullptr};
  std::string name;
  /// the base of the configurations
  ConfigId config{};
  std::vector<Part> parts;
  /// the IDs of the cells, one part after the other
  std::vector<std::size_t> ids;
  std::vector<CheckpointVariable> variables;
};

/// Writes and reads the checkpoints of a run. They hold the variables that the parts of the run
/// register, with the IDs of the cells and faces, by which a run finds its data with any partition
/// of the mesh.
class CheckpointManager {
  public:
  /// The version of the format of a checkpoint, which docs/checkpointing.rst describes. Checkpoints
  /// of before the versions state none.
  static constexpr std::size_t FormatVersion = 1;

  /// The configurations of the run. The datasets of the cells of each hold its reals, and the names
  /// of all are stored with them, but for the companions, whose cells are among those of their
  /// base.
  void setConfigs(const std::vector<ConfigId>& configs) { configs_ = configs; }

  /// The simulations of the run. Together with the ones a cell of a configuration fuses, they
  /// decide which copy of a cell or face a data point is, and so a checkpoint restarts the
  /// simulations it was written with only.
  void setSimulations(std::size_t simulationCount) { simulationCount_ = simulationCount; }

  /// The number of the friction law of the run; a checkpoint of another one restarts it only as
  /// far as both have the same variables.
  void setFrictionLaw(std::size_t frictionLaw) { frictionLaw_ = frictionLaw; }

  /// Registers the cells (or faces) of a storage, with the ID of each in all layers but the ghost
  /// ones, one layer after the other. The order in which the storages and their variables are
  /// registered has to be the same on all ranks, which write and read them together.
  void registerStorage(const std::string& name,
                       initializer::Storage& storage,
                       const std::vector<std::size_t>& ids);

  /// Registers a variable of a registered storage, in all configurations of the run that `holds` is
  /// true for (which gets the configuration as a type, and says the same of its companions).
  template <typename StorageT, typename HoldsT>
  void registerData(const std::string& name, initializer::Storage& storage, const HoldsT& holds) {
    const auto& info = storage.template info<StorageT>();
    // The values of all layers of a configuration go into one dataset, of the type it holds them
    // in. A variable added with a count holds that many values for every cell, one after the other
    // (see Storage::add), and the dataset holds them as one value per cell all the same.
    for (auto& ckpStorage : storages_) {
      if (ckpStorage.storage != &storage) {
        continue;
      }
      CheckpointVariable variable{.name = name, .data = {}, .datatype = nullptr};
      for (const auto& part : ckpStorage.parts) {
        const auto config = part.firstLayer->getIdentifier().config;
        dispatchConfig(config, [&](auto cfg) {
          if (!holds(cfg)) {
            return;
          }
          if (info.mask != initializer::LayerMask(Ghost)) {
            logError() << "Invalid layer mask for a checkpointing variable (i.e.: NYI).";
          }
          using ValueT = initializer::StorageType<StorageT, decltype(cfg)>;
          const auto datatype = perCellDatatype(datatype::inferDatatype<ValueT>(), info.count);
          if (variable.datatype != nullptr && variable.datatype->size() != datatype->size()) {
            logError() << "Internal error: the configuration" << configName(configValue(config))
                       << "does not hold" << name << "as its companions do.";
          }
          variable.datatype = datatype;
          variable.data.push_back(part.firstLayer->template var<StorageT>(cfg));
        });
      }
      if (variable.datatype != nullptr) {
        assert(variable.data.size() == ckpStorage.parts.size());
        ckpStorage.variables.push_back(std::move(variable));
      }
    }
  }

  /// Registers a variable of a registered storage, in all configurations of the run.
  template <typename StorageT>
  void registerData(const std::string& name, initializer::Storage& storage) {
    registerData<StorageT>(name, storage, [](auto /*cfg*/) { return true; });
  }

  /// The function that makes the write plans of the checkpoints (see writer::ScheduledWriter): each
  /// is a file of its own, with all that is registered when this is called.
  std::function<writer::Writer(const std::string&, std::size_t, double)> makeWriter();

  /// Reads the checkpoint `file` into the registered storages, and returns its time in s.
  /// Collective. What the checkpoint lacks keeps its value; data that do not fit end the program.
  double loadCheckpoint(const std::string& file);

  private:
  /// Whether this build and this run can read what the open checkpoint states about its data.
  void checkFormat(reader::file::Hdf5Reader& reader) const;

  /// Whether the open checkpoint holds the coefficients of the basis that this build computes in.
  static void checkBasis(reader::file::Hdf5Reader& reader);

  /// Whether the open checkpoint was written in configurations, and by a run of simulations, whose
  /// data this run can start from.
  void checkConfigs(reader::file::Hdf5Reader& reader) const;

  /// The type of what a cell holds of a variable: `count` values of `type`, as one array whose
  /// leading extent is that count, so that a checkpoint records how many values a cell holds.
  static std::shared_ptr<datatype::Datatype>
      perCellDatatype(const std::shared_ptr<datatype::Datatype>& type, std::size_t count);

  std::vector<CheckpointStorage> storages_;
  std::vector<ConfigId> configs_;
  std::size_t simulationCount_{1};
  std::size_t frictionLaw_{0};
};

} // namespace seissol::io::instance::checkpoint

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_CHECKPOINT_CHECKPOINTMANAGER_H_
