// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CheckpointManager.h"

#include "Alignment.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Typedefs.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Datatype/MPIType.h"
#include "Core/IO/Reader/Distribution.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iterator>
#include <list>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::io::instance::checkpoint {

namespace {
/// the extents of a value of the given type, outermost first; empty unless it is an array
std::vector<std::size_t> valueShape(const std::shared_ptr<datatype::Datatype>& type) {
  if (const auto array = std::dynamic_pointer_cast<datatype::ArrayDatatype>(type)) {
    return array->dimensions();
  }
  return {};
}

/// the names of configurations, as a checkpoint states them
std::string configNames(const std::vector<ConfigValue>& configs) {
  std::string names;
  for (const auto& config : configs) {
    names += (names.empty() ? "" : ";") + configName(config);
  }
  return names;
}

/// The configuration in whose group a checkpoint has the cells of the given one: a companion holds
/// them as its base does.
ConfigValue storedConfig(ConfigValue config) {
  config.variant = OperatorVariant::Standard;
  return config;
}

/// The configurations by which a checkpoint of a run in the given ones tells its cells apart.
std::vector<ConfigValue> storedConfigs(const std::vector<ConfigId>& configs) {
  std::vector<ConfigValue> values;
  for (const auto& group : groupedByBase(configs)) {
    values.push_back(storedConfig(configValue(group.front())));
  }
  return values;
}

/// The groups of a storage below "checkpoint": with several configurations in the run, the cells
/// of each are in a group named after it.
std::vector<std::string> groupsOf(const CheckpointStorage& storage, bool severalConfigs) {
  if (severalConfigs) {
    return {configName(storedConfig(configValue(storage.config))), storage.name};
  }
  return {storage.name};
}

/// The values of a variable in all cells of a storage.
std::shared_ptr<writer::DataSource> valuesOf(const CheckpointStorage& storage,
                                             const CheckpointVariable& variable) {
  if (storage.parts.size() == 1) {
    return std::make_shared<writer::WriteBuffer>(
        variable.data.front(), storage.ids.size(), variable.datatype, std::vector<std::size_t>());
  }
  // The parts do not follow each other in the memory. (They are put together where a rank has cells
  // in one of them only as well: the plans of all ranks have to be alike.)
  const auto size = variable.datatype->size();
  return std::make_shared<writer::GeneratedBuffer>(
      storage.ids.size(),
      1,
      [parts = storage.parts, data = variable.data, size](void* target) {
        auto* values = static_cast<char*>(target);
        for (std::size_t i = 0; i < parts.size(); ++i) {
          const auto* source = static_cast<const char*>(data[i]);
          const auto cells = parts[i].cells;
#pragma omp parallel for schedule(static)
          for (std::size_t cell = 0; cell < cells; ++cell) {
            std::memcpy(values + cell * size, source + cell * size, size);
          }
          values += cells * size;
        }
      },
      variable.datatype,
      std::vector<std::size_t>());
}
} // namespace

void CheckpointManager::registerStorage(const std::string& name,
                                        initializer::Storage& storage,
                                        const std::vector<std::size_t>& ids) {
  assert(ids.size() == storage.size(Ghost));
  const auto first = storages_.size();
  auto id = ids.begin();
  std::optional<ConfigId> previous;
  auto group = first;
  for (auto& layer : storage.leaves(Ghost)) {
    const auto config = layer.getIdentifier().config;
    if (previous != config) {
      // the companions of a configuration need not follow it
      const auto base = baseConfig(config);
      group = first;
      while (group < storages_.size() && storages_[group].config != base) {
        ++group;
      }
      if (group == storages_.size()) {
        storages_.push_back({.storage = &storage,
                             .name = name,
                             .config = base,
                             .parts = {},
                             .ids = {},
                             .variables = {}});
      }
      storages_[group].parts.push_back({.firstLayer = &layer, .cells = 0});
      previous = config;
    }
    auto& ckpStorage = storages_[group];
    const auto end = std::next(id, static_cast<std::ptrdiff_t>(layer.size()));
    ckpStorage.parts.back().cells += layer.size();
    ckpStorage.ids.insert(ckpStorage.ids.end(), id, end);
    id = end;
  }
}

void CheckpointManager::checkFormat(reader::file::Hdf5Reader& reader) const {
  if (!reader.hasAttribute("__version")) {
    logWarning()
        << "The checkpoint does not state the version of its format, so an earlier version "
           "of SeisSol wrote it. Reading it may fail.";
    return;
  }
  const auto version = reader.readAttributeScalar<std::size_t>("__version");
  if (version != FormatVersion) {
    logWarning() << "The format of the checkpoint has the version" << version
                 << ", but this build reads the version" << FormatVersion
                 << ". Reading it will most likely fail.";
    return;
  }

  const auto padding = reader.readAttributeScalar<std::size_t>("__padding");
  if (padding != Vectorsize) {
    // whether the sizes differ shows for each variable
    logWarning() << "The data of the checkpoint are padded to" << padding
                 << "bytes, but those of this build to" << Vectorsize
                 << ". Reading it will fail unless both give the same sizes.";
  }
  const auto frictionLaw = reader.readAttributeScalar<std::size_t>("__friction_law");
  if (frictionLaw != frictionLaw_) {
    logWarning() << "The checkpoint was written with the friction law" << frictionLaw
                 << ", but this run uses" << frictionLaw_ << ".";
  }
  const auto rule = reader.readAttributeString("__quadrature_rule");
  const auto builtRule = drQuadRuleName(builtDRQuadRule());
  if (rule != builtRule) {
    // the padded sizes may agree nonetheless
    logError() << "The checkpoint holds the fault at the points of the quadrature rule" << rule
               << ", but this build computes at those of" << builtRule << "(DR_QUAD_RULE).";
  }
}

void CheckpointManager::checkBasis(reader::file::Hdf5Reader& reader) {
  // The checkpoints of before the format versions state the number of their basis, if anything;
  // one that states none was written in the Dubiner basis.
  std::string basis(basisName(BasisType::Dubiner));
  if (reader.hasAttribute("__basis")) {
    basis = reader.hasAttribute("__version") ? reader.readAttributeString("__basis")
                                             : std::string(basisName(static_cast<BasisType>(
                                                   reader.readAttributeScalar<int>("__basis"))));
  }
  if (basis != basisName(builtBasis())) {
    logError() << "The checkpoint holds the coefficients of the basis" << basis
               << ", but this build computes in the basis" << basisName(builtBasis())
               << "; a checkpoint is read by a build of the basis it was written in.";
  }
}

void CheckpointManager::checkConfigs(reader::file::Hdf5Reader& reader) const {
  const auto configs = storedConfigs(configs_);
  std::vector<ConfigValue> configsRead;
  if (reader.hasAttribute("__config")) {
    const auto names = reader.readAttributeString("__config");
    for (const auto& name : utils::StringUtils::split(names, ';')) {
      const auto value = parseConfigName(name);
      if (!value.has_value()) {
        logError() << "The checkpoint was written in the configuration" << name
                   << ", which this version of SeisSol does not know.";
      }
      configsRead.push_back(storedConfig(value.value()));
    }
  } else {
    // a checkpoint of before the format versions states no more of its configuration than this
    auto& configRead = configsRead.emplace_back(configs.front());
    configRead.convergenceOrder = reader.readAttributeScalar<std::size_t>("__order");
    if (reader.hasAttribute("__fused")) {
      configRead.numSimulations = reader.readAttributeScalar<std::size_t>("__fused");
    }
  }

  // A cell finds its data in the group of its configuration. A run of one configuration can take
  // those of another one instead, if they fit.
  if ((configs.size() > 1 || configsRead.size() > 1) &&
      !std::ranges::is_permutation(configs, configsRead)) {
    logError() << "The checkpoint was written by a run in the configurations"
               << configNames(configsRead) << ", but this run computes in" << configNames(configs)
               << "; unless both compute in one only, they need to be the same.";
  }
  // (all configurations of a run fuse the same number of simulations)
  const auto& config = configs.front();
  const auto& configRead = configsRead.front();
  if (configs.size() == 1 && configRead.convergenceOrder != config.convergenceOrder) {
    logError() << "Convergence order does not match. Read:" << configRead.convergenceOrder;
  }
  // The data points of a cell or face are told apart by their copy, which the simulations of the
  // run and the ones a cell fuses decide; other numbers would match the data of other copies to
  // them. A checkpoint that does not state them holds one copy of the cells, which fuse the
  // simulations of the run.
  const auto simulationsRead = reader.hasAttribute("__simulations")
                                   ? reader.readAttributeScalar<std::size_t>("__simulations")
                                   : config.numSimulations;
  if (simulationsRead != simulationCount_ || configRead.numSimulations != config.numSimulations) {
    logError()
        << "The checkpoint was written by a run of" << simulationsRead << "simulations with"
        << configRead.numSimulations << "fused in a cell, but this run computes" << simulationCount_
        << "simulations with" << config.numSimulations
        << "fused in a cell; a checkpoint restarts only the simulations it was written with.";
  }
  if (configs.size() == 1 && configRead != config) {
    // another material or precision; whether the data fit shows for each variable
    logWarning() << "The checkpoint was written in the configuration" << configName(configRead)
                 << ", but this run computes in" << configName(config) << ".";
  }
}

std::shared_ptr<datatype::Datatype>
    CheckpointManager::perCellDatatype(const std::shared_ptr<datatype::Datatype>& type,
                                       std::size_t count) {
  if (count == 1) {
    return type;
  }
  // stated as one array rather than an array of arrays, so that the values of a cell have the
  // type they would have as one array variable
  if (const auto array = std::dynamic_pointer_cast<datatype::ArrayDatatype>(type)) {
    auto dimensions = array->dimensions();
    dimensions.insert(dimensions.begin(), count);
    return std::make_shared<datatype::ArrayDatatype>(array->base(), dimensions);
  }
  return std::make_shared<datatype::ArrayDatatype>(type, std::vector<std::size_t>{count});
}

std::function<writer::Writer(const std::string&, std::size_t, double)>
    CheckpointManager::makeWriter() {
  const auto storages = storages_;
  const auto configsStored = storedConfigs(configs_);
  const bool severalConfigs = configsStored.size() > 1;
  const std::string configs = configNames(configsStored);
  const std::size_t simulationCount = simulationCount_;
  const std::size_t frictionLaw = frictionLaw_;
  return [=](const std::string& prefix, std::size_t counter, double time) -> writer::Writer {
    writer::Writer writer;
    const auto filename = prefix + std::string("-checkpoint-") + std::to_string(counter) + ".h5";
    for (const auto& ckpStorage : storages) {
      auto groups = groupsOf(ckpStorage, severalConfigs);
      groups.insert(groups.begin(), "checkpoint");
      const writer::instructions::Hdf5Location location(filename, groups);
      writer.addInstruction(std::make_shared<writer::instructions::Hdf5DataWrite>(
          location,
          "__ids",
          writer::WriteBuffer::create(ckpStorage.ids.data(), ckpStorage.ids.size()),
          datatype::inferDatatype<std::size_t>()));
      for (const auto& variable : ckpStorage.variables) {
        writer.addInstruction(std::make_shared<writer::instructions::Hdf5DataWrite>(
            location, variable.name, valuesOf(ckpStorage, variable), variable.datatype));
      }
    }

    // (what these state is described in docs/checkpointing.rst)
    const auto addAttribute = [&](const std::string& name,
                                  const std::shared_ptr<writer::DataSource>& value) {
      writer.addInstruction(std::make_shared<writer::instructions::Hdf5AttributeWrite>(
          writer::instructions::Hdf5Location(filename, {"checkpoint"}), name, value));
    };
    addAttribute("__version", writer::WriteInline::create(FormatVersion));
    addAttribute("__time", writer::WriteInline::create(time));
    addAttribute("__config", writer::WriteInline::createString(configs));
    addAttribute("__simulations", writer::WriteInline::create(simulationCount));
    addAttribute("__padding", writer::WriteInline::create(Vectorsize));
    addAttribute("__friction_law", writer::WriteInline::create(frictionLaw));
    addAttribute("__quadrature_rule",
                 writer::WriteInline::createString(std::string(drQuadRuleName(builtDRQuadRule()))));
    addAttribute("__basis",
                 writer::WriteInline::createString(std::string(basisName(builtBasis()))));
    return writer;
  };
}

double CheckpointManager::loadCheckpoint(const std::string& file) {
  std::size_t storesize = 0;
  void* datastore = nullptr;

  logInfo() << "Loading checkpoint...";
  logInfo() << "Checkpoint file:" << file;

  auto reader = reader::file::Hdf5Reader(seissol::Mpi::mpi.comm());
  reader.openFile(file);
  reader.openGroup("checkpoint");
  checkFormat(reader);
  checkBasis(reader);
  checkConfigs(reader);

  // The distributions, which complete at the end, point to the distributors: those have to stay
  // where they are.
  std::list<reader::Distributor> distributors;
  std::vector<reader::Distributor::DistributionInstance> distributions;

  const bool severalConfigs = storedConfigs(configs_).size() > 1;
  for (const auto& ckpStorage : storages_) {
    std::string name;
    std::size_t openGroups = 0;
    bool found = true;
    for (const auto& group : groupsOf(ckpStorage, severalConfigs)) {
      name += (name.empty() ? "" : "/") + group;
      found = found && reader.hasEntry(group);
      if (found) {
        reader.openGroup(group);
        ++openGroups;
      }
    }
    const auto closeGroups = [&] {
      for (std::size_t i = 0; i < openGroups; ++i) {
        reader.closeGroup();
      }
    };
    if (!found) {
      logWarning() << "The checkpoint does not hold" << name
                   << "; its data keep the values they start with.";
      closeGroups();
      continue;
    }

    logInfo() << "Reading group IDs for" << name;
    const auto groupIds = reader.readData<std::size_t>("__ids");
    // the cells of each part find their data among those of the group
    std::vector<reader::Distributor*> distributorsOfParts;
    auto partIds = ckpStorage.ids.begin();
    for (const auto& part : ckpStorage.parts) {
      const auto end = std::next(partIds, static_cast<std::ptrdiff_t>(part.cells));
      auto& distributor = distributors.emplace_back(seissol::Mpi::mpi.comm());
      distributor.setup(groupIds, std::vector<std::size_t>(partIds, end));
      distributorsOfParts.push_back(&distributor);
      partIds = end;
    }

    for (const auto& variable : ckpStorage.variables) {
      if (!reader.hasEntry(variable.name)) {
        logWarning() << "The checkpoint does not hold" << name << "/" << variable.name
                     << "; it keeps the values it starts with.";
        continue;
      }
      logInfo() << "Reading variable" << name << "/" << variable.name;
      // the shape of a value includes how many values a cell holds (see perCellDatatype), e.g.
      // the number of grid points of the thermal pressurization: a checkpoint of another one
      // describes another state, and is not to be read into this one
      const auto storedShape = reader.dataValueShape(variable.name);
      const auto expectedShape = valueShape(variable.datatype);
      if (storedShape != expectedShape) {
        logError() << "The checkpoint holds" << name << "/" << variable.name
                   << "with values of the shape" << storedShape << ", but this run needs"
                   << expectedShape
                   << "; it was written with other parameters (e.g. another tp_gridpoints).";
      }
      const std::size_t count = reader.dataCount(variable.name);
      const std::size_t currsize = count * variable.datatype->size();
      if (currsize > storesize) {
        std::free(datastore);
        datastore = std::malloc(currsize);
        if (datastore == nullptr) {
          logError() << "Realloc failed; maybe you are reading too much (checkpoint) data?";
        }
        storesize = currsize;

        // touch memory explicitly
        std::memset(datastore, 0, storesize);
      }
      reader.readDataRaw(datastore, variable.name, count, variable.datatype);
      MPI_Datatype mpiType = datatype::convertToMPI(variable.datatype);
      for (std::size_t i = 0; i < ckpStorage.parts.size(); ++i) {
        distributions.push_back(distributorsOfParts[i]->distributeRaw(
            variable.data[i], datastore, mpiType, mpiType, {}));
      }
    }

    closeGroups();
  }
  const auto time = reader.readAttributeScalar<double>("__time");
  reader.closeGroup();
  reader.closeFile();

  logInfo() << "Finishing data distribution.";
  for (auto& distribution : distributions) {
    distribution.complete();
  }

  logInfo() << "Checkpoint loading complete.";

  std::free(datastore);

  return time;
}

} // namespace seissol::io::instance::checkpoint
