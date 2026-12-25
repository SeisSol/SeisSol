// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Logging.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::unit_test {

namespace checkpointtest {
using seissol::io::instance::checkpoint::CheckpointManager;
using seissol::io::writer::DataSource;
using seissol::io::writer::WriteInline;

struct Pair : public initializer::Variable<double[2]> {};
struct Number : public initializer::Variable<int> {};

/// The cells of a run, with two variables each, and what checkpoints them.
struct Run {
  std::vector<std::size_t> ids;
  initializer::Storage storage;
  CheckpointManager manager;

  explicit Run(std::vector<std::size_t> cellIds) : ids(std::move(cellIds)) {
    const initializer::LayerMask mask(Ghost);
    storage.add<Pair>(mask, Alignment, initializer::AllocationMode::HostOnly);
    storage.add<Number>(mask, Alignment, initializer::AllocationMode::HostOnly);
    storage.setLayerCount(
        initializer::LTSColorMap(initializer::EnumLayer(std::vector<HaloType>{
                                     HaloType::Interior, HaloType::Copy, HaloType::Ghost}),
                                 initializer::EnumLayer(std::vector<std::size_t>{1}),
                                 initializer::EnumLayer(std::vector<ConfigId>{defaultConfig()})));
    storage.fixate();
    for (auto& layer : storage.leaves()) {
      layer.setNumberOfCells(layer.getIdentifier().halo == HaloType::Interior ? ids.size() : 0);
    }
    storage.allocateVariables();
    storage.touchVariables();
    manager.setConfigs({defaultConfig()});
    manager.setSimulations(configValue(defaultConfig()).numSimulations);
    manager.registerStorage("cells", storage, ids);
  }

  // the checkpoint manager refers to the storage
  Run(const Run&) = delete;
  Run(Run&&) = delete;
  auto operator=(const Run&) -> Run& = delete;
  auto operator=(Run&&) -> Run& = delete;
  ~Run() = default;

  /// Gives each cell values that tell it apart, @p offset ones apart from those of another run.
  void fill(int offset) {
    for (std::size_t i = 0; i < ids.size(); ++i) {
      const auto id = static_cast<int>(ids[i]);
      storage.var<Pair>()[i][0] = id + offset;
      storage.var<Pair>()[i][1] = id + offset + 0.5;
      storage.var<Number>()[i] = 10 * id + offset;
    }
  }

  [[nodiscard]] std::vector<std::array<double, 2>> pairs() const {
    std::vector<std::array<double, 2>> values;
    values.reserve(ids.size());
    for (std::size_t i = 0; i < ids.size(); ++i) {
      values.push_back({storage.var<Pair>()[i][0], storage.var<Pair>()[i][1]});
    }
    return values;
  }

  [[nodiscard]] std::vector<int> numbers() const {
    return {storage.var<Number>(), storage.var<Number>() + ids.size()};
  }
};

template <typename Cfg>
using RealPerOrder = Real<Cfg>[Cfg::ConvergenceOrder];

/// what a configuration holds in its reals, as many of them as its order
struct Values : public initializer::VariantVariable<RealPerOrder> {};

/// The configuration whose name a checkpoint has for the cells of the default one.
inline ConfigId base() { return baseConfig(defaultConfig()); }

/// A configuration to go with the default one in a run, i.e. one that fuses as many simulations,
/// and no companion; none if the build has no other.
inline std::optional<ConfigId> anotherConfig() {
  for (std::size_t id = 0; id < builtConfigCount(); ++id) {
    const auto config = static_cast<ConfigId>(id);
    if (baseConfig(config) == config && config != base() &&
        configValue(config).numSimulations == configValue(base()).numSimulations) {
      return config;
    }
  }
  return {};
}

/// The cells of a run that compute in several configurations, in the interior and the copy layers
/// of two clusters each, and what checkpoints them.
struct RunOfConfigs {
  /// the interior cells of the first cluster, its copy cells, and those of the second one, for
  /// each configuration after the other
  std::vector<std::vector<std::size_t>> ids;
  initializer::Storage storage;
  CheckpointManager manager;

  RunOfConfigs(const std::vector<ConfigId>& configs,
               std::vector<std::vector<std::size_t>> idsOfLayers)
      : ids(std::move(idsOfLayers)) {
    const initializer::LayerMask mask(Ghost);
    storage.add<Values>(mask, Alignment, initializer::AllocationMode::HostOnly);
    storage.add<Number>(mask, Alignment, initializer::AllocationMode::HostOnly);
    storage.setLayerCount(
        initializer::LTSColorMap(initializer::EnumLayer(std::vector<HaloType>{
                                     HaloType::Interior, HaloType::Copy, HaloType::Ghost}),
                                 initializer::EnumLayer(std::vector<std::size_t>{0, 1}),
                                 initializer::EnumLayer(configs)));
    storage.fixate();
    for (auto& layer : storage.leaves()) {
      layer.setNumberOfCells(0);
    }
    std::vector<std::size_t> allIds;
    std::size_t index = 0;
    for (auto& layer : storage.leaves(mask)) {
      layer.setNumberOfCells(ids.at(index).size());
      allIds.insert(allIds.end(), ids[index].begin(), ids[index].end());
      ++index;
    }
    storage.allocateVariables();
    storage.touchVariables();
    manager.setConfigs(configs);
    manager.setSimulations(configValue(configs.front()).numSimulations);
    manager.registerStorage("cells", storage, allIds);
    manager.registerData<Values>("values", storage);
    manager.registerData<Number>("number", storage);
  }

  // the checkpoint manager refers to the storage
  RunOfConfigs(const RunOfConfigs&) = delete;
  RunOfConfigs(RunOfConfigs&&) = delete;
  auto operator=(const RunOfConfigs&) -> RunOfConfigs& = delete;
  auto operator=(RunOfConfigs&&) -> RunOfConfigs& = delete;
  ~RunOfConfigs() = default;

  /// Calls `function` for every value of every cell, with what tells the value apart from all
  /// others of the run.
  template <typename F>
  void forEachValue(const F& function) {
    std::size_t index = 0;
    for (auto& layer : storage.leaves(initializer::LayerMask(Ghost))) {
      dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
        for (std::size_t cell = 0; cell < layer.size(); ++cell) {
          const auto id = ids[index][cell];
          for (std::size_t i = 0; i < std::size(layer.template var<Values>(cfg)[cell]); ++i) {
            function(layer.template var<Values>(cfg)[cell][i], 100 * id + i);
          }
          function(layer.template var<Number>()[cell], 100 * id + 50);
        }
      });
      ++index;
    }
  }
};

/// Where the first checkpoint of a run goes.
inline std::string checkpointFile(const io::TempDir& dir) {
  return dir.prefix() + "-checkpoint-0.h5";
}

/// Writes the first checkpoint of a run, at the time 0.25.
inline void writeCheckpoint(CheckpointManager& manager, const io::TempDir& dir) {
  // the plans refer to the IDs the writer holds
  const auto writer = manager.makeWriter();
  auto plan = writer(dir.prefix(), 0, 0.25);
  io::runPlan(plan, MPI_COMM_SELF);
}

/// Writes the first checkpoint of a run, at the time 0.25, with these attributes in place of all
/// but its time.
inline void writeCheckpointWith(
    CheckpointManager& manager,
    const io::TempDir& dir,
    const std::vector<std::pair<std::string, std::shared_ptr<DataSource>>>& attributes) {
  using seissol::io::writer::instructions::Hdf5AttributeWrite;
  using seissol::io::writer::instructions::Hdf5Location;
  const auto writer = manager.makeWriter();
  const auto plan = writer(dir.prefix(), 0, 0.25);
  seissol::io::writer::Writer changed;
  for (const auto& instruction : plan.getInstructions()) {
    const auto attribute = std::dynamic_pointer_cast<Hdf5AttributeWrite>(instruction);
    if (attribute == nullptr || attribute->name == "__time") {
      changed.addInstruction(instruction);
    }
  }
  for (const auto& [name, value] : attributes) {
    changed.addInstruction(std::make_shared<Hdf5AttributeWrite>(
        Hdf5Location(checkpointFile(dir), {"checkpoint"}), name, value));
  }
  // without a version, a checkpoint is one of the Dubiner basis unless it states another
  if (builtBasis() != BasisType::Dubiner) {
    changed.addInstruction(
        std::make_shared<Hdf5AttributeWrite>(Hdf5Location(checkpointFile(dir), {"checkpoint"}),
                                             "__basis",
                                             WriteInline::create(static_cast<int>(builtBasis()))));
  }
  io::runPlan(changed, MPI_COMM_SELF);
}

} // namespace checkpointtest

TEST_CASE("IO/Checkpoint: a restart finds the data of each of its cells" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  const io::TempDir dir;

  Run before({3, 5, 8});
  before.manager.registerData<Pair>("pair", before.storage);
  before.manager.registerData<Number>("number", before.storage);
  before.fill(0);
  writeCheckpoint(before.manager, dir);

  // the restart holds its cells in another order
  Run after({8, 3, 5});
  after.manager.registerData<Pair>("pair", after.storage);
  after.manager.registerData<Number>("number", after.storage);
  after.fill(1000);
  CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
  CHECK(after.pairs() == std::vector<std::array<double, 2>>{{8, 8.5}, {3, 3.5}, {5, 5.5}});
  CHECK(after.numbers() == std::vector<int>{80, 30, 50});
}

TEST_CASE("IO/Checkpoint: what a checkpoint does not hold keeps its values" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  const io::TempDir dir;

  Run before({0, 1});
  before.manager.registerData<Pair>("pair", before.storage);
  before.fill(0);
  writeCheckpoint(before.manager, dir);

  Run after({0, 1});
  after.manager.registerData<Pair>("pair", after.storage);
  after.manager.registerData<Number>("number", after.storage);
  after.fill(1000);
  // and a storage it knows nothing about
  Run faces({7});
  faces.fill(1000);
  after.manager.registerStorage("faces", faces.storage, faces.ids);
  after.manager.registerData<Number>("number", faces.storage);

  CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
  CHECK(after.pairs() == std::vector<std::array<double, 2>>{{0, 0.5}, {1, 1.5}});
  CHECK(after.numbers() == std::vector<int>{1000, 1010});
  CHECK(faces.numbers() == std::vector<int>{1070});
}

TEST_CASE("IO/Checkpoint: a checkpoint states what its data rely on" * doctest::test_suite("io")) {
  using namespace checkpointtest;
  const io::TempDir dir;

  Run run({0});
  run.manager.setSimulations(6);
  run.manager.setFrictionLaw(16);
  run.manager.registerData<Pair>("pair", run.storage);
  writeCheckpoint(run.manager, dir);

  seissol::io::reader::file::Hdf5Reader reader(MPI_COMM_SELF);
  reader.openFile(checkpointFile(dir));
  reader.openGroup("checkpoint");
  CHECK(reader.readAttributeScalar<std::size_t>("__version") == CheckpointManager::FormatVersion);
  CHECK(reader.readAttributeScalar<double>("__time") == 0.25);
  CHECK(reader.readAttributeString("__config") == configName(configValue(base())));
  CHECK(reader.readAttributeScalar<std::size_t>("__simulations") == 6);
  CHECK(reader.readAttributeScalar<std::size_t>("__padding") == Vectorsize);
  CHECK(reader.readAttributeScalar<std::size_t>("__friction_law") == 16);
  CHECK(reader.readAttributeString("__quadrature_rule") == drQuadRuleName(builtDRQuadRule()));
  CHECK(reader.readAttributeString("__basis") == basisName(builtBasis()));

  CHECK(reader.hasEntry("cells"));
  CHECK_FALSE(reader.hasEntry("faces"));
  reader.openGroup("cells");
  CHECK(reader.hasEntry("__ids"));
  CHECK(reader.hasEntry("pair"));
  CHECK_FALSE(reader.hasEntry("number"));
  reader.closeGroup();
  reader.closeGroup();
  reader.closeFile();
}

TEST_CASE("IO/Checkpoint: the cells of several configurations restart in their own" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  const auto other = anotherConfig();
  if (!other.has_value()) {
    MESSAGE("The build has one configuration only.");
    return;
  }
  const std::vector<ConfigId> configs{base(), other.value()};
  const io::TempDir dir;

  RunOfConfigs before(configs, {{3}, {5, 8}, {}, {11}, {2}, {}, {9, 4}, {}});
  before.forEachValue([](auto& value, std::size_t expected) { value = expected; });
  writeCheckpoint(before.manager, dir);

  SUBCASE("in other layers and another order") {
    RunOfConfigs after(configs, {{8, 11}, {}, {3, 5}, {}, {}, {4}, {2}, {9}});
    CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
    std::size_t count = 0;
    after.forEachValue([&](const auto& value, std::size_t expected) {
      CHECK(value == expected);
      ++count;
    });
    CHECK(count == 4 * (configValue(configs[0]).convergenceOrder + 1) +
                       3 * (configValue(configs[1]).convergenceOrder + 1));
  }
  SUBCASE("which each have a group") {
    seissol::io::reader::file::Hdf5Reader reader(MPI_COMM_SELF);
    reader.openFile(checkpointFile(dir));
    reader.openGroup("checkpoint");
    const auto first = configName(configValue(configs[0]));
    const auto second = configName(configValue(configs[1]));
    std::string both = first;
    both.append(";").append(second);
    CHECK(reader.readAttributeString("__config") == both);
    CHECK_FALSE(reader.hasEntry("cells"));
    reader.openGroup(first);
    reader.openGroup("cells");
    CHECK(reader.readData<std::size_t>("__ids") == std::vector<std::size_t>{3, 5, 8, 11});
    reader.closeGroup();
    reader.closeGroup();
    reader.openGroup(second);
    reader.openGroup("cells");
    CHECK(reader.readData<std::size_t>("__ids") == std::vector<std::size_t>{2, 9, 4});
    reader.closeGroup();
    reader.closeGroup();
    reader.closeGroup();
    reader.closeFile();
  }
}

TEST_CASE("IO/Checkpoint: a cell restarts in a companion of its configuration as well" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  std::vector<ConfigId> configs{base()};
  for (const auto variant : {OperatorVariant::Curved, OperatorVariant::Nodal}) {
    if (const auto companion = findCompanion(base(), variant); companion.has_value()) {
      configs.push_back(companion.value());
    }
  }
  if (configs.size() == 1) {
    MESSAGE("The build has no companions.");
    return;
  }
  const io::TempDir dir;

  // the cells of the companions left are in the last layers
  std::vector<std::vector<std::size_t>> layers{{3}, {5, 8}, {}, {11}, {2}, {}, {9, 4}, {}};
  layers.resize(4 * configs.size());
  RunOfConfigs before(configs, layers);
  before.forEachValue([](auto& value, std::size_t expected) { value = expected; });
  writeCheckpoint(before.manager, dir);

  SUBCASE("in any of them") {
    std::vector<std::vector<std::size_t>> others{{8, 2}, {}, {9, 5}, {}, {}, {4, 3}};
    others.resize(4 * configs.size());
    others.back() = {11};
    RunOfConfigs after(configs, others);
    CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
    std::size_t count = 0;
    after.forEachValue([&](const auto& value, std::size_t expected) {
      CHECK(value == expected);
      ++count;
    });
    CHECK(count == 7 * (configValue(base()).convergenceOrder + 1));
  }
  SUBCASE("with the data of all in one group") {
    seissol::io::reader::file::Hdf5Reader reader(MPI_COMM_SELF);
    reader.openFile(checkpointFile(dir));
    reader.openGroup("checkpoint");
    CHECK(reader.readAttributeString("__config") == configName(configValue(base())));
    reader.openGroup("cells");
    CHECK(reader.readData<std::size_t>("__ids") == std::vector<std::size_t>{3, 5, 8, 11, 2, 9, 4});
    CHECK(reader.readData<int>("number") == std::vector<int>{350, 550, 850, 1150, 250, 950, 450});
    reader.closeGroup();
    reader.closeGroup();
    reader.closeFile();
  }
}

TEST_CASE("IO/Checkpoint: a restart in another configuration is warned about" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  const io::TempDir dir;

  // of the same order and the same simulations, as the restart demands
  const auto& config = configValue(defaultConfig());
  auto other = config;
  other.materialType = config.materialType == model::MaterialType::Elastic
                           ? model::MaterialType::Anisotropic
                           : model::MaterialType::Elastic;
  other.relaxationMechanisms = 0;

  Run before({3, 5});
  before.manager.registerData<Number>("number", before.storage);
  before.fill(0);
  writeCheckpointWith(before.manager,
                      dir,
                      {{"__config", WriteInline::createString(configName(other))},
                       {"__simulations", WriteInline::create(config.numSimulations)}});

  Run after({5, 3});
  after.manager.registerData<Number>("number", after.storage);
  std::vector<std::string> warnings;
  const auto callback =
      logging::addCallback([&](const auto& record) { warnings.emplace_back(record.message()); },
                           utils::LogLevel::Warning);
  CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
  logging::removeCallback(callback);
  CHECK(after.numbers() == std::vector<int>{50, 30});
  CHECK(std::ranges::any_of(warnings, [&](const auto& warning) {
    return warning.find(configName(other)) != std::string::npos &&
           warning.find(configName(config)) != std::string::npos;
  }));
}

TEST_CASE("IO/Checkpoint: a checkpoint of before the format versions is read" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  const io::TempDir dir;

  Run before({3, 5});
  before.manager.registerData<Number>("number", before.storage);
  before.fill(0);
  const auto& config = configValue(defaultConfig());
  SUBCASE("which states the time and the order alone") {
    writeCheckpointWith(
        before.manager, dir, {{"__order", WriteInline::create(config.convergenceOrder)}});
  }
  SUBCASE("which states the simulations as well") {
    writeCheckpointWith(before.manager,
                        dir,
                        {{"__order", WriteInline::create(config.convergenceOrder)},
                         {"__simulations", WriteInline::create(config.numSimulations)},
                         {"__fused", WriteInline::create(config.numSimulations)}});
  }

  Run after({5, 3});
  after.manager.registerData<Number>("number", after.storage);
  CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
  CHECK(after.numbers() == std::vector<int>{50, 30});
}

} // namespace seissol::unit_test
