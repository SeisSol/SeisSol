// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Logging.h"
#include "Core/Common/MaterialType.h"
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
#include <memory>
#include <mpi.h>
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
    manager.setConfig(defaultConfig());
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
  CHECK(reader.readAttributeString("__config") == configName(configValue(defaultConfig())));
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
