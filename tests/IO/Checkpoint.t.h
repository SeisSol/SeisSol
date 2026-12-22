// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Common/ConfigRegistry.h"
#include "Common/ConfigValue.h"
#include "IO/Instance/Checkpoint/CheckpointManager.h"
#include "IO/Reader/File/Hdf5Reader.h"
#include "IO/Writer/Instructions/Hdf5.h"
#include "IO/Writer/Writer.h"
#include "Initializer/BasicTypedefs.h"
#include "Memory/Tree/Colormap.h"
#include "Memory/Tree/LTSTree.h"
#include "Memory/Tree/Layer.h"
#include "WriterHarness.t.h"

#include <array>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace checkpointtest {
using seissol::io::instance::checkpoint::CheckpointManager;

struct Pair : public initializer::Variable<double[2]> {};
struct Number : public initializer::Variable<int> {};

/// The cells of a run, with two variables each, and what checkpoints them.
struct Run {
  std::vector<std::size_t> ids;
  initializer::Storage<initializer::GenericVarmap> storage;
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
  run.manager.setSimulations(6, 2);
  run.manager.setFrictionLaw(16);
  run.manager.registerData<Pair>("pair", run.storage);
  writeCheckpoint(run.manager, dir);

  seissol::io::reader::file::Hdf5Reader reader(MPI_COMM_SELF);
  reader.openFile(checkpointFile(dir));
  reader.openGroup("checkpoint");
  CHECK(reader.readAttributeScalar<std::size_t>("__version") == CheckpointManager::FormatVersion);
  CHECK(reader.readAttributeScalar<double>("__time") == 0.25);
  CHECK(reader.readAttributeScalar<std::size_t>("__order") ==
        configValue(defaultConfig()).convergenceOrder);
  CHECK(reader.readAttributeScalar<std::size_t>("__simulations") == 6);
  CHECK(reader.readAttributeScalar<std::size_t>("__fused") == 2);
  CHECK(reader.readAttributeScalar<std::size_t>("__padding") == Vectorsize);
  CHECK(reader.readAttributeScalar<std::size_t>("__friction_law") == 16);
  CHECK(reader.readAttributeString("__quadrature_rule") == drQuadRuleName(builtDRQuadRule()));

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

TEST_CASE("IO/Checkpoint: a checkpoint of before the format versions is read" *
          doctest::test_suite("io")) {
  using namespace checkpointtest;
  using seissol::io::writer::instructions::Hdf5AttributeWrite;
  const io::TempDir dir;

  Run before({3, 5});
  before.manager.registerData<Number>("number", before.storage);
  before.fill(0);
  const auto writer = before.manager.makeWriter();
  const auto plan = writer(dir.prefix(), 0, 0.25);
  // which stated the time and the order alone
  seissol::io::writer::Writer earlier;
  for (const auto& instruction : plan.getInstructions()) {
    const auto attribute = std::dynamic_pointer_cast<Hdf5AttributeWrite>(instruction);
    if (attribute == nullptr || attribute->name == "__time" || attribute->name == "__order") {
      earlier.addInstruction(instruction);
    }
  }
  io::runPlan(earlier, MPI_COMM_SELF);

  Run after({5, 3});
  after.manager.registerData<Number>("number", after.storage);
  CHECK(after.manager.loadCheckpoint(checkpointFile(dir)) == 0.25);
  CHECK(after.numbers() == std::vector<int>{50, 30});
}

} // namespace seissol::unit_test
