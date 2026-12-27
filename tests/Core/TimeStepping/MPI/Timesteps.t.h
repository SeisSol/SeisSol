// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/MeshPartitioning.h"
#include "Core/TimeStepping/Clustering/VertexWeights/WeightsModels.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/Timesteps.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace timestepsmpitest {

/// A uniform elastic medium.
class UniformModel : public data::DataReader {
  public:
  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return outputs_; }
  void prepare(const data::DataTable& /*table*/) override {}
  void call(const data::DataTable& table) override {
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction != data::Direction::In) {
        for (std::size_t i = 0; i < table.numPoints(); ++i) {
          entry.setValueAs(i, 1.0);
        }
      }
    }
  }

  private:
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> outputs_{"rho", "mu", "lambda"};
};

/// The configurations of the build that take their material from the UniformModel.
inline std::vector<ConfigId> configsOfModel() {
  std::vector<ConfigId> configs;
  forEachConfig([&](auto cfg) {
    using MaterialT = model::MaterialOf<decltype(cfg)>;
    if constexpr (std::is_same_v<MaterialT, model::ElasticMaterial> ||
                  std::is_same_v<MaterialT, model::AcousticMaterial>) {
      const auto id = configIdOf<decltype(cfg)>();
      if (baseConfig(id) == id) {
        configs.push_back(id);
      }
    }
  });
  return configs;
}

} // namespace timestepsmpitest

// ASAGI opens a file on all ranks together where it shares the data among them, so a rank that
// left a model out would let the others wait.
TEST_CASE("All ranks open the models of a configuration that only some of them compute in" *
          doctest::test_suite("mpi")) {
  using namespace timestepsmpitest;
  const auto configs = configsOfModel();
  if (configs.empty()) {
    return;
  }

  initializer::parameters::RunConfigs runConfigs;
  runConfigs.config = configs.front();
  for (std::size_t i = 0; i < configs.size(); ++i) {
    runConfigs.groupConfigs[static_cast<int>(i)] = configs[i];
  }

  // the first rank has a cell in one configuration, the second one in two of them, and so on
  const auto count = std::min(static_cast<std::size_t>(Mpi::mpi.rank()) + 1, configs.size());
  const std::vector<std::array<std::array<double, 3>, 4>> vertices(
      count, {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}});
  std::vector<int> groups(count);
  std::iota(groups.begin(), groups.end(), 0);

  int opened = 0;
  const data::ModelLoader models = [&](const std::string& /*path*/,
                                       const std::vector<std::string>& /*inputs*/) {
    ++opened;
    return std::make_unique<UniformModel>();
  };
  const auto timesteps =
      initializer::computeTimesteps(initializer::CellToVertexArray::fromVectors(vertices, groups),
                                    runConfigs,
                                    initializer::parameters::WavePropagationParameters{},
                                    initializer::parameters::TimeSteppingParameters{},
                                    false,
                                    {"uniform"},
                                    models);

  CHECK(opened > 0);
  CHECK(Mpi::mpi.allreduce(opened, MPI_MIN) == Mpi::mpi.allreduce(opened, MPI_MAX));
  REQUIRE(timesteps.cellTimeStepWidths.size() == count);
  for (const auto width : timesteps.cellTimeStepWidths) {
    CHECK(width > 0.0);
    CHECK(std::isfinite(width));
  }
}

// They are computed before the partition, which moves the cells to other ranks.
TEST_CASE("The cells take their time steps and how slow their waves are along to their ranks" *
          doctest::test_suite("mpi")) {
  using namespace initializer;
  const bool supported = dispatchConfig(defaultConfig(), [](auto cfg) {
    return model::SlowedMaterial<model::MaterialOf<decltype(cfg)>>;
  });
  if (!supported) {
    return;
  }

  parameters::SeisSolParameters seissolParameters{};
  auto& timeStepping = seissolParameters.timeStepping;
  timeStepping.lts = parameters::LtsParameters({2},
                                               1.0,
                                               0.01,
                                               false,
                                               100,
                                               false,
                                               1.0,
                                               parameters::AutoMergeCostBaseline::MaxWiggleFactor,
                                               parameters::LtsWeightsTypes::ExponentialWeights);
  timeStepping.cfl = 1;
  const auto timestepsOf = [&](const CellToVertexArray& cells) {
    return computeTimesteps(cells,
                            seissolParameters.runConfigs,
                            seissolParameters.wavePropagation,
                            timeStepping,
                            false,
                            {tpath("Testing/material-graded.yaml")},
                            data::modelLoader(data::EasiContext{}));
  };
  const auto faceMap = defaultFaceMap();
  const auto readMesh = [&] {
    std::cout.setstate(std::ios_base::failbit);
    const ClusteringConfig config{.rate = {2},
                                  .vertexWeightElement = 1,
                                  .vertexWeightDynamicRupture = 1,
                                  .vertexWeightFreeSurfaceWithGravity = 1,
                                  .faceMap = &faceMap,
                                  .configCostFactors = {},
                                  .ruptureFaceCostFactors = {},
                                  .weightAdjustedCostShares = {},
                                  .ltsUnsupportedMaterial = {}};
    Clustering clustering(
        config, seissolParameters.runConfigs, seissolParameters.timeStepping.lts, timestepsOf);
    ExponentialWeights weightModel;
    auto reader = std::make_unique<geometry::PUMLReader>(tpath("Testing/mesh.h5"),
                                                         faceMap,
                                                         parameters::BoundaryFormat::I32,
                                                         parameters::TopologyFormat::Geometric);
    clusterAndPartition(*reader, clustering, weightModel, "Default");
    std::cout.clear();
    return reader;
  };

  // a bound that some of the cells reach
  double smallest = std::numeric_limits<double>::infinity();
  double largest = 0.0;
  const auto plain = readMesh();
  for (const auto& element : plain->getElements()) {
    CHECK(element.slowdown == 1.0);
    smallest = std::min(smallest, element.timestep);
    largest = std::max(largest, element.timestep);
  }
  smallest = Mpi::mpi.allreduce(smallest, MPI_MIN);
  largest = Mpi::mpi.allreduce(largest, MPI_MAX);
  CHECK(smallest < largest);
  timeStepping.minTimestepWidth = (smallest + largest) / 2;

  const auto reader = readMesh();
  const auto& elements = reader->getElements();
  std::cout.setstate(std::ios_base::failbit);
  const auto expected = timestepsOf(CellToVertexArray::fromMeshReader(*reader));
  std::cout.clear();
  // no REQUIRE: a rank that left the test early would let the others wait
  CHECK(expected.slowdowns.size() == elements.size());
  std::size_t slowed = 0;
  for (std::size_t i = 0; i < std::min(elements.size(), expected.slowdowns.size()); ++i) {
    CAPTURE(i);
    CHECK(elements[i].timestep == expected.cellTimeStepWidths[i]);
    CHECK(elements[i].slowdown == expected.slowdowns[i]);
    CHECK((elements[i].slowdown > 1.0) == (elements[i].timestep == timeStepping.minTimestepWidth));
    slowed += elements[i].slowdown > 1.0 ? 1 : 0;
  }
  slowed = Mpi::mpi.allreduce(slowed, MPI_SUM);
  CHECK(slowed > 0);
  CHECK(slowed < Mpi::mpi.allreduce(elements.size(), MPI_SUM));

  // and the ranks know it of the cells next to theirs
  std::vector<double> slowdowns(Mpi::mpi.allreduce(elements.size(), MPI_SUM), 0.0);
  for (const auto& element : elements) {
    slowdowns.at(element.globalId) = element.slowdown;
  }
  Mpi::mpi.allreduceContainer(slowdowns, MPI_MAX);
  reader->exchangeGhostlayerMetadata();
  for (const auto& [rank, ghosts] : reader->getGhostlayerMetadata()) {
    for (const auto& ghost : ghosts) {
      CHECK(ghost.slowdown == slowdowns.at(ghost.globalId));
    }
  }
}

} // namespace seissol::unit_test
