// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Parallel/MPI.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/Timesteps.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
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
      // (a mesh group chooses a configuration, and its cells the companions of that one)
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

} // namespace seissol::unit_test
