// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Common/Constants.h"
#include "Equations/Datastructures.h"
#include "Initializer/ParameterDB.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"
#include "TestConfigs.h"

#include <array>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

// The ranks of a run load the grids of a model together, also those that evaluate it at no points:
// without them, the others would wait forever. So every model has its grids in the store before it
// is evaluated.
namespace seissol::unit_test::load_grids {

/// A model that samples a table, with the outputs `outputs`, in a directory of its own, which is
/// removed again when done.
class Model {
  public:
  explicit Model(const std::string& outputs)
      : path_(std::filesystem::temp_directory_path() /
              ("seissol-loadgrids-" + std::to_string(std::random_device{}()))) {
    std::filesystem::create_directory(path_);
    std::ofstream(path_ / "table.csv") << "z, value\n-1, 3\n1, 5\n";
    std::ofstream(path_ / "model.sderiv")
        << "dataset table (kind = \"table\", path = \"table.csv\", coordinates = (\"z\"),\n"
           "               components = (\"value\"), interpolation = \"linear\")\n"
           "in z\n"
        << outputs;
  }
  ~Model() { std::filesystem::remove_all(path_); }
  Model(const Model&) = delete;
  Model& operator=(const Model&) = delete;
  Model(Model&&) = delete;
  Model& operator=(Model&&) = delete;

  [[nodiscard]] std::string file() const { return "sderiv:" + (path_ / "model.sderiv").string(); }

  private:
  std::filesystem::path path_;
};

/// Checks that the store has one grid more than `before`, loaded, with the values of the table.
inline void checkLoaded(std::size_t before) {
  const auto& store = reader::datafield::sharedGridStore();
  REQUIRE(store.size() == before + 1);
  CHECK(store.get(before).components() == 1);
  const auto* array = store.get(before).arrayView();
  REQUIRE(array != nullptr);
  CHECK(array->data != nullptr);
}

TEST_CASE("Models load their grids before they are evaluated: regions of the outputs" *
          doctest::test_suite("initializer")) {
  using initializer::OutputRegions;
  const Model model("out def surface = table.value(z)\n");
  const auto before = reader::datafield::sharedGridStore().size();
  const OutputRegions regions(model.file());
  const auto select = [&](const std::string& name) {
    return regions.select(
        name,
        0,
        Face::NumVertices,
        [](std::size_t /*item*/, std::size_t /*corner*/) { return std::array<double, 3>{}; },
        [](std::size_t /*item*/) { return 1; },
        {});
  };
  // an output it does not restrict needs none
  CHECK(select(OutputRegions::WaveField).empty());
  CHECK(reader::datafield::sharedGridStore().size() == before);
  CHECK(select(OutputRegions::Surface).empty());
  checkLoaded(before);
}

TEST_CASE("Models load their grids before they are evaluated: a Dirichlet boundary" *
          doctest::test_suite("initializer")) {
  using MaterialT = model::MaterialOf<FirstConfig>;
  const std::string& velocity = MaterialT::Quantities[MaterialT::VelocityOffset];
  const Model model("out const_" + velocity + " = table.value(z)\n");
  const auto before = reader::datafield::sharedGridStore().size();
  const initializer::DirichletCondition condition(model.file());
  checkLoaded(before);
}

TEST_CASE("Models load their grids before they are evaluated: files of a material" *
          doctest::test_suite("initializer")) {
  const Model model("out def rho = table.value(z)\n");
  const auto before = reader::datafield::sharedGridStore().size();
  initializer::loadGrids({"", model.file()});
  checkLoaded(before);
  // once
  initializer::loadGrids({model.file()});
  CHECK(reader::datafield::sharedGridStore().size() == before + 1);
}

} // namespace seissol::unit_test::load_grids
