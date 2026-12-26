// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/ConfigDispatch.h"
#include "Common/ConfigValue.h"
#include "Equations/Datastructures.h"
#include "Initializer/ParameterDB.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Initializer/Preflight.h"
#include "Initializer/TimeStepping/GlobalTimestep.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace globaltimesteptest {

constexpr double FreqCentral = 0.5;
constexpr double FreqRatio = 100;

/// Writes a material with the parameters of all materials, and the quality factors `quality` .
inline void writeMaterial(const std::string& file, double quality) {
  std::ofstream stream(file);
  stream << "!ConstantMap\nmap:\n"
         << "  rho: 2700\n  mu: 3.24e10\n  lambda: 3.24e10\n"
         << "  Qp: " << quality << "\n  Qs: " << quality << "\n"
         << "  rho_fluid: 1000\n  bulk_fluid: 2.25e9\n  bulk_solid: 8.0e10\n"
         << "  porosity: 0.1\n  tortuosity: 3\n  permeability: 1.0e-12\n  viscosity: 0.001\n";
}

} // namespace globaltimesteptest

// The waves of an anelastic material travel with the moduli of the attenuation fit, which the run
// computes with, and not with the ones of its file, which hold at the central frequency only.
TEST_CASE_TEMPLATE_DEFINE("The time step of a cell follows the wave speed of the run" *
                              doctest::test_suite("initializer"),
                          Cfg,
                          TimestepOfRunMaterial) {
  using namespace seissol::initializer;
  using Material = model::MaterialOf<Cfg>;

  const std::string directory = "timestep-test";
  std::filesystem::create_directories(directory);

  parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.cfl = 0.5;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  seissolParameters.model.config = configIdOf<Cfg>();
  seissolParameters.model.freqCentral = globaltimesteptest::FreqCentral;
  seissolParameters.model.freqRatio = globaltimesteptest::FreqRatio;

  const std::vector<std::array<std::array<double, 3>, 4>> vertices{
      {{{0, 0, 0}, {1000, 0, 0}, {0, 1000, 0}, {0, 0, 1000}}},
      {{{0, 0, 0}, {300, 100, 0}, {-100, 250, 50}, {40, 60, 200}}}};
  const std::vector<int> groups{1, 1};
  const auto cells = CellToVertexArray::fromVectors(vertices, groups);

  // the largest wave speeds of the material of a file: as given there, and in the run
  const auto speeds = [&](const std::string& file) {
    std::vector<Material> materials(cells.size);
    MaterialParameterDB<Material> database;
    database.setMaterialVector(&materials);
    database.evaluateModel(file, ElementBarycenterGenerator(cells));
    const double given = materials[0].getMaxWaveSpeed();
    materials[0].initialize(seissolParameters.model);
    return std::array<double, 2>{given, materials[0].getMaxWaveSpeed()};
  };

  const auto weakFile = directory + "/weak.yaml";
  const auto strongFile = directory + "/strong.yaml";
  globaltimesteptest::writeMaterial(weakFile, 1e9);
  globaltimesteptest::writeMaterial(strongFile, 20);
  const auto weak = speeds(weakFile);
  const auto strong = speeds(strongFile);
  REQUIRE(weak[0] == doctest::Approx(strong[0]));
  CHECK(weak[1] == doctest::Approx(weak[0]).epsilon(1e-6));
  if (Cfg::RelaxationMechanisms > 0) {
    // otherwise, it does not matter which one the time step takes
    CHECK(strong[1] > 1.03 * strong[0]);
  }

  SUBCASE("In the run") {
    seissolParameters.model.materialFileNames = {strongFile};
    const auto timestep = computeTimesteps(cells, seissolParameters);
    REQUIRE(timestep.cellTimeStepWidths.size() == cells.size);
    const CellTimestep cellTimestep(seissolParameters.timeStepping, Cfg::ConvergenceOrder);
    for (std::size_t i = 0; i < cells.size; ++i) {
      CAPTURE(i);
      CHECK(timestep.cellTimeStepWidths[i] ==
            doctest::Approx(cellTimestep(cells.elementCoordinates(i),
                                         strong[1],
                                         seissolParameters.timeStepping.maxTimestepWidth)));
    }
  }

  SUBCASE("In the check of the run") {
    const auto minTimestep = [&](const std::string& materialFile) {
      const auto parameterFile = directory + "/parameters.par";
      {
        std::ofstream file(parameterFile);
        file << "&equations\nMaterialFileName = '" << materialFile << "'\n"
             << "Configuration = '" << configName(Cfg::Value) << "'\n"
             << "FreqCentral = " << globaltimesteptest::FreqCentral << "\n"
             << "FreqRatio = " << globaltimesteptest::FreqRatio << "\n/\n"
             << "&MeshNml\nMeshFile = '"
             << std::filesystem::absolute(tpath("Testing/mesh.h5")).string()
             << "'\nmeshgenerator = 'PUML'\n/\n"
             << "&Output\nOutputFile = 'output/data'\nReceiverOutput = 0\n"
             << "iOutputMask = 1 1 1 1 1 1 1 1 1\n/\n"
             << "&AbortCriteria\nEndTime = 1.0\n/\n";
      }
      const auto reportPath = directory + "/report.json";
      CHECK(preflight(parameterFile,
                      {},
                      std::nullopt,
                      {.reportPath = reportPath, .depth = CheckDepth::Model}) == 0);
      std::stringstream content;
      {
        const std::ifstream stream(reportPath);
        content << stream.rdbuf();
      }
      const auto report = content.str();
      const std::string key = "\"minTimestep\": ";
      const auto position = report.find(key);
      REQUIRE(position != std::string::npos);
      return std::stod(report.substr(position + key.size()));
    };
    CHECK(minTimestep("strong.yaml") * strong[1] ==
          doctest::Approx(minTimestep("weak.yaml") * weak[1]).epsilon(1e-6));
  }

  std::filesystem::remove_all(directory);
}

TEST_CASE_TEMPLATE_APPLY(TimestepOfRunMaterial, MaterialConfigs);

// The mechanisms of an anelastic material relax explicitly in time: a quarter of the period of the
// fastest one limits the time step of its cells, however large the upper limit of the run is.
TEST_CASE_TEMPLATE_DEFINE("The relaxation of a material limits the time step of its cells" *
                              doctest::test_suite("initializer"),
                          Cfg,
                          TimestepOfRelaxation) {
  using namespace seissol::initializer;
  using globaltimesteptest::FreqCentral;
  using globaltimesteptest::FreqRatio;

  const std::string directory = "timestep-test";
  std::filesystem::create_directories(directory);
  const auto materialFile = directory + "/material.yaml";
  globaltimesteptest::writeMaterial(materialFile, 50);

  parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.cfl = 0.5;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  seissolParameters.model.config = configIdOf<Cfg>();
  seissolParameters.model.freqCentral = FreqCentral;
  seissolParameters.model.freqRatio = FreqRatio;
  seissolParameters.model.materialFileNames = {materialFile};

  // the same cell in two sizes: the waves cross the first one in the time step of the second one a
  // hundred times
  const auto cell = [](double size) {
    return std::array<std::array<double, 3>, 4>{
        {{0, 0, 0}, {size, 0, 0}, {0, size, 0}, {0, 0, size}}};
  };
  const std::vector<std::array<std::array<double, 3>, 4>> vertices{cell(1e3), cell(1e5)};
  const std::vector<int> groups{1, 1};
  const auto cells = CellToVertexArray::fromVectors(vertices, groups);

  const auto timesteps = computeTimesteps(cells, seissolParameters).cellTimeStepWidths;
  REQUIRE(timesteps.size() == 2);

  // the fastest mechanism lies at the upper end of the band, a single one in its center
  const double fastest = FreqCentral * (Cfg::RelaxationMechanisms > 1 ? std::sqrt(FreqRatio) : 1.0);
  const double relaxation =
      Cfg::RelaxationMechanisms > 0 ? 0.25 / fastest : std::numeric_limits<double>::infinity();
  REQUIRE(timesteps[0] < 0.5 * relaxation);
  CHECK(timesteps[1] == doctest::Approx(std::min(100 * timesteps[0], relaxation)));

  // an upper limit of the run below that holds as well
  const double upper = 2 * timesteps[0];
  seissolParameters.timeStepping.maxTimestepWidth = upper;
  const auto limited = computeTimesteps(cells, seissolParameters).cellTimeStepWidths;
  CHECK(limited[0] == timesteps[0]);
  CHECK(limited[1] == upper);

  std::filesystem::remove_all(directory);
}

TEST_CASE_TEMPLATE_APPLY(TimestepOfRelaxation, MaterialConfigs);

} // namespace seissol::unit_test
