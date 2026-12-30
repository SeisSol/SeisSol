// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Filesystem.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/Preflight.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/Timesteps.h"

#include <array>
#include <cstddef>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace timesteptest {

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

} // namespace timesteptest

// The waves of an anelastic material travel with the moduli of the attenuation fit, which the run
// computes with, and not with the ones of its file, which hold at the central frequency only.
TEST_CASE_TEMPLATE_DEFINE("The time step of a cell follows the wave speed of the run" *
                              doctest::test_suite("initializer"),
                          Cfg,
                          TimestepOfRunMaterial) {
  using namespace seissol::initializer;
  using Material = model::MaterialOf<Cfg>;

  // of its own: the tests of several materials may run at the same time
  const std::string directory = createTemporaryDirectory("seissoltimestep");

  parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.cfl = 0.5;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  seissolParameters.runConfigs.config = configIdOf<Cfg>();
  seissolParameters.wavePropagation.freqCentral = timesteptest::FreqCentral;
  seissolParameters.wavePropagation.freqRatio = timesteptest::FreqRatio;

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
    database.evaluate(*data::modelLoader(data::EasiContext{})(file, {"x", "y", "z"}),
                      ElementBarycenterGenerator(cells));
    const double given = materials[0].getMaxWaveSpeed();
    materials[0].initialize(seissolParameters.wavePropagation);
    return std::array<double, 2>{given, materials[0].getMaxWaveSpeed()};
  };

  const auto weakFile = directory + "/weak.yaml";
  const auto strongFile = directory + "/strong.yaml";
  timesteptest::writeMaterial(weakFile, 1e9);
  timesteptest::writeMaterial(strongFile, 20);
  const auto weak = speeds(weakFile);
  const auto strong = speeds(strongFile);
  REQUIRE(weak[0] == doctest::Approx(strong[0]));
  CHECK(weak[1] == doctest::Approx(weak[0]).epsilon(1e-6));
  if (Cfg::RelaxationMechanisms > 0) {
    // otherwise, it does not matter which one the time step takes
    CHECK(strong[1] > 1.03 * strong[0]);
  }

  SUBCASE("In the run") {
    const auto timestep = computeTimesteps(cells,
                                           seissolParameters.runConfigs,
                                           seissolParameters.wavePropagation,
                                           seissolParameters.timeStepping,
                                           seissolParameters.plasticity.enabled,
                                           {strongFile},
                                           data::modelLoader(data::EasiContext{}));
    const CellTimestep cellTimestep(seissolParameters.timeStepping, Cfg::ConvergenceOrder);
    REQUIRE(timestep.cellTimeStepWidths.size() == cells.size);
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
             << "FreqCentral = " << timesteptest::FreqCentral << "\n"
             << "FreqRatio = " << timesteptest::FreqRatio << "\n/\n"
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

} // namespace seissol::unit_test
