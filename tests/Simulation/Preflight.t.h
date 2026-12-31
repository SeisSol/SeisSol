// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Filesystem.h"
#include "Core/Common/MaterialType.h"
#include "Simulation/Preflight.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <yaml-cpp/yaml.h>

// an error ends the process that checks, so that the check runs in a child; Windows has no fork()
#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace seissol::unit_test {

TEST_CASE("The check options are taken out of the command line" *
          doctest::test_suite("initializer")) {
  SUBCASE("Not given") {
    std::array<std::string, 2> words{"seissol", "parameters.par"};
    std::array<char*, 3> argv{words[0].data(), words[1].data(), nullptr};
    int argc = 2;
    CHECK_FALSE(initializer::extractCheckOptions(argc, argv.data()).has_value());
    CHECK(argc == 2);
  }
  SUBCASE("Without a report") {
    std::array<std::string, 3> words{"seissol", "--check", "parameters.par"};
    std::array<char*, 4> argv{words[0].data(), words[1].data(), words[2].data(), nullptr};
    int argc = 3;
    const auto options = initializer::extractCheckOptions(argc, argv.data());
    REQUIRE(options.has_value());
    CHECK(options.value().reportPath.empty());
    CHECK(options.value().depth == initializer::CheckDepth::Mesh);
    REQUIRE(argc == 2);
    CHECK(std::string(argv[1]) == "parameters.par");
  }
  SUBCASE("With a report") {
    std::array<std::string, 3> words{"seissol", "parameters.par", "--check=report.json"};
    std::array<char*, 4> argv{words[0].data(), words[1].data(), words[2].data(), nullptr};
    int argc = 3;
    const auto options = initializer::extractCheckOptions(argc, argv.data());
    REQUIRE(options.has_value());
    CHECK(options.value().reportPath == "report.json");
    CHECK(argc == 2);
  }
  SUBCASE("With a depth") {
    std::array<std::string, 4> words{
        "seissol", "--check-depth=files", "parameters.par", "--check=report.json"};
    std::array<char*, 5> argv{
        words[0].data(), words[1].data(), words[2].data(), words[3].data(), nullptr};
    int argc = 4;
    const auto options = initializer::extractCheckOptions(argc, argv.data());
    REQUIRE(options.has_value());
    CHECK(options.value().reportPath == "report.json");
    CHECK(options.value().depth == initializer::CheckDepth::Files);
    REQUIRE(argc == 2);
    CHECK(std::string(argv[1]) == "parameters.par");
  }
  SUBCASE("The depth of the material model") {
    std::array<std::string, 3> words{"seissol", "--check-depth=model", "parameters.par"};
    std::array<char*, 4> argv{words[0].data(), words[1].data(), words[2].data(), nullptr};
    int argc = 3;
    const auto options = initializer::extractCheckOptions(argc, argv.data());
    REQUIRE(options.has_value());
    CHECK(options.value().depth == initializer::CheckDepth::Model);
  }
  SUBCASE("A depth alone asks for the check") {
    std::array<std::string, 3> words{"seissol", "--check-depth=mesh", "parameters.par"};
    std::array<char*, 4> argv{words[0].data(), words[1].data(), words[2].data(), nullptr};
    int argc = 3;
    const auto options = initializer::extractCheckOptions(argc, argv.data());
    REQUIRE(options.has_value());
    CHECK(options.value().depth == initializer::CheckDepth::Mesh);
    CHECK(argc == 2);
  }
}

TEST_CASE("The check of a run finds the files it misses" * doctest::test_suite("initializer")) {
  const std::string directory = "preflight-test";
  std::filesystem::create_directories(directory);
  {
    std::ofstream file(directory + "/parameters.par");
    // the band of the mechanisms, which a build with an anelastic configuration requires
    file
        << "&equations\nMaterialFileName = 'material.yaml'\nFreqCentral = 0.5\nFreqRatio = 100\n/\n"
        << "&MeshNml\nMeshFile = 'mesh.puml.h5'\nmeshgenerator = 'PUML'\n/\n"
        << "&Output\nOutputFile = 'output/data'\nReceiverOutput = 0\n"
        << "iOutputMask = 1 1 1 1 1 1 1 1 1\n/\n"
        << "&AbortCriteria\nEndTime = 1.0\n/\n";
  }
  {
    std::ofstream file(directory + "/material.yaml");
    file << "!ConstantMap\nmap:\n  rho: [1\n";
  }
  const auto reportPath = directory + "/report.json";
  const int code = initializer::preflight(directory + "/parameters.par",
                                          {"abortcriteria.endtime=2.0"},
                                          std::nullopt,
                                          {.reportPath = reportPath});
  CHECK(code == 1);

  std::stringstream content;
  {
    // (closed again before the file is removed; Windows cannot remove an open file)
    const std::ifstream stream(reportPath);
    content << stream.rdbuf();
  }
  const auto report = content.str();
  CHECK(report.find("\"schema\": \"seissol-check/1\"") != std::string::npos);
  CHECK(report.find("\"status\": \"failed\"") != std::string::npos);
  CHECK(report.find("\"endTime\": 2") != std::string::npos);
  CHECK(report.find("\"abortcriteria.endtime\": \"2.0\"") != std::string::npos);
  // the material file is there, but does not parse; the mesh is not there
  CHECK(report.find("names does not parse") != std::string::npos);
  CHECK(report.find("mesh.puml.h5 that meshnml.meshfile names does not exist") !=
        std::string::npos);
  // the output directory does not exist yet, but can be created
  CHECK(report.find("\"writable\": true") != std::string::npos);

  std::filesystem::remove_all(directory);
}

#ifndef _WIN32
TEST_CASE("An error stops the check, and its report says which and where" *
          doctest::test_suite("initializer")) {
  const std::string directory = "preflight-error-test";
  std::filesystem::create_directories(directory);
  {
    std::ofstream file(directory + "/parameters.par");
    // the band of the mechanisms, which a build with an anelastic configuration requires
    file
        << "&equations\nMaterialFileName = 'material.yaml'\nFreqCentral = 0.5\nFreqRatio = 100\n/\n"
        << "&MeshNml\nMeshFile = 'mesh.puml.h5'\nmeshgenerator = 'PUML'\n/\n"
        << "&Output\nOutputFile = 'output/data'\nReceiverOutput = 0\n"
        << "iOutputMask = 1 1 1 1 1 1 1 1 1\n/\n"
        << "&AbortCriteria\nEndTime = 1.0\n/\n";
  }
  const auto reportPath = directory + "/report.json";

  // the error ends the process that checks, so the check runs in a child; what is still buffered
  // would be written by both processes
  static_cast<void>(std::fflush(nullptr));
  const pid_t child = fork();
  if (child == 0) {
    static_cast<void>(initializer::preflight(directory + "/parameters.par",
                                             {"nosuchsection.field=1"},
                                             std::nullopt,
                                             {.reportPath = reportPath}));
    std::_Exit(0);
  }
  int status = 0;
  REQUIRE(waitpid(child, &status, 0) == child);
  CHECK(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 1);

  std::stringstream content;
  {
    // (closed again before the file is removed; a network file system keeps an open one under
    // another name, and its directory stays)
    const std::ifstream stream(reportPath);
    content << stream.rdbuf();
  }
  const auto report = content.str();
  CHECK(report.find("\"status\": \"failed\"") != std::string::npos);
  CHECK(report.find("\"stoppedAt\": \"parameters\"") != std::string::npos);
  CHECK(report.find("names a parameter that SeisSol does not read") != std::string::npos);
  CHECK(report.find("Preflight.cpp") != std::string::npos);

  std::filesystem::remove_all(directory);
}
#endif

TEST_CASE("The check of a run finds the receivers that lie in no cell" *
          doctest::test_suite("initializer")) {
  const std::string directory = "preflight-mesh-test";
  std::filesystem::create_directories(directory);
  // the mesh is the unit cube, with absorbing faces all around
  {
    std::ofstream file(directory + "/parameters.par");
    // the band of the mechanisms, which a build with an anelastic configuration requires
    file
        << "&equations\nMaterialFileName = 'material.yaml'\nFreqCentral = 0.5\nFreqRatio = 100\n/\n"
        << "&MeshNml\nMeshFile = '" << std::filesystem::absolute(tpath("Testing/mesh.h5")).string()
        << "'\nmeshgenerator = 'PUML'\n/\n"
        << "&Output\nOutputFile = 'output/data'\nReceiverOutput = 1\n"
        << "RFileName = 'receivers.dat'\npickdt = 0.01\n"
        << "iOutputMask = 1 1 1 1 1 1 1 1 1\n/\n"
        << "&AbortCriteria\nEndTime = 1.0\n/\n";
  }
  {
    // with the parameters of a poroelastic material as well, which the configuration a run takes
    // by default may have (the fluid of a sandstone saturated with water, as in the verification)
    std::ofstream file(directory + "/material.yaml");
    file << "!ConstantMap\nmap:\n  rho: 1\n  mu: 1\n  lambda: 1\n"
         << "  bulk_solid: 4\n  porosity: 0.2\n  permeability: 6e-13\n  tortuosity: 3\n"
         << "  bulk_fluid: 0.25\n  rho_fluid: 0.4\n  viscosity: 0.001\n";
  }
  {
    // inside, on the boundary (which the tolerance of the receivers takes), and beyond it
    std::ofstream file(directory + "/receivers.dat");
    file << "0.5 0.5 0.5\n\n1.0 0.25 0.75\n0.5 0.5 1.25\n";
  }
  const auto reportPath = directory + "/report.json";

  SUBCASE("With the whole mesh") {
    const int code = initializer::preflight(
        directory + "/parameters.par", {}, std::nullopt, {.reportPath = reportPath});
    CHECK(code == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    const auto report = content.str();
    CHECK(report.find("\"depth\": \"mesh\"") != std::string::npos);
    CHECK(report.find("The receiver 2 at (0.5, 0.5, 1.25)") != std::string::npos);
    CHECK(report.find("lies in no cell of the mesh: it lies outside the mesh, z = 1.25 not in "
                      "[0, 1]") != std::string::npos);
    CHECK(report.find("\"found\": 2") != std::string::npos);
    CHECK(report.find("\"5\": 24") != std::string::npos);
  }
  SUBCASE("With a layer in front of the absorbing boundary, which may hold them") {
    const int code =
        initializer::preflight(directory + "/parameters.par",
                               {"absorbinglayer.thickness=1", "absorbinglayer.cells=2"},
                               std::nullopt,
                               {.reportPath = reportPath});
    CHECK(code == 0);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    const auto report = content.str();
    CHECK(report.find("except in the layer in front of the absorbing boundary") !=
          std::string::npos);
    // six cells on each of the 24 faces
    CHECK(report.find("\"cells\": 144") != std::string::npos);
  }
  SUBCASE("With a layer that the face map gives") {
    {
      std::ofstream file(directory + "/facemap.yaml");
      file << "regular: 0\noutflow: {tags: 5, layer: {thickness: 1}}\n";
    }
    const int code =
        initializer::preflight(directory + "/parameters.par",
                               {"meshnml.facemapfile=facemap.yaml", "absorbinglayer.cells=2"},
                               std::nullopt,
                               {.reportPath = reportPath});
    CHECK(code == 0);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    CHECK(content.str().find("\"cells\": 144") != std::string::npos);
    CHECK(content.str().find("\"thickness\": 1") != std::string::npos);
    CHECK(content.str().find("\"extruded\": true") != std::string::npos);
  }
  SUBCASE("With a layer in the mesh, which adds no cells that may hold them") {
    const int code =
        initializer::preflight(directory + "/parameters.par",
                               {"absorbinglayer.thickness=1", "absorbinglayer.extrude=0"},
                               std::nullopt,
                               {.reportPath = reportPath});
    CHECK(code == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    CHECK(content.str().find("The receiver 2 at (0.5, 0.5, 1.25)") != std::string::npos);
    CHECK(content.str().find("\"extruded\": false") != std::string::npos);
    CHECK(content.str().find("\"cells\": 0") != std::string::npos);
  }
  SUBCASE("With a face map that does not know a tag of the mesh") {
    {
      std::ofstream file(directory + "/facemap.yaml");
      file << "regular: \"0\"\nfreeSurface: \"1\"\n";
    }
    const int code = initializer::preflight(directory + "/parameters.par",
                                            {"meshnml.facemapfile=facemap.yaml"},
                                            std::nullopt,
                                            {.reportPath = reportPath});
    CHECK(code == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    CHECK(content.str().find("The mesh has 24 faces with the boundary condition tag 5, which the "
                             "face map does not know") != std::string::npos);
  }
  SUBCASE("With the material model") {
    const int code =
        initializer::preflight(directory + "/parameters.par",
                               {"output.receiveroutput=0"},
                               std::nullopt,
                               {.reportPath = reportPath, .depth = initializer::CheckDepth::Model});
    CHECK(code == 0);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    const auto report = content.str();
    CHECK(report.find("\"evaluated\": true") != std::string::npos);
    CHECK(report.find("\"cells\": 24") != std::string::npos);
    CHECK(report.find("\"minTimestep\"") != std::string::npos);
    CHECK(report.find("\"supplied\": [") != std::string::npos);
  }
  SUBCASE("With the initial stress of the rock") {
    // an acoustic configuration has none; a porous rock weighs with the fluid in its pores
    const auto [rock, density] = dispatchConfig(defaultConfig(), [](auto cfg) {
      using MaterialT = model::MaterialOf<decltype(cfg)>;
      const bool porous = MaterialT::Type == model::MaterialType::Poroelastic;
      return std::pair<bool, double>(MaterialT::SupportsPlasticity, porous ? 0.88 : 1.0);
    });
    const double vertical = 9.81 * density;
    const auto writeStress = [&](double carried, const std::string& last) {
      // it grows from the top of the cube to its bottom
      std::ofstream file(directory + "/stress.yaml");
      file << "!AffineMap\nmatrix:\n  height: [0, 0, 1]\ntranslation:\n  height: -1\n"
           << "components: !PolynomialMap\n  map:\n    s_xx: [4, 0]\n    s_yy: [4, 0]\n"
           << "    s_zz: [" << carried * vertical << ", 0]\n    s_xy: [0, 0]\n    s_yz: [0, 0]\n"
           << "    " << last << ": [0, 0]\n    bulkFriction: [0, 0]\n    plastCo: [0, 1]\n";
    };
    {
      std::ofstream file(directory + "/facemap.yaml");
      file << "regular: 0\nfreeSurface: 5\n";
    }
    std::vector<std::string> overrides{"output.receiveroutput=0",
                                       "meshnml.facemapfile=facemap.yaml",
                                       "equilibrium.stressfile=stress.yaml"};
    const auto check = [&] {
      const int code = initializer::preflight(
          directory + "/parameters.par",
          overrides,
          std::nullopt,
          {.reportPath = reportPath, .depth = initializer::CheckDepth::Model});
      // (JSON is YAML as well)
      return std::pair(code, YAML::LoadFile(reportPath));
    };

    writeStress(1, "s_xz");
    {
      const auto [code, report] = check();
      CHECK(code == 0);
      const auto stress = report["initialStress"];
      REQUIRE(stress["evaluated"].as<bool>());
      CHECK(stress["file"].as<std::string>().find("stress.yaml") != std::string::npos);
      if (rock) {
        CHECK(stress["nodes"].as<int>() == report["mesh"]["vertices"].as<int>());
        CHECK(stress["cells"].as<int>() == 24);
        CHECK(stress["weightCarried"].as<double>() == doctest::Approx(1).epsilon(1e-5));
        CHECK(stress["missingForce"]["largest"]["value"].as<double>() < 1e-5);
        // the whole cube has a free surface here; at its bottom, the weight is on it
        CHECK(stress["surfaceTraction"]["faces"].as<int>() == 24);
        CHECK(stress["surfaceTraction"]["largest"]["value"].as<double>() ==
              doctest::Approx(vertical).epsilon(1e-5));
      } else {
        CHECK(stress["nodes"].as<int>() == 0);
      }
      CHECK_FALSE(stress["yielding"].IsDefined());
      CHECK_FALSE(stress["fault"].IsDefined());
    }

    if (rock) {
      // the file of the plasticity gives the stress if there is no other
      overrides = {"output.receiveroutput=0",
                   "equations.plasticity=1",
                   "equations.plasticityfilename=stress.yaml"};
      writeStress(0.5, "s_xz");
      const auto [code, report] = check();
      CHECK(code == 0);
      const auto stress = report["initialStress"];
      REQUIRE(stress["evaluated"].as<bool>());
      CHECK(stress["weightCarried"].as<double>() == doctest::Approx(0.5).epsilon(1e-5));
      CHECK(stress["missingForce"]["median"].as<double>() == doctest::Approx(0.5).epsilon(1e-5));
      CHECK(stress["yielding"]["of"].as<int>() == 24);
      CHECK_FALSE(stress["surfaceTraction"].IsDefined());
    }

    overrides.emplace_back("equilibrium.stressfile=stress.yaml");
    writeStress(1, "s_zx");
    CHECK(check().first == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    CHECK(content.str().find("does not supply s_xz, which the balance of the initial stress") !=
          std::string::npos);
  }
  SUBCASE("With a material model that misses a parameter") {
    {
      std::ofstream file(directory + "/material.yaml");
      file << "!ConstantMap\nmap:\n  rho: 1\n  mu: 1\n  lamda: 1\n";
    }
    const int code = initializer::preflight(directory + "/parameters.par",
                                            {"output.receiveroutput=0"},
                                            std::nullopt,
                                            {.reportPath = reportPath});
    CHECK(code == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    const auto report = content.str();
    const auto missing = report.find("names does not supply");
    REQUIRE(missing != std::string::npos);
    const auto needed = report.find("which the material", missing);
    REQUIRE(needed != std::string::npos);
    // the material of an anelastic or a porous configuration misses more than lambda, and an
    // anisotropic configuration then asks for its own moduli
    const auto names = report.substr(missing, needed - missing);
    CHECK((names.find("lambda") != std::string::npos || names.find("c11") != std::string::npos));
  }
  SUBCASE("With a boundary condition that names a quantity of no medium of the run") {
    {
      std::ofstream file(directory + "/boundary.yaml");
      file << "!ConstantMap\nmap:\n  map_v1_v1: -1\n  map_v1_w1: 1\n";
    }
    const int code = initializer::preflight(
        directory + "/parameters.par",
        {"output.receiveroutput=0", "equations.boundaryfilename=boundary.yaml"},
        std::nullopt,
        {.reportPath = reportPath, .depth = initializer::CheckDepth::Files});
    CHECK(code == 1);
    std::stringstream content;
    {
      const std::ifstream stream(reportPath);
      content << stream.rdbuf();
    }
    CHECK(
        content.str().find("names supplies map_v1_w1, but no medium of the run has such a term") !=
        std::string::npos);
  }
  SUBCASE("Without reading the whole mesh") {
    const int code =
        initializer::preflight(directory + "/parameters.par",
                               {},
                               std::nullopt,
                               {.reportPath = reportPath, .depth = initializer::CheckDepth::Files});
    CHECK(code == 0);
  }

  std::filesystem::remove_all(directory);
}

} // namespace seissol::unit_test
