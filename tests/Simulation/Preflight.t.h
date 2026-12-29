// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Filesystem.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/GmshNodes.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/PointMapper.h"
#include "Simulation/Preflight.h"
#include "Simulation/PreflightMesh.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <hdf5.h>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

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

TEST_CASE("The check of a run finds the points in curved cells" *
          doctest::test_suite("initializer")) {
  using geometry::CellTransform;
  // (without curved cells in the build, the run refuses the mesh)
  if constexpr (BuildCurvilinear) {
    for (const auto* mesh : {"Testing/cube2-o2-permuted.h5", "Testing/cube2-o3.h5"}) {
      const auto path = tpath(mesh);
      CAPTURE(path);
      const hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      REQUIRE(file >= 0);
      const auto read = [&]<typename T>(const char* name, hid_t type, std::vector<T>& values) {
        const hid_t dataset = H5Dopen2(file, name, H5P_DEFAULT);
        const hid_t space = H5Dget_space(dataset);
        values.resize(static_cast<std::size_t>(H5Sget_simple_extent_npoints(space)));
        CHECK(H5Dread(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) >= 0);
        H5Sclose(space);
        H5Dclose(dataset);
      };
      std::vector<double> vertices;
      std::vector<std::uint64_t> connect;
      std::vector<std::uint8_t> orders;
      std::vector<std::uint64_t> offsets;
      std::vector<double> others;
      read("/geometry", H5T_NATIVE_DOUBLE, vertices);
      read("/connect", H5T_NATIVE_UINT64, connect);
      read("/order", H5T_NATIVE_UINT8, orders);
      read("/geometry_ho_offsets", H5T_NATIVE_UINT64, offsets);
      read("/geometry_ho", H5T_NATIVE_DOUBLE, others);
      H5Fclose(file);

      initializer::meshscan::MeshScanSettings settings;
      settings.file = path;
      settings.transform.displacement = {3, -4, 5};
      settings.transform.scaling = Eigen::Vector3d(100, 50, 200).asDiagonal();
      // the cells in several parts, whose nodes start within those of the file
      settings.chunk = 7;

      // points of every cell, close to its faces as well
      initializer::meshscan::CellPoints receivers;
      std::vector<std::size_t> cells;
      for (std::size_t cell = 0; cell < orders.size(); ++cell) {
        std::array<CellTransform::VectorEigenT, Cell::NumVertices> corners;
        for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
          corners[k] = CellTransform::VectorEigenT(
              &vertices[Cell::Dim * connect[Cell::NumVertices * cell + k]]);
        }
        const geometry::IsoparametricTransform map(
            orders[cell],
            geometry::latticeNodesFromGmsh(
                orders[cell], orders[cell], corners, &others[offsets[cell]], {0, 1, 2, 3}));
        for (const auto& point : {CellTransform::VectorEigenT(0.25, 0.25, 0.25),
                                  CellTransform::VectorEigenT(0.001, 0.4, 0.3),
                                  CellTransform::VectorEigenT(0.3, 0.001, 0.4),
                                  CellTransform::VectorEigenT(0.4, 0.3, 0.001),
                                  CellTransform::VectorEigenT(0.299, 0.4, 0.3)}) {
          receivers.points.emplace_back(settings.transform(map.refToSpace(point)));
          cells.push_back(cell);
        }
      }
      receivers.tolerance = initializer::ReceiverTolerance;
      auto sources = receivers;
      sources.tolerance = initializer::SourceTolerance;
      initializer::meshscan::FaultPoints faultReceivers;
      initializer::meshscan::scanMesh(settings, receivers, sources, faultReceivers);

      std::size_t missed = 0;
      for (std::size_t i = 0; i < cells.size(); ++i) {
        missed += receivers.found[i].cell == cells[i] ? 0 : 1;
        missed += sources.found[i].cell == cells[i] ? 0 : 1;
      }
      CHECK(missed == 0);
    }
  }
}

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
    // by default may have (the fluid of a sandstone saturated with water, as in the verification),
    // and those of a damaged one, in its elastic limit
    std::ofstream file(directory + "/material.yaml");
    file << "!ConstantMap\nmap:\n  rho: 1\n  mu: 1\n  lambda: 1\n"
         << "  bulk_solid: 4\n  porosity: 0.2\n  permeability: 6e-13\n  tortuosity: 3\n"
         << "  bulk_fluid: 0.25\n  rho_fluid: 0.4\n  viscosity: 0.001\n"
         << "  mu0: 1\n  lambda0: 1\n  gammaR: 0\n  xi0: 0.8\n  Cd: 0\n  eps_xx0: 0\n"
         << "  eps_yy0: 0\n  eps_zz0: 0\n  eps_xy0: 0\n  eps_yz0: 0\n  eps_xz0: 0\n";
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
    // what the material of the configuration a run takes by default misses: lambda, among more for
    // an anelastic or a porous one, or the moduli of an anisotropic one, which takes lambda and mu
    // only together
    using DefaultMaterial =
        model::MaterialOf<std::tuple_element_t<0, std::tuple<SEISSOL_CONFIG_TYPES>>>;
    const auto listed = report.substr(missing, needed - missing);
    if constexpr (std::is_same_v<DefaultMaterial, model::AnisotropicMaterial>) {
      CHECK(listed.find("c11") != std::string::npos);
    } else {
      CHECK(listed.find("lambda") != std::string::npos);
    }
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
