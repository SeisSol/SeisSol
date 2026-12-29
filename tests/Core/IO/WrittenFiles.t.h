// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Instance/Geometry/Typedefs.h"
#include "Core/IO/Instance/Mesh/VtkHdf.h"
#include "Core/IO/Instance/Mesh/Xdmf.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/IO/WrittenFiles.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace seissol::unit_test::writtenfiles {
using namespace seissol::io;

//! The files of a plan, by their names, with what the raw ones hold
using Planned = std::map<std::string, std::vector<std::string>>;

inline Planned plannedFiles(const writer::Writer& plan) {
  Planned planned;
  for (const auto& file : plan.files()) {
    // each file once
    CHECK(planned.emplace(file.name, file.datasets).second);
  }
  return planned;
}

TEST_CASE("IO/WrittenFiles: the files come in the order they were added, each once" *
          doctest::test_suite("io")) {
  WrittenFiles files;
  CHECK(files.describe("out").dump(-1) == "[]");

  files.add("out/run-volume-data-v1.bin", "volume", EarlierFile::Replaced, {"v1"});
  files.add("out/run-volume.xdmf", "volume");
  files.add("out/run-volume-data-v1.bin", "another");
  files.add("out/run-receiver-00001.dat", "receivers");
  files.add("out/run-checkpoint-0.h5", "checkpoint");
  files.add("out/run-energy.csv", "energy");

  CHECK(files.describe("out").dump(-1) ==
        R"([{"path":"run-volume-data-v1.bin","output":"volume","format":"binary",)"
        R"("datasets":["v1"]},)"
        R"({"path":"run-volume.xdmf","output":"volume","format":"xdmf"},)"
        R"({"path":"run-receiver-00001.dat","output":"receivers","format":"text"},)"
        R"({"path":"run-checkpoint-0.h5","output":"checkpoint","format":"hdf5"},)"
        R"({"path":"run-energy.csv","output":"energy","format":"csv"}])");
}

TEST_CASE("IO/WrittenFiles: the paths are relative to the given directory" *
          doctest::test_suite("io")) {
  const auto pathIn = [](const std::string& directory, const std::string& path) {
    WrittenFiles files;
    files.add(path, "energy");
    return files.describe(directory).asArray().at(0).find("path")->asString();
  };
  CHECK(pathIn("out", "out/run.csv") == "run.csv");
  CHECK(pathIn("out", "./out/run.csv") == "run.csv");
  CHECK(pathIn("./out", "out/deeper/run.csv") == "deeper/run.csv");
  CHECK(pathIn("out", "elsewhere/run.csv") == "../elsewhere/run.csv");
  CHECK(pathIn("", "run.csv") == "run.csv");
  CHECK(pathIn(".", "run.csv") == "run.csv");
  CHECK(pathIn("/scratch/out", "/scratch/out/run.csv") == "run.csv");
  // one that is given from the root stays so if the directory is not
  CHECK(pathIn("out", "/scratch/run.csv") == "/scratch/run.csv");
}

TEST_CASE("IO/WrittenFiles: an earlier file is listed as its backup, or as continued" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const std::string stamp = "2026-01-31_12-00-00";
  const auto touch = [&](const std::string& name) {
    std::ofstream(dir.path + "/" + name) << "earlier\n";
  };
  WrittenFiles files;
  files.setBackupStamp(stamp);
  const auto add = [&](const std::string& name, const std::string& output, EarlierFile earlier) {
    files.add(dir.path + "/" + name, output, earlier);
  };

  touch("run-energy.csv");
  touch("run-receiver-00001.dat");
  touch("run-flops.csv");
  add("run-energy.csv", "energy", EarlierFile::BackedUp);
  add("run-receiver-00001.dat", "receivers", EarlierFile::Continued);
  add("run-flops.csv", "flops", EarlierFile::Replaced);
  // where no file was, there is nothing to keep or to continue
  add("run-volume.xdmf", "volume", EarlierFile::BackedUp);
  add("run-receiver-00002.dat", "receivers", EarlierFile::Continued);
  // the next time, the run finds what it has written itself
  touch("run-volume.xdmf");
  touch("run-receiver-00002.dat");
  add("run-volume.xdmf", "volume", EarlierFile::BackedUp);
  add("run-receiver-00002.dat", "receivers", EarlierFile::Continued);

  CHECK(files.describe(dir.path).dump(-1) ==
        R"([{"path":"run-energy.bak_2026-01-31_12-00-00.csv","output":"energy","format":"csv",)"
        R"("backup":true},)"
        R"({"path":"run-energy.csv","output":"energy","format":"csv"},)"
        R"({"path":"run-receiver-00001.dat","output":"receivers","format":"text",)"
        R"("continued":true},)"
        R"({"path":"run-flops.csv","output":"flops","format":"csv"},)"
        R"({"path":"run-volume.xdmf","output":"volume","format":"xdmf"},)"
        R"({"path":"run-receiver-00002.dat","output":"receivers","format":"text"}])");

  // the earlier file does get the name that is listed
  writer::file::backUpFile(dir.path + "/run-energy.csv", stamp);
  CHECK(std::filesystem::exists(dir.path + "/run-energy.bak_" + stamp + ".csv"));
}

TEST_CASE("IO/WrittenFiles: a plan names its files, and what the raw ones hold" *
          doctest::test_suite("io")) {
  constexpr std::size_t Cells = 2;
  const auto fill = [](auto& output) {
    output.addPointProjector([](double* target, std::size_t index) {
      std::copy_n(&unit_test::io::TestVertices[index][0][0], 4 * 3, target);
    });
    for (const auto* const field : {"v1", "stress xx"}) {
      output.template addCellData<double>(
          field, {}, false, [](double* target, std::size_t index) { target[0] = index; });
    }
    return output.makeWriter();
  };
  const auto xdmf = [&](bool binary) {
    instance::mesh::XdmfWriter output(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, binary, 0);
    return fill(output);
  };

  SUBCASE("Xdmf with raw binary files") {
    const auto plan = xdmf(true);
    CHECK(plannedFiles(plan("out", 0, 0.0)) ==
          Planned{{"out-volume-data-connect.bin", {"connect"}},
                  {"out-volume-data-geometry.bin", {"geometry"}},
                  {"out-volume-data-v1.bin", {"v1"}},
                  {"out-volume-data-stress_xx.bin", {"stress xx"}},
                  {"out-volume.xdmf", {}}});
  }
  SUBCASE("Xdmf with an HDF5 file") {
    const auto plan = xdmf(false);
    CHECK(plannedFiles(plan("out", 0, 0.0)) ==
          Planned{{"out-volume-data.h5", {}}, {"out-volume.xdmf", {}}});
  }
  SUBCASE("VTKHDF") {
    instance::mesh::VtkHdfWriter output(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, true, 0);
    const auto plan = fill(output);
    CHECK(plannedFiles(plan("out", 0, 0.0)) == Planned{{"out-volume.vtkhdf", {}}});
  }
  SUBCASE("several writes to one raw file") {
    writer::Writer plan;
    for (const auto* const dataset : {"first", "second", "first"}) {
      const auto write = std::make_shared<writer::instructions::BinaryWrite>(
          "out.bin", writer::WriteInline::createString("text"), 1, true);
      write->dataset = dataset;
      plan.addInstruction(write);
    }
    CHECK(plannedFiles(plan) == Planned{{"out.bin", {"first", "second"}}});
  }
}

} // namespace seissol::unit_test::writtenfiles
