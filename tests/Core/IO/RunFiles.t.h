// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Instance/Geometry/Typedefs.h"
#include "Core/IO/Instance/Mesh/VtkHdf.h"
#include "Core/IO/Instance/Mesh/Xdmf.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/File/Hdf5Writer.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Dimension.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mpi.h>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::unit_test::runfiles {
using namespace seissol::io;

//! A plan writing @p values into a dataset of fixed size, as a checkpoint or a snapshot does.
inline writer::Writer fixedPlan(const std::string& path, const std::vector<double>& values) {
  writer::Writer plan;
  plan.addInstruction(std::make_shared<writer::instructions::Hdf5DataWrite>(
      writer::instructions::Hdf5Location(path, {"data"}),
      "values",
      writer::WriteInline::createArray<double>({values.size()}, values),
      datatype::inferDatatype<double>()));
  return plan;
}

//! A plan appending @p value to a dataset that grows with every write, as a time series does.
inline writer::Writer appendPlan(const std::string& path, double value) {
  writer::Writer plan;
  plan.addInstruction(std::make_shared<writer::instructions::Hdf5DataWrite>(
      writer::instructions::Hdf5Location(path, {"data"}),
      "series",
      writer::WriteInline::createShaped<double>({writer::Dimension::appended(1)}, {value}),
      datatype::inferDatatype<double>()));
  return plan;
}

//! The backups an earlier run left for the files whose names start with @p stem .
inline std::vector<std::string> backupsOf(const std::string& directory, const std::string& stem) {
  std::vector<std::string> found;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    const auto name = entry.path().filename().string();
    if (name.starts_with(stem) && name.find(".bak_") != std::string::npos) {
      found.push_back(entry.path().string());
    }
  }
  return found;
}

inline std::string textOf(const std::string& path) {
  std::ostringstream buffer;
  buffer << std::ifstream(path, std::ios::binary).rdbuf();
  return buffer.str();
}

inline std::vector<double> readBack(const std::string& path, const std::string& name) {
  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(path);
  hdf5.openGroup("data");
  auto values = hdf5.readData<double>(name);
  hdf5.closeGroup();
  hdf5.closeFile();
  return values;
}

TEST_CASE("IO/RunFiles: a new run replaces the files an earlier run left" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto path = dir.prefix() + "-checkpoint.h5";

  writer::file::RunFiles first;
  auto plan = fixedPlan(path, {1.0, 1.0});
  unit_test::io::runPlan(plan, MPI_COMM_SELF, &first);

  // the dataset is there already, but it belongs to the earlier run
  writer::file::RunFiles second;
  auto again = fixedPlan(path, {2.0, 2.0, 2.0});
  unit_test::io::runPlan(again, MPI_COMM_SELF, &second);

  CHECK(readBack(path, "values") == std::vector<double>{2.0, 2.0, 2.0});
}

TEST_CASE("IO/RunFiles: a run appends to what it wrote itself" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto path = dir.prefix() + "-series.h5";

  writer::file::RunFiles run;
  for (const double value : {1.0, 2.0, 3.0}) {
    auto plan = appendPlan(path, value);
    unit_test::io::runPlan(plan, MPI_COMM_SELF, &run);
  }
  CHECK(readBack(path, "series") == std::vector<double>{1.0, 2.0, 3.0});

  // a run resuming from a checkpoint writes a file of its own, and keeps the earlier one
  writer::file::RunFiles resumed;
  resumed.resumed = true;
  auto next = appendPlan(path, 4.0);
  unit_test::io::runPlan(next, MPI_COMM_SELF, &resumed);
  CHECK(readBack(path, "series") == std::vector<double>{4.0});
  const auto backups = backupsOf(dir.path, "out-series");
  REQUIRE(backups.size() == 1);
  CHECK(readBack(backups[0], "series") == std::vector<double>{1.0, 2.0, 3.0});

  // and a new run starts it over, without a backup
  writer::file::RunFiles fresh;
  auto first = appendPlan(path, 5.0);
  unit_test::io::runPlan(first, MPI_COMM_SELF, &fresh);
  CHECK(readBack(path, "series") == std::vector<double>{5.0});
  CHECK(backupsOf(dir.path, "out-series").size() == 1);
}

TEST_CASE("IO/RunFiles: a resumed time series is a file of its own" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;
  const std::vector<double> times{0.0, 0.25, 0.5, 0.75, 1.0};

  // the run before the checkpoint writes steps 0 to 2, the resumed one continues at step 3
  const auto run = [&](std::size_t from, std::size_t to, writer::file::RunFiles& files) {
    instance::mesh::VtkHdfWriter vtk(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, true, 0);
    vtk.addPointProjector([](double* target, std::size_t index) {
      std::copy_n(&unit_test::io::TestVertices[index][0][0], 4 * 3, target);
    });
    double value = 0;
    vtk.addCellData<double>("v1", {}, false, [&value](double* target, std::size_t index) {
      target[0] = value + static_cast<double>(index);
    });
    const auto plan = vtk.makeWriter();
    for (std::size_t counter = from; counter < to; ++counter) {
      value = times[counter];
      auto write = plan(dir.prefix(), counter, times[counter]);
      unit_test::io::runPlan(write, MPI_COMM_SELF, &files);
    }
  };
  writer::file::RunFiles before;
  run(0, 3, before);
  writer::file::RunFiles resumed;
  resumed.resumed = true;
  run(3, 5, resumed);

  REQUIRE(backupsOf(dir.path, "out-volume").size() == 1);

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(dir.prefix() + "-volume.vtkhdf");
  hdf5.openGroup("VTKHDF");
  // the file carries the mesh, and the two steps of the resumed run, counted from its start
  CHECK(hdf5.readData<std::int64_t>("NumberOfCells").size() == 1);
  CHECK(hdf5.readData<std::int64_t>("Connectivity").size() == Cells * 4);
  hdf5.openGroup("CellData");
  const auto v1 = hdf5.readData<double>("v1");
  REQUIRE(v1.size() == 2 * Cells);
  CHECK(v1[0] == doctest::Approx(times[3]));
  CHECK(v1[Cells] == doctest::Approx(times[4]));
  hdf5.closeGroup();
  hdf5.openGroup("Steps");
  CHECK(hdf5.readAttributeScalar<std::int64_t>("NSteps") == 2);
  CHECK(hdf5.readData<double>("Values") == std::vector<double>{times[3], times[4]});
  hdf5.openGroup("CellDataOffsets");
  CHECK(hdf5.readData<std::uint64_t>("v1") == std::vector<std::uint64_t>{0, Cells});
  hdf5.closeGroup();
  hdf5.closeGroup();
  // while the index of an output keeps counting across the runs
  hdf5.openGroup("FieldData");
  CHECK(hdf5.readData<std::size_t>("Index") == std::vector<std::size_t>{3, 4});
  hdf5.closeGroup();
  hdf5.closeGroup();
  hdf5.closeFile();
}

TEST_CASE("IO/RunFiles: a resumed Xdmf output describes its own files" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;

  const auto run = [&](std::size_t from, std::size_t to, writer::file::RunFiles& files) {
    // the binary backend, whose payload files are plain byte streams
    instance::mesh::XdmfWriter xdmf(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, true, 0);
    xdmf.addPointProjector([](double* target, std::size_t index) {
      std::copy_n(&unit_test::io::TestVertices[index][0][0], 4 * 3, target);
    });
    std::size_t current = 0;
    xdmf.addCellData<double>("v1", {}, false, [&current](double* target, std::size_t index) {
      target[0] = 10.0 * static_cast<double>(current) + static_cast<double>(index);
    });
    const auto plan = xdmf.makeWriter();
    for (std::size_t counter = from; counter < to; ++counter) {
      current = counter;
      auto write = plan(dir.prefix(), counter, static_cast<double>(counter));
      unit_test::io::runPlan(write, MPI_COMM_SELF, &files);
    }
  };
  writer::file::RunFiles before;
  run(0, 3, before);
  writer::file::RunFiles resumed;
  resumed.resumed = true;
  run(3, 5, resumed);

  // the mesh is described again, and the two steps of the resumed run lie at its start
  const auto xml = textOf(dir.prefix() + "-volume.xdmf");
  CHECK(xml.find("TopologyType=\"Tetrahedron\"") != std::string::npos);
  CHECK(xml.find("GeometryType=\"XYZ\"") != std::string::npos);
  CHECK(xml.find("step-3") != std::string::npos);
  CHECK(xml.find("step-4") != std::string::npos);
  CHECK(xml.find("step-2") == std::string::npos);

  // every file of the output was kept from the run before, with its extension
  CHECK(backupsOf(dir.path, "out-volume").size() == 4);
  CHECK(backupsOf(dir.path, "out-volume.bak_").size() == 1);
  for (const auto* const dataset : {"connect", "geometry", "v1"}) {
    CAPTURE(dataset);
    const auto backups = backupsOf(dir.path, "out-volume-data-" + std::string(dataset) + ".bak_");
    REQUIRE(backups.size() == 1);
    CHECK(backups[0].ends_with(".bin"));
  }
}

TEST_CASE("IO/RunFiles: the backup of an Xdmf file refers to the data of its own run" *
          doctest::test_suite("io")) {
  constexpr std::size_t Cells = 2;

  for (const bool binary : {true, false}) {
    CAPTURE(binary);
    const unit_test::io::TempDir dir;

    const auto run = [&](std::size_t from,
                         std::size_t to,
                         const std::vector<std::string>& fields,
                         writer::file::RunFiles& files) {
      instance::mesh::XdmfWriter xdmf(
          "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, binary, 0);
      xdmf.addPointProjector([](double* target, std::size_t index) {
        std::copy_n(&unit_test::io::TestVertices[index][0][0], 4 * 3, target);
      });
      for (const auto& field : fields) {
        xdmf.addCellData<double>(
            field, {}, false, [](double* target, std::size_t index) { target[0] = index; });
      }
      const auto plan = xdmf.makeWriter();
      for (std::size_t counter = from; counter < to; ++counter) {
        auto write = plan(dir.prefix(), counter, static_cast<double>(counter));
        unit_test::io::runPlan(write, MPI_COMM_SELF, &files);
      }
    };
    writer::file::RunFiles before;
    run(0, 3, {"v1", "v2"}, before);
    const auto written = textOf(dir.prefix() + "-volume.xdmf");
    // the resumed run writes one field only
    writer::file::RunFiles resumed;
    resumed.resumed = true;
    run(3, 5, {"v1"}, resumed);

    const auto backups = backupsOf(dir.path, "out-volume.bak_");
    REQUIRE(backups.size() == 1);
    const auto stamp = std::filesystem::path(backups[0]).stem().extension().string();
    REQUIRE(stamp.starts_with(".bak_"));

    // its text as it was, but for the names of the files that are backups now
    auto expected = written;
    const auto rename = [&expected](const std::string& from, const std::string& to) {
      std::size_t count = 0;
      for (auto at = expected.find(from); at != std::string::npos;
           at = expected.find(from, at + to.size())) {
        expected.replace(at, from.size(), to);
        ++count;
      }
      return count;
    };
    if (binary) {
      // two parts of the mesh and a field, in three steps; the other field has not been moved
      std::size_t count = 0;
      for (const auto* const dataset : {"connect", "geometry", "v1"}) {
        const auto name = ">out-volume-data-" + std::string(dataset);
        count += rename(name + ".bin<", name + stamp + ".bin<");
      }
      CHECK(count == 9);
      CHECK(std::filesystem::exists(dir.prefix() + "-volume-data-v2.bin"));
    } else {
      CHECK(rename(">out-volume-data.h5:/", ">out-volume-data" + stamp + ".h5:/") == 12);
    }
    CHECK(textOf(backups[0]) == expected);
    CHECK(expected != written);

    // and the new file refers to the new data
    CHECK(textOf(dir.prefix() + "-volume.xdmf").find(".bak_") == std::string::npos);
    // nothing else is left behind
    for (const auto& entry : std::filesystem::directory_iterator(dir.path)) {
      CHECK(entry.path().extension() != ".new");
    }
  }
}

TEST_CASE("IO/RunFiles: the backup of an Xdmf file is kept if its names cannot be changed" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const std::string time = "2026-01-31_12-00-00";
  const auto stamp = ".bak_" + time;
  const auto put = [&](const std::string& name, const std::string& text) {
    std::ofstream(dir.path + "/" + name, std::ios::binary) << text;
    writer::file::backUpFile(dir.path + "/" + name, time);
  };
  put("data.bin", "data");
  REQUIRE(std::filesystem::exists(dir.path + "/data" + stamp + ".bin"));

  // a directory (that is not empty) lies where the changed file is to be written
  const auto inTheWay = dir.path + "/volume" + stamp + ".xdmf.new";
  std::filesystem::create_directories(inTheWay + "/content");
  const std::string text = "<DataItem>data.bin</DataItem>";
  put("volume.xdmf", text);
  CHECK(textOf(dir.path + "/volume" + stamp + ".xdmf") == text);
  std::filesystem::remove_all(inTheWay);

  // without it, the same text is changed
  put("other.xdmf", text);
  CHECK(textOf(dir.path + "/other" + stamp + ".xdmf") ==
        "<DataItem>data" + stamp + ".bin</DataItem>");

  // an empty file stays one
  put("empty.xdmf", "");
  CHECK(std::filesystem::exists(dir.path + "/empty" + stamp + ".xdmf"));
  CHECK(textOf(dir.path + "/empty" + stamp + ".xdmf").empty());
}

TEST_CASE("IO/RunFiles: a binary write that does not append starts the file over" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto path = dir.prefix() + "-payload.bin";

  writer::module::SharedWrites run;
  const auto write = [&](const std::string& text, bool append) {
    writer::Writer plan;
    plan.addInstruction(std::make_shared<writer::instructions::BinaryWrite>(
        path, writer::WriteInline::createString(text), 0, append));
    unit_test::io::runPlan(plan, MPI_COMM_SELF, run);
  };
  const auto content = [&] {
    const std::ifstream stream(path);
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    return buffer.str();
  };

  write("a longer text of an earlier run", false);
  write("short", false);
  CHECK(content() == "short");

  write(", continued", true);
  CHECK(content() == "short, continued");
}

} // namespace seissol::unit_test::runfiles
