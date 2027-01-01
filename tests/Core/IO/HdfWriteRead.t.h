// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Instance/Geometry/Geometry.h"
#include "Core/IO/Instance/Geometry/Typedefs.h"
#include "Core/IO/Instance/Mesh/VtkHdf.h"
#include "Core/IO/Instance/Mesh/Xdmf.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <hdf5.h>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace hdfwritereadtest {
using namespace seissol::io;

inline std::string readFile(const std::string& path) {
  const std::ifstream stream(path);
  REQUIRE(stream.good());
  std::ostringstream buffer;
  buffer << stream.rdbuf();
  return buffer.str();
}

//! Fills the four corners of tetrahedron @p index, as the output does for degree 0.
inline void projectTestCell(double* target, std::size_t index) {
  std::copy_n(&unit_test::io::TestVertices[index][0][0], 4 * 3, target);
}

} // namespace hdfwritereadtest

using namespace hdfwritereadtest;

// ---------------------------------------------------------------------------
// VTKHDF: write a small mesh and read the file back
// ---------------------------------------------------------------------------

TEST_CASE("IO/VtkHdf: the written file is a well-formed unstructured grid" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;
  const auto pointsPerCell =
      instance::geometry::numPoints(1, instance::geometry::Shape::Tetrahedron);

  instance::mesh::VtkHdfWriter vtk(
      "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, false, 0);
  vtk.addPointProjector(projectTestCell);
  vtk.addCellData<std::int32_t>(
      "clustering", {}, true, [](std::int32_t* target, std::size_t index) {
        target[0] = static_cast<std::int32_t>(10 + index);
      });
  vtk.addCellData<double>("v1", {}, false, [](double* target, std::size_t index) {
    target[0] = 0.5 * static_cast<double>(index);
  });

  auto plan = vtk.makeWriter()(dir.prefix(), 0, 0.0);
  unit_test::io::runPlan(plan, MPI_COMM_SELF);

  const auto path = dir.prefix() + "-volume-0.vtkhdf";
  REQUIRE(std::filesystem::exists(path));

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(path);
  hdf5.openGroup("VTKHDF");

  const auto version = hdf5.readAttribute<std::int64_t>("Version");
  REQUIRE(version.size() == 2);
  CHECK(version[0] == 1);

  CHECK(hdf5.readData<std::int64_t>("NumberOfCells").at(0) == static_cast<std::int64_t>(Cells));
  CHECK(hdf5.readData<std::int64_t>("NumberOfPoints").at(0) ==
        static_cast<std::int64_t>(Cells * pointsPerCell));
  CHECK(hdf5.readData<std::int64_t>("NumberOfConnectivityIds").at(0) ==
        static_cast<std::int64_t>(Cells * pointsPerCell));

  // one offset per cell plus the closing one; the last must equal the connectivity length
  const auto offsets = hdf5.readData<std::int64_t>("Offsets");
  REQUIRE(offsets.size() == Cells + 1);
  for (std::size_t i = 0; i < offsets.size(); ++i) {
    CHECK(offsets[i] == static_cast<std::int64_t>(i * pointsPerCell));
  }

  const auto connectivity = hdf5.readData<std::int64_t>("Connectivity");
  REQUIRE(connectivity.size() == Cells * pointsPerCell);
  for (std::size_t i = 0; i < connectivity.size(); ++i) {
    CHECK(connectivity[i] == static_cast<std::int64_t>(i));
  }

  const auto types = hdf5.readData<std::uint8_t>("Types");
  REQUIRE(types.size() == Cells);
  for (const auto type : types) {
    CHECK(type == instance::geometry::vtkType(instance::geometry::Shape::Tetrahedron));
  }

  // the points come back in the order the projector wrote them
  const auto points = hdf5.readData<double>("Points");
  REQUIRE(points.size() == Cells * pointsPerCell * 3);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t vertex = 0; vertex < 4; ++vertex) {
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK(points[(cell * pointsPerCell + vertex) * 3 + d] ==
              doctest::Approx(unit_test::io::TestVertices[cell][vertex][d]));
      }
    }
  }

  hdf5.openGroup("CellData");
  const auto clustering = hdf5.readData<std::int32_t>("clustering");
  REQUIRE(clustering.size() == Cells);
  CHECK(clustering[0] == 10);
  CHECK(clustering[1] == 11);

  const auto v1 = hdf5.readData<double>("v1");
  REQUIRE(v1.size() == Cells);
  CHECK(v1[0] == doctest::Approx(0.0));
  CHECK(v1[1] == doctest::Approx(0.5));
  hdf5.closeGroup();

  hdf5.openGroup("FieldData");
  CHECK(hdf5.readData<double>("Time").at(0) == doctest::Approx(0.0));
  hdf5.closeGroup();

  hdf5.closeGroup();
  hdf5.closeFile();
}

TEST_CASE("IO/VtkHdf: a time series is one file with a Steps group" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;
  const auto pointsPerCell =
      instance::geometry::numPoints(1, instance::geometry::Shape::Tetrahedron);

  instance::mesh::VtkHdfWriter vtk(
      "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, true, 0);
  vtk.addPointProjector(projectTestCell);
  double value = 0;
  vtk.addCellData<double>("v1", {}, false, [&value](double* target, std::size_t index) {
    target[0] = value + static_cast<double>(index);
  });

  const auto plan = vtk.makeWriter();
  const std::vector<double> times{0.0, 0.25, 0.5};
  seissol::io::writer::module::SharedWrites run;
  for (std::size_t step = 0; step < times.size(); ++step) {
    value = times[step];
    auto write = plan(dir.prefix(), step, times[step]);
    unit_test::io::runPlan(write, MPI_COMM_SELF, run);
  }

  // one file, without a step counter in its name
  const auto path = dir.prefix() + "-volume.vtkhdf";
  REQUIRE(std::filesystem::exists(path));
  CHECK_FALSE(std::filesystem::exists(dir.prefix() + "-volume-0.vtkhdf"));

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(path);
  hdf5.openGroup("VTKHDF");

  const auto version = hdf5.readAttribute<std::int64_t>("Version");
  REQUIRE(version.size() == 2);
  CHECK(version[0] == 2);

  // the mesh is written once, as a single part
  CHECK(hdf5.readData<std::int64_t>("NumberOfCells").size() == 1);
  CHECK(hdf5.readData<std::int64_t>("NumberOfPoints").at(0) ==
        static_cast<std::int64_t>(Cells * pointsPerCell));
  CHECK(hdf5.readData<std::int64_t>("Connectivity").size() == Cells * pointsPerCell);
  CHECK(hdf5.readData<std::uint8_t>("Types").size() == Cells);

  // ... and the attribute data grows by one step per write, as one flat array that the step
  // offsets slice, not as an array with a step dimension of its own
  hdf5.openGroup("CellData");
  CHECK(hdf5.dataRowSize("v1") == 1);
  const auto v1 = hdf5.readData<double>("v1");
  REQUIRE(v1.size() == times.size() * Cells);
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(v1[step * Cells] == doctest::Approx(times[step]));
    CHECK(v1[step * Cells + 1] == doctest::Approx(times[step] + 1.0));
  }
  hdf5.closeGroup();

  hdf5.openGroup("Steps");
  CHECK(hdf5.readAttributeScalar<std::int64_t>("NSteps") ==
        static_cast<std::int64_t>(times.size()));

  const auto values = hdf5.readData<double>("Values");
  REQUIRE(values.size() == times.size());
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(values[step] == doctest::Approx(times[step]));
  }

  // the mesh does not change, so every step reads it from the same place
  for (const auto* name : {"PartOffsets", "PointOffsets", "CellOffsets", "ConnectivityIdOffsets"}) {
    const auto offsets = hdf5.readData<std::uint64_t>(name);
    REQUIRE_MESSAGE(offsets.size() == times.size(), name);
    for (const auto offset : offsets) {
      CHECK_MESSAGE(offset == 0, name);
    }
  }
  // a reader needs the component and tuple count of the field data to slice it
  hdf5.openGroup("FieldDataSizes");
  const auto sizes = hdf5.readData<std::int64_t>("Time");
  REQUIRE(sizes.size() == times.size() * 2);
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(sizes[step * 2] == 1);
    CHECK(sizes[step * 2 + 1] == 1);
  }
  hdf5.closeGroup();

  const auto parts = hdf5.readData<std::int64_t>("NumberOfParts");
  REQUIRE(parts.size() == times.size());
  for (const auto part : parts) {
    CHECK(part == 1);
  }

  // the changing data does, so its offset advances by one step's worth each time
  hdf5.openGroup("CellDataOffsets");
  const auto dataOffsets = hdf5.readData<std::uint64_t>("v1");
  REQUIRE(dataOffsets.size() == times.size());
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(dataOffsets[step] == step * Cells);
  }
  hdf5.closeGroup();

  hdf5.closeGroup();
  hdf5.closeGroup();
  hdf5.closeFile();
}

TEST_CASE("IO/VtkHdf: field data may hold several tuples per step" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;

  instance::mesh::VtkHdfWriter vtk(
      "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, true, 0);
  vtk.addPointProjector(projectTestCell);
  vtk.addCellData<double>("v1", {}, false, [](double* target, std::size_t index) {
    target[0] = static_cast<double>(index);
  });

  // a step contributes as many tuples as it happens to have; a reader takes them apart with the
  // offsets and sizes rather than by assuming a count
  const std::vector<std::size_t> tuplesPerStep{2, 1, 3};
  vtk.addStepFieldData<double>("samples", {2}, [&tuplesPerStep](std::size_t counter, double time) {
    std::vector<double> values;
    for (std::size_t tuple = 0; tuple < tuplesPerStep.at(counter); ++tuple) {
      values.push_back(time);
      values.push_back(static_cast<double>(tuple));
    }
    return values;
  });

  const auto plan = vtk.makeWriter();
  const std::vector<double> times{0.0, 0.25, 0.5};
  seissol::io::writer::module::SharedWrites run;
  for (std::size_t step = 0; step < times.size(); ++step) {
    auto write = plan(dir.prefix(), step, times[step]);
    unit_test::io::runPlan(write, MPI_COMM_SELF, run);
  }

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(dir.prefix() + "-volume.vtkhdf");
  hdf5.openGroup("VTKHDF");

  hdf5.openGroup("FieldData");
  const auto samples = hdf5.readData<double>("samples");
  // the dataset grew by the tuples of each step, not by one entry per step
  const auto totalTuples =
      std::accumulate(tuplesPerStep.begin(), tuplesPerStep.end(), std::size_t{0});
  REQUIRE(samples.size() == totalTuples * 2);
  CHECK(hdf5.dataRowSize("samples") == 2);
  hdf5.closeGroup();

  hdf5.openGroup("Steps");

  hdf5.openGroup("FieldDataOffsets");
  const auto offsets = hdf5.readData<std::uint64_t>("samples");
  REQUIRE(offsets.size() == times.size());
  std::size_t running = 0;
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(offsets[step] == running);
    running += tuplesPerStep[step];
  }
  hdf5.closeGroup();

  hdf5.openGroup("FieldDataSizes");
  const auto sizes = hdf5.readData<std::int64_t>("samples");
  REQUIRE(sizes.size() == times.size() * 2);
  for (std::size_t step = 0; step < times.size(); ++step) {
    CHECK(sizes[step * 2] == 2);
    CHECK(sizes[step * 2 + 1] == static_cast<std::int64_t>(tuplesPerStep[step]));
  }
  hdf5.closeGroup();

  hdf5.closeGroup();

  // and the values of a step sit where its offset says they do
  for (std::size_t step = 0; step < times.size(); ++step) {
    const auto start = std::accumulate(
        tuplesPerStep.begin(), tuplesPerStep.begin() + static_cast<long>(step), std::size_t{0});
    for (std::size_t tuple = 0; tuple < tuplesPerStep[step]; ++tuple) {
      CHECK(samples[(start + tuple) * 2] == doctest::Approx(times[step]));
      CHECK(samples[(start + tuple) * 2 + 1] == doctest::Approx(static_cast<double>(tuple)));
    }
  }

  hdf5.closeGroup();
  hdf5.closeFile();
}

TEST_CASE("IO/VtkHdf: a compressed file holds the same data" * doctest::test_suite("io")) {
  // Enough cells that the dataset does not fit into a single chunk, so that the chunking is
  // exercised rather than bypassed.
  constexpr std::size_t Cells = 200000;
  const auto pointsPerCell =
      instance::geometry::numPoints(1, instance::geometry::Shape::Tetrahedron);

  const auto write = [&](const unit_test::io::TempDir& dir, std::int32_t compress) {
    instance::mesh::VtkHdfWriter vtk(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, false, compress);
    vtk.addPointProjector([](double* target, std::size_t index) {
      for (std::size_t vertex = 0; vertex < 4; ++vertex) {
        target[vertex * 3 + 0] = static_cast<double>(index);
        target[vertex * 3 + 1] = static_cast<double>(vertex);
        target[vertex * 3 + 2] = 0.0;
      }
    });
    vtk.addCellData<double>("v1", {}, false, [](double* target, std::size_t index) {
      target[0] = static_cast<double>(index % 3);
    });
    auto plan = vtk.makeWriter()(dir.prefix(), 0, 0.0);
    unit_test::io::runPlan(plan, MPI_COMM_SELF);
    return dir.prefix() + "-volume-0.vtkhdf";
  };

  const unit_test::io::TempDir plainDir;
  const unit_test::io::TempDir compressedDir;
  const auto plain = write(plainDir, 0);
  const auto compressed = write(compressedDir, 6);

  CHECK(std::filesystem::file_size(compressed) < std::filesystem::file_size(plain));

  // compression must not change what is stored
  for (const auto& path : {plain, compressed}) {
    reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
    hdf5.openFile(path);
    hdf5.openGroup("VTKHDF");

    const auto connectivity = hdf5.readData<std::int64_t>("Connectivity");
    REQUIRE(connectivity.size() == Cells * pointsPerCell);
    CHECK(connectivity.front() == 0);
    CHECK(connectivity.back() == static_cast<std::int64_t>(Cells * pointsPerCell - 1));

    hdf5.openGroup("CellData");
    const auto values = hdf5.readData<double>("v1");
    REQUIRE(values.size() == Cells);
    for (std::size_t index = 0; index < Cells; index += 4096) {
      CHECK(values[index] == doctest::Approx(static_cast<double>(index % 3)));
    }
    hdf5.closeGroup();

    hdf5.closeGroup();
    hdf5.closeFile();
  }
}

TEST_CASE("IO/VtkHdf: an incremental snapshot links to the constant data" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;
  const auto pointsPerCell =
      instance::geometry::numPoints(1, instance::geometry::Shape::Tetrahedron);

  instance::mesh::VtkHdfWriter vtk(
      "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, false, 0, true);
  vtk.addPointProjector(projectTestCell);
  vtk.addCellData<std::int32_t>(
      "clustering", {}, true, [](std::int32_t* target, std::size_t index) {
        target[0] = static_cast<std::int32_t>(10 + index);
      });
  double value = 0;
  vtk.addCellData<double>("v1", {}, false, [&value](double* target, std::size_t index) {
    target[0] = value + static_cast<double>(index);
  });

  const auto plan = vtk.makeWriter();
  const std::vector<double> times{0.0, 0.25};
  // start at a counter other than zero, as a run resuming from a checkpoint does
  constexpr std::size_t FirstCounter = 7;
  seissol::io::writer::module::SharedWrites run;
  for (std::size_t step = 0; step < times.size(); ++step) {
    value = times[step];
    auto write = plan(dir.prefix(), FirstCounter + step, times[step]);
    unit_test::io::runPlan(write, MPI_COMM_SELF, run);
  }

  // the geometry and the constant cell data go into one file of their own, named after the first
  // output of this run rather than after counter zero
  const auto constFile = dir.prefix() + "-volume-const-" + std::to_string(FirstCounter) + ".vtkhdf";
  REQUIRE(std::filesystem::exists(constFile));

  for (std::size_t step = 0; step < times.size(); ++step) {
    const auto path = dir.prefix() + "-volume-" + std::to_string(FirstCounter + step) + ".vtkhdf";
    REQUIRE_MESSAGE(std::filesystem::exists(path), "missing ", path);

    // a snapshot only holds what changes: what stays the same is a link into the constant file
    // (its size says nothing here, with two cells the links take more room than the data)
    {
      const hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      REQUIRE(file >= 0);
      const auto linkType = [file](const char* name) {
        H5L_info_t info{};
        REQUIRE(H5Lget_info(file, name, &info, H5P_DEFAULT) >= 0);
        return info.type;
      };
      CHECK(linkType("VTKHDF/Points") == H5L_TYPE_EXTERNAL);
      CHECK(linkType("VTKHDF/Connectivity") == H5L_TYPE_EXTERNAL);
      CHECK(linkType("VTKHDF/CellData/clustering") == H5L_TYPE_EXTERNAL);
      CHECK(linkType("VTKHDF/CellData/v1") == H5L_TYPE_HARD);
      H5Fclose(file);
    }

    // ... and the links make it look complete to a reader
    reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
    hdf5.openFile(path);
    hdf5.openGroup("VTKHDF");

    const auto connectivity = hdf5.readData<std::int64_t>("Connectivity");
    REQUIRE(connectivity.size() == Cells * pointsPerCell);
    CHECK(connectivity.back() == static_cast<std::int64_t>(Cells * pointsPerCell - 1));

    const auto points = hdf5.readData<double>("Points");
    REQUIRE(points.size() == Cells * pointsPerCell * 3);
    CHECK(points[0] == doctest::Approx(unit_test::io::TestVertices[0][0][0]));

    hdf5.openGroup("CellData");
    const auto clustering = hdf5.readData<std::int32_t>("clustering");
    REQUIRE(clustering.size() == Cells);
    CHECK(clustering[0] == 10);

    // the changing data is in the snapshot itself, and differs per step
    const auto v1 = hdf5.readData<double>("v1");
    REQUIRE(v1.size() == Cells);
    CHECK(v1[0] == doctest::Approx(times[step]));
    CHECK(v1[1] == doctest::Approx(times[step] + 1.0));
    hdf5.closeGroup();

    hdf5.closeGroup();
    hdf5.closeFile();
  }
}

TEST_CASE("IO/VtkHdf: cells share their corners at order 0" * doctest::test_suite("io")) {
  // the unit cube as six tetrahedra: the cells write twenty-four corners between them, but the
  // cube has only eight
  constexpr double Vertices[8][3] = {
      {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {1, 1, 1}};
  constexpr std::size_t Cells[6][4] = {
      {0, 1, 3, 7}, {0, 1, 7, 5}, {0, 5, 7, 4}, {0, 3, 2, 7}, {0, 6, 4, 7}, {0, 2, 6, 7}};

  const unit_test::io::TempDir dir;
  instance::geometry::WriterConfig config;
  config.order = 0;
  config.format = instance::geometry::WriterFormat::Vtk;

  instance::geometry::GeometryWriter geometry(
      "volume",
      6,
      instance::geometry::Shape::Tetrahedron,
      config,
      1,
      [&](double* target, std::size_t cell, std::size_t /*subcell*/) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
          for (std::size_t d = 0; d < 3; ++d) {
            target[corner * 3 + d] = Vertices[Cells[cell][corner]][d];
          }
        }
      });
  geometry.addGeometryOutput<double>(
      "v1", {}, false, [](double* target, std::size_t cell, std::size_t /*subcell*/) {
        target[0] = static_cast<double>(cell);
      });

  auto plan = geometry.makeWriter()(dir.prefix(), 0, 0.0);
  unit_test::io::runPlan(plan, MPI_COMM_SELF);

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(dir.prefix() + "-volume-0.vtkhdf");
  hdf5.openGroup("VTKHDF");

  CHECK(hdf5.readData<std::int64_t>("NumberOfCells").at(0) == 6);
  CHECK(hdf5.readData<std::int64_t>("NumberOfPoints").at(0) == 8);
  // the connectivity keeps one entry per corner of every cell
  CHECK(hdf5.readData<std::int64_t>("NumberOfConnectivityIds").at(0) == 24);

  const auto offsets = hdf5.readData<std::int64_t>("Offsets");
  REQUIRE(offsets.size() == 7);
  CHECK(offsets.back() == 24);

  // every corner still resolves to the coordinates the projector gave it
  const auto connectivity = hdf5.readData<std::int64_t>("Connectivity");
  const auto points = hdf5.readData<double>("Points");
  REQUIRE(connectivity.size() == 24);
  REQUIRE(points.size() == 8 * 3);
  for (std::size_t cell = 0; cell < 6; ++cell) {
    for (std::size_t corner = 0; corner < 4; ++corner) {
      const auto point = connectivity[cell * 4 + corner];
      REQUIRE(point >= 0);
      REQUIRE(static_cast<std::size_t>(point) < 8);
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK(points[point * 3 + d] == doctest::Approx(Vertices[Cells[cell][corner]][d]));
      }
    }
  }

  hdf5.openGroup("CellData");
  const auto values = hdf5.readData<double>("v1");
  REQUIRE(values.size() == 6);
  for (std::size_t cell = 0; cell < 6; ++cell) {
    CHECK(values[cell] == doctest::Approx(static_cast<double>(cell)));
  }
  hdf5.closeGroup();

  hdf5.closeGroup();
  hdf5.closeFile();
}

// ---------------------------------------------------------------------------
// Plain datasets
// ---------------------------------------------------------------------------

TEST_CASE("IO/Hdf5: a dataset without an entry on any rank" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto path = dir.prefix() + "-empty.h5";
  const std::vector<double> none;

  writer::Writer plan;
  plan.addInstruction(std::make_shared<writer::instructions::Hdf5DataWrite>(
      writer::instructions::Hdf5Location(path, {"group"}),
      "values",
      writer::WriteBuffer::create(none.data(), none.size()),
      datatype::inferDatatype<double>()));
  unit_test::io::runPlan(plan, MPI_COMM_SELF);

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(path);
  hdf5.openGroup("group");
  CHECK(hdf5.dataCount("values") == 0);
  CHECK(hdf5.readData<double>("values").empty());
  hdf5.closeGroup();
  hdf5.closeFile();
}

// ---------------------------------------------------------------------------
// Xdmf: the declared dimensions have to match the payload that is written
// ---------------------------------------------------------------------------

TEST_CASE("IO/Xdmf: the XML describes the payload that was written" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  constexpr std::size_t Cells = 2;
  const auto pointsPerCell =
      instance::geometry::numPoints(1, instance::geometry::Shape::Tetrahedron);

  instance::mesh::XdmfWriter xdmf(
      "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, false, 0);
  xdmf.addPointProjector(projectTestCell);
  xdmf.addCellData<double>("v1", {}, false, [](double* target, std::size_t index) {
    target[0] = 0.5 * static_cast<double>(index);
  });

  auto plan = xdmf.makeWriter()(dir.prefix(), 0, 0.0);
  unit_test::io::runPlan(plan, MPI_COMM_SELF);

  const auto xml = readFile(dir.prefix() + "-volume.xdmf");

  // the topology and geometry sizes are the first thing a reader trusts
  CHECK(xml.find("TopologyType=\"Tetrahedron\"") != std::string::npos);
  CHECK(xml.find("NumberOfElements=\"" + std::to_string(Cells) + "\"") != std::string::npos);
  CHECK(xml.find("Dimensions=\"" + std::to_string(Cells * pointsPerCell) + " 3\"") !=
        std::string::npos);
  CHECK(xml.find("Dimensions=\"" + std::to_string(Cells) + " " + std::to_string(pointsPerCell) +
                 "\"") != std::string::npos);
  CHECK(xml.find("Name=\"v1\"") != std::string::npos);
  CHECK(xml.find("Center=\"Cell\"") != std::string::npos);

  // the payload the XML points at has to exist and hold what was announced
  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(dir.prefix() + "-volume-data.h5");
  // the mesh is named as in a mesh file: one row per cell, and one per point with its coordinates
  CHECK(hdf5.dataCount("connect") == Cells);
  CHECK(hdf5.dataRowSize("connect") == pointsPerCell);
  CHECK(hdf5.dataCount("geometry") == Cells * pointsPerCell);
  CHECK(hdf5.dataRowSize("geometry") == 3);
  const auto geometry = hdf5.readData<double>("geometry");
  REQUIRE(geometry.size() == Cells * pointsPerCell * 3);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t vertex = 0; vertex < 4; ++vertex) {
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK(geometry[(cell * pointsPerCell + vertex) * 3 + d] ==
              doctest::Approx(unit_test::io::TestVertices[cell][vertex][d]));
      }
    }
  }
  hdf5.closeFile();
}

TEST_CASE("IO/Xdmf: every dataset has a name of its own, taken from the data" *
          doctest::test_suite("io")) {
  constexpr std::size_t Cells = 2;
  constexpr std::size_t Steps = 2;

  struct Field {
    std::string name;
    //! in the Xdmf file
    std::string shown;
    //! the name of the file or the HDF5 dataset
    std::string dataset;
  };
  const std::vector<Field> fields{
      {.name = "v1", .shown = "v1", .dataset = "v1"},
      {.name = "s_xx", .shown = "s_xx", .dataset = "s_xx"},
      {.name = "global-id", .shown = "global-id", .dataset = "global-id"},
      // the same name again, and one that some file systems take for the same
      {.name = "v1", .shown = "v1.2", .dataset = "v1.2"},
      {.name = "V1", .shown = "V1", .dataset = "V1.3"},
      // a name that looks like the replacement of another one
      {.name = "v1.2", .shown = "v1.2.2", .dataset = "v1_2"},
      // characters with a meaning in a path, or in the reference to the data
      {.name = "p/q", .shown = "p/q", .dataset = "p_q"},
      {.name = "p:q r", .shown = "p:q r", .dataset = "p_q_r"},
      {.name = "p q", .shown = "p q", .dataset = "p_q.2"},
      // the names of the mesh
      {.name = "connect", .shown = "connect", .dataset = "connect.2"},
      {.name = "Geometry", .shown = "Geometry", .dataset = "Geometry.2"},
      // the names of the datatypes in the HDF5 file, which are v1_Type and w_Type_Type here
      {.name = "v1_Type", .shown = "v1_Type", .dataset = "v1_Type.2"},
      {.name = "w_Type", .shown = "w_Type", .dataset = "w_Type"},
      {.name = "w", .shown = "w", .dataset = "w.2"},
      {.name = "", .shown = "", .dataset = "_"},
  };
  const auto value = [](std::size_t field, std::size_t step, std::size_t cell) {
    return static_cast<double>(100 * field + 10 * step + cell);
  };

  for (const bool binary : {true, false}) {
    CAPTURE(binary);
    const unit_test::io::TempDir dir;
    instance::mesh::XdmfWriter xdmf(
        "volume", Cells, instance::geometry::Shape::Tetrahedron, 0, binary, 0);
    xdmf.addPointProjector(projectTestCell);
    std::size_t current = 0;
    for (std::size_t i = 0; i < fields.size(); ++i) {
      xdmf.addCellData<double>(
          fields[i].name, {}, false, [&current, &value, i](double* target, std::size_t index) {
            target[0] = value(i, current, index);
          });
    }
    writer::module::SharedWrites run;
    const auto writer = xdmf.makeWriter();
    for (std::size_t step = 0; step < Steps; ++step) {
      current = step;
      auto plan = writer(dir.prefix(), step, static_cast<double>(step));
      unit_test::io::runPlan(plan, MPI_COMM_SELF, run);
    }

    const auto xml = readFile(dir.prefix() + "-volume.xdmf");
    const auto dataPath = dir.prefix() + "-volume-data";
    // what a reference to a dataset is made of, besides its name
    auto front = ">" + std::filesystem::path(dataPath).filename().string();
    front += binary ? "-" : ".h5:/";
    const std::string back = binary ? ".bin<" : "<";
    const auto isReferenced = [&](const std::string& dataset) {
      auto reference = front;
      reference += dataset;
      reference += back;
      return xml.find(reference) != std::string::npos;
    };
    CHECK(isReferenced("connect"));
    CHECK(isReferenced("geometry"));

    for (std::size_t i = 0; i < fields.size(); ++i) {
      const auto& field = fields[i];
      CAPTURE(field.name);
      CAPTURE(field.dataset);
      CHECK(xml.find("Name=\"" + field.shown + "\"") != std::string::npos);
      CHECK(isReferenced(field.dataset));

      std::vector<double> expected;
      for (std::size_t step = 0; step < Steps; ++step) {
        for (std::size_t cell = 0; cell < Cells; ++cell) {
          expected.push_back(value(i, step, cell));
        }
      }
      if (binary) {
        const auto content = readFile(dataPath + "-" + field.dataset + ".bin");
        REQUIRE(content.size() == expected.size() * sizeof(double));
        std::vector<double> written(expected.size());
        std::memcpy(written.data(), content.data(), content.size());
        CHECK(written == expected);
      } else {
        reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
        hdf5.openFile(dataPath + ".h5");
        CHECK(hdf5.dataCount(field.dataset) == Steps);
        CHECK(hdf5.readData<double>(field.dataset) == expected);
        hdf5.closeFile();
      }
    }
  }
}

} // namespace seissol::unit_test
