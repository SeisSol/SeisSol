// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_MESHFILESAMPLE_T_H_
#define SEISSOL_TESTS_GEOMETRY_MESHFILESAMPLE_T_H_

#include <doctest.h>

#include "Common/Constants.h"
#include "Geometry/MeshDefinition.h"
#include "Geometry/MeshFileSample.h"
#include "Geometry/PUMLReader.h"
#include "Initializer/Parameters/LtsParameters.h"
#include "Initializer/Parameters/MeshParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Parallel/MPI.h"
#include "SeisSol.h"
#include "TestHelper.h"
#include "VertexOrderInvariance.t.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <hdf5.h>
#include <iostream>
#include <string>
#include <unistd.h>
#include <vector>

namespace seissol::unit_test {

namespace meshfilesampletest {

/// A mesh file on this rank alone, of rows of numbers; removed at the end of the scope.
class MeshFile {
  public:
  MeshFile()
      : path_("seissol-test-sample-" + std::to_string(::getpid()) + ".h5"),
        file_(H5Fcreate(path_.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT)) {}
  ~MeshFile() {
    close();
    static_cast<void>(std::remove(path_.c_str()));
  }
  MeshFile(const MeshFile&) = delete;
  MeshFile& operator=(const MeshFile&) = delete;
  MeshFile(MeshFile&&) = delete;
  MeshFile& operator=(MeshFile&&) = delete;

  template <typename T>
  void write(const char* name, hid_t type, const std::vector<T>& values, std::size_t columns) {
    const std::array<hsize_t, 2> extent{values.size() / std::max<std::size_t>(columns, 1), columns};
    const hid_t space = H5Screate_simple(columns > 0 ? 2 : 1, extent.data(), nullptr);
    const hid_t dataset =
        H5Dcreate2(file_, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(H5Dwrite(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) >= 0);
    H5Dclose(dataset);
    H5Sclose(space);
  }

  void close() {
    if (file_ >= 0) {
      H5Fclose(file_);
      file_ = -1;
    }
  }

  [[nodiscard]] initializer::parameters::MeshParameters parameters() const {
    initializer::parameters::MeshParameters mesh{};
    mesh.meshFileName = path_;
    mesh.scaling = Eigen::Matrix3d::Identity();
    mesh.displacement = Eigen::Vector3d::Zero();
    return mesh;
  }

  private:
  std::string path_;
  hid_t file_;
};

/// `count` cells in a row, the cell i with a corner at x = i and of the group `groupOf(i)`; and one
/// vertex more that no cell has, at x = -5.
template <typename Group>
void writeRow(MeshFile& file, std::size_t count, Group groupOf) {
  constexpr std::array<std::array<double, 3>, 4> Corners{
      {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -2}}};
  std::vector<double> geometry{-5.0, 0.0, 0.0};
  std::vector<std::uint64_t> connect;
  std::vector<int> groups;
  for (std::size_t cell = 0; cell < count; ++cell) {
    const auto x = static_cast<double>(cell);
    for (const auto& corner : Corners) {
      connect.push_back(geometry.size() / 3);
      geometry.insert(geometry.end(), {x + corner[0], corner[1], corner[2]});
    }
    groups.push_back(groupOf(cell));
  }
  file.write("connect", H5T_NATIVE_UINT64, connect, 4);
  file.write("geometry", H5T_NATIVE_DOUBLE, geometry, 3);
  file.write("group", H5T_NATIVE_INT, groups, 0);
  file.close();
}

} // namespace meshfilesampletest

TEST_CASE("The cells of a mesh file are those of the mesh of a run" *
          doctest::test_suite("geometry")) {
  std::cout.setstate(std::ios_base::failbit);
  seissol::initializer::parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.lts = seissol::initializer::parameters::LtsParameters(
      {2},
      1.0,
      0.01,
      false,
      100,
      false,
      1.0,
      seissol::initializer::parameters::AutoMergeCostBaseline::MaxWiggleFactor,
      seissol::initializer::parameters::LtsWeightsTypes::ExponentialWeights);
  seissolParameters.timeStepping.cfl = 1;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  seissolParameters.model.materialFileName = tpath("Testing/material.yaml");
  seissolParameters.model.useCellHomogenizedMaterial = true;
  seissolParameters.model.plasticity = false;
  const utils::Env env("SEISSOL_");
  seissol::SeisSol seissolInstance(seissolParameters, env);

  // as a run moves the vertices: one that turns the orientation around as well
  Eigen::Matrix3d scaling;
  scaling << 1.0, 0.25, 0.0, -0.1, 2.0, 0.0, 0.3, 0.0, 1e3;
  Eigen::Matrix3d mirrored = scaling;
  mirrored.col(1) *= -1;
  const Eigen::Vector3d displacement(0.1, -2.7, 4760209.9364);

  for (const std::string name : {"Testing/mesh.h5",
                                 "Testing/mesh-permuted.h5",
                                 "Testing/mesh-offgrid.h5",
                                 "Testing/mesh-offgrid-permuted.h5"}) {
    for (const auto& matrix : {scaling, mirrored}) {
      CAPTURE(name);
      const auto reader = vertexorderinvariancetest::readMesh(name, "None", seissolInstance);
      reader->displaceMesh(displacement);
      reader->scaleMesh(matrix);

      initializer::parameters::MeshParameters mesh{};
      mesh.meshFileName = tpath(name);
      mesh.scaling = matrix;
      mesh.displacement = displacement;
      const auto sample = geometry::sampleMeshFile(mesh, 1000000);
      REQUIRE(sample.has_value());
      REQUIRE(sample->cells.size() == sample->cellCount);
      if (seissol::Mpi::mpi.size() == 1) {
        CHECK(sample->cellCount == reader->getElements().size());
      }

      std::size_t different = 0;
      for (const auto& element : reader->getElements()) {
        const auto& cell = sample->cells.at(element.globalId);
        bool same = cell.id == element.globalId && cell.group == element.group;
        for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
          const auto& vertex = reader->getVertices()[element.vertices[k]].coords;
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            same = same && cell.vertices[k][d] == vertex[d] && sample->lower[d] <= vertex[d] &&
                   vertex[d] <= sample->upper[d];
          }
        }
        different += same ? 0 : 1;
        CHECK(std::binary_search(sample->groups.begin(), sample->groups.end(), element.group));
      }
      CHECK(different == 0);
    }
  }
  std::cout.clear();
}

TEST_CASE("The sample of a large mesh file has cells from all over it and of every group" *
          doctest::test_suite("geometry")) {
  if (seissol::Mpi::mpi.rank() != 0) {
    return;
  }
  constexpr std::size_t Count = 20000;
  meshfilesampletest::MeshFile file;
  // the group 7 has three cells only, amid those of the group 2
  meshfilesampletest::writeRow(file, Count, [](std::size_t cell) {
    if (cell >= 14321 && cell < 14324) {
      return 7;
    }
    return cell < 9000 ? 65 : 2;
  });
  const auto mesh = file.parameters();

  const auto all = geometry::sampleMeshFile(mesh, Count);
  REQUIRE(all.has_value());
  CHECK(all->cells.size() == Count);

  for (const std::size_t wanted : {std::size_t{1}, std::size_t{100}, std::size_t{3000}}) {
    CAPTURE(wanted);
    const auto sample = geometry::sampleMeshFile(mesh, wanted);
    REQUIRE(sample.has_value());
    CHECK(sample->cellCount == Count);
    CHECK(sample->groups == std::vector<int>{2, 7, 65});
    // around all vertices, also those of no cell
    CHECK(sample->lower == geometry::MeshFileSample::Point{-5, 0, -2});
    CHECK(sample->upper == geometry::MeshFileSample::Point{Count, 1, 0});
    // about as many as wanted, and some of every group; those of the whole file at their place
    CHECK(sample->cells.size() >= wanted);
    CHECK(sample->cells.size() <= wanted + std::min<std::size_t>(wanted, 1024) + 96);
    std::array<std::size_t, 3> ofGroup{};
    std::size_t largestGap = 0;
    std::size_t last = 0;
    for (std::size_t i = 0; i < sample->cells.size(); ++i) {
      const auto& cell = sample->cells[i];
      if (i > 0) {
        CHECK(cell.id > last);
        largestGap = std::max(largestGap, cell.id - last);
      }
      last = cell.id;
      const auto& other = all->cells[cell.id];
      const bool same =
          other.id == cell.id && other.group == cell.group && other.vertices == cell.vertices;
      CHECK(same);
      const std::size_t rare = cell.group == 7 ? 1 : 2;
      ofGroup[cell.group == 2 ? 0 : rare] += 1;
    }
    CHECK(ofGroup[0] >= 32);
    CHECK(ofGroup[1] == 3);
    CHECK(ofGroup[2] >= 32);
    if (wanted > 1) {
      CHECK(sample->cells.front().id == 0);
      CHECK(sample->cells.back().id == Count - 1);
      CHECK(largestGap <= 2 * Count / std::min<std::size_t>(wanted, 1024));
    }
  }
}

TEST_CASE("A file that is no mesh gives no sample" * doctest::test_suite("geometry")) {
  if (seissol::Mpi::mpi.rank() != 0) {
    return;
  }
  // HDF5 prints its error stack otherwise
  H5E_auto2_t print = nullptr;
  void* data = nullptr;
  H5Eget_auto2(H5E_DEFAULT, &print, &data);
  H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

  initializer::parameters::MeshParameters missing{};
  missing.meshFileName = "seissol-test-no-such-mesh.h5";
  CHECK_FALSE(geometry::sampleMeshFile(missing, 100).has_value());

  const std::vector<double> geometry{0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
  const std::vector<std::uint64_t> connect{0, 1, 2, 3};
  const std::vector<std::uint64_t> beyond{0, 1, 2, 4};
  SUBCASE("without groups") {
    meshfilesampletest::MeshFile file;
    file.write("connect", H5T_NATIVE_UINT64, connect, 4);
    file.write("geometry", H5T_NATIVE_DOUBLE, geometry, 3);
    file.close();
    CHECK_FALSE(geometry::sampleMeshFile(file.parameters(), 100).has_value());
  }
  SUBCASE("with a vertex that is not there") {
    meshfilesampletest::MeshFile file;
    file.write("connect", H5T_NATIVE_UINT64, beyond, 4);
    file.write("geometry", H5T_NATIVE_DOUBLE, geometry, 3);
    file.write("group", H5T_NATIVE_INT, std::vector<int>{1}, 0);
    file.close();
    CHECK_FALSE(geometry::sampleMeshFile(file.parameters(), 100).has_value());
  }
  SUBCASE("with points of a plane") {
    meshfilesampletest::MeshFile file;
    file.write("connect", H5T_NATIVE_UINT64, connect, 4);
    file.write("geometry", H5T_NATIVE_DOUBLE, geometry, 2);
    file.write("group", H5T_NATIVE_INT, std::vector<int>{1}, 0);
    file.close();
    CHECK_FALSE(geometry::sampleMeshFile(file.parameters(), 100).has_value());
  }
  SUBCASE("in one that is") {
    meshfilesampletest::MeshFile file;
    // the groups as a column of a table, too
    file.write("connect", H5T_NATIVE_UINT64, connect, 4);
    file.write("geometry", H5T_NATIVE_DOUBLE, geometry, 3);
    file.write("group", H5T_NATIVE_INT, std::vector<int>{1}, 1);
    file.close();
    const auto sample = geometry::sampleMeshFile(file.parameters(), 100);
    REQUIRE(sample.has_value());
    CHECK(sample.value().groups == std::vector<int>{1});
    CHECK(sample.value().cells.front().vertices ==
          std::array<geometry::MeshFileSample::Point, 4>{
              {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}});
  }
  H5Eset_auto2(H5E_DEFAULT, print, data);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_MESHFILESAMPLE_T_H_
