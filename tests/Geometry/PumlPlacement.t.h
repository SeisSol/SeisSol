// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_PUMLPLACEMENT_T_H_
#define SEISSOL_TESTS_GEOMETRY_PUMLPLACEMENT_T_H_

// What a run makes of a mesh file beyond the cells it lists: where it puts the vertices (displaced
// first, and scaled then), and whether it takes the mesh for a periodic one.

#include <doctest.h>

#include "Common/Constants.h"
#include "Geometry/MeshDefinition.h"
#include "Geometry/PUMLReader.h"
#include "Initializer/Clustering/Clustering.h"
#include "Initializer/Clustering/VertexWeights/WeightsModels.h"
#include "Initializer/FaceMap.h"
#include "Initializer/Parameters/LtsParameters.h"
#include "Initializer/Parameters/MeshParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Parallel/MPI.h"
#include "Parallel/SystemInfo.h"
#include "SeisSol.h"
#include "TestHelper.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <hdf5.h>
#include <iostream>
#include <mpi.h>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace pumlplacementtest {

/// a cell of mesh.h5 as PUMLReader hands it out
struct PlacedCell {
  double timestep{0};
  /// six times the volume, positive for the orientation MeshReader::verifyMeshOrientation takes
  double orientedVolume{0};
  Eigen::Vector3d center{Eigen::Vector3d::Zero()};
};

/// the cells of mesh.h5, displaced and scaled, by their ids in the file; on all ranks
inline std::vector<PlacedCell> placedCells(const Eigen::Vector3d& displacement,
                                           const Eigen::Matrix3d& scaling) {
  using namespace seissol::initializer;
  std::cout.setstate(std::ios_base::failbit);

  parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.lts =
      parameters::LtsParameters({2},
                                1.0,
                                0.01,
                                false,
                                100,
                                false,
                                1.0,
                                parameters::AutoMergeCostBaseline::MaxWiggleFactor,
                                parameters::LtsWeightsTypes::ExponentialWeights);
  seissolParameters.timeStepping.cfl = 1;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  seissolParameters.model.freqCentral = 0.5;
  seissolParameters.model.freqRatio = 100;
  seissolParameters.model.materialFileNames = {tpath("Testing/material.yaml")};
  seissolParameters.model.useCellHomogenizedMaterial = false;
  seissolParameters.model.plasticity = false;
  const utils::Env env("SEISSOL_");
  const seissol::SystemInfo systemInfo;
  seissol::SeisSol seissolInstance(seissolParameters, env, systemInfo);

  const auto faceMap = defaultFaceMap();
  const ClusteringConfig config{.rate = {2},
                                .vertexWeightElement = 1,
                                .vertexWeightDynamicRupture = 1,
                                .vertexWeightFreeSurfaceWithGravity = 1,
                                .faceMap = &faceMap,
                                .configCostFactors = {}};
  Clustering clustering(config, seissolInstance);
  ExponentialWeights weightModel;
  const auto reader = seissol::geometry::PUMLReader(tpath("Testing/mesh.h5"),
                                                    "Default",
                                                    faceMap,
                                                    parameters::BoundaryFormat::I32,
                                                    parameters::TopologyFormat::Geometric,
                                                    &clustering,
                                                    &weightModel,
                                                    1.0,
                                                    displacement,
                                                    scaling);
  std::cout.clear();

  constexpr std::size_t Cells = 24;
  constexpr std::size_t Values = 5;
  std::vector<double> values(Cells * Values);
  for (const auto& element : reader.getElements()) {
    std::array<Eigen::Vector3d, Cell::NumVertices> vertices;
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      const auto& coords = reader.getVertices()[element.vertices[i]].coords;
      vertices[i] = Eigen::Vector3d(coords[0], coords[1], coords[2]);
    }
    const Eigen::Vector3d center = (vertices[0] + vertices[1] + vertices[2] + vertices[3]) / 4;
    auto* cell = &values.at(element.globalId * Values);
    cell[0] = element.timestep;
    cell[1] =
        (vertices[1] - vertices[0]).cross(vertices[2] - vertices[0]).dot(vertices[3] - vertices[0]);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      cell[2 + d] = center[d];
    }
  }
  // every cell is on one rank
  seissol::Mpi::mpi.allreduceContainer(values, MPI_SUM);

  std::vector<PlacedCell> cells(Cells);
  for (std::size_t i = 0; i < Cells; ++i) {
    const auto* cell = &values[i * Values];
    cells[i].timestep = cell[0];
    cells[i].orientedVolume = cell[1];
    cells[i].center = Eigen::Vector3d(cell[2], cell[3], cell[4]);
  }
  return cells;
}

inline bool same(double a, double b) { return std::abs(a - b) <= 1e-10 * std::abs(b); }

/// a mesh file without format attributes, apart from `attribute` for the topology, with the
/// dataset `name`; as far as topologyFormatOf looks at it
inline auto topologyFormatWith(const std::string& name, const std::string& attribute = "") {
  const auto directory = createTemporaryDirectory("seissoltopology");
  const auto file = directory + "/mesh.h5";
  const hid_t target = H5Fcreate(file.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (!name.empty()) {
    const hsize_t size = 1;
    const hid_t space = H5Screate_simple(1, &size, nullptr);
    H5Dclose(H5Dcreate2(
        target, name.c_str(), H5T_STD_U64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
    H5Sclose(space);
  }
  if (!attribute.empty()) {
    const hid_t space = H5Screate(H5S_SCALAR);
    const hid_t type = H5Tcopy(H5T_C_S1);
    H5Tset_size(type, attribute.size());
    const hid_t handle =
        H5Acreate2(target, "topology-format", type, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(handle, type, attribute.data());
    H5Aclose(handle);
    H5Tclose(type);
    H5Sclose(space);
  }
  std::cout.setstate(std::ios_base::failbit);
  const auto format = seissol::geometry::topologyFormatOf(target);
  std::cout.clear();
  H5Fclose(target);
  std::filesystem::remove_all(directory);
  return format;
}

} // namespace pumlplacementtest

TEST_CASE("PUMLReader takes the time steps of the displaced and scaled mesh" *
          doctest::test_suite("geometry")) {
  using namespace pumlplacementtest;
  const Eigen::Matrix3d unscaled = Eigen::Matrix3d::Identity();
  const auto plain = placedCells(Eigen::Vector3d::Zero(), unscaled);

  // The cells with y <= 0.5 have one material, all others another one. Displaced along y by far
  // more than the size of the mesh, all cells have the one or the other.
  const auto below = placedCells(Eigen::Vector3d(0.0, -1024.0, 0.0), unscaled);
  const auto above = placedCells(Eigen::Vector3d(0.0, 1024.0, 0.0), unscaled);
  const auto aboveScaled = placedCells(Eigen::Vector3d(0.0, 1024.0, 0.0), 4.0 * unscaled);

  std::size_t likeBelow = 0;
  std::size_t likeAbove = 0;
  for (std::size_t cell = 0; cell < plain.size(); ++cell) {
    CAPTURE(cell);
    REQUIRE(plain[cell].timestep > 0);
    CHECK_FALSE(same(below[cell].timestep, above[cell].timestep));
    likeBelow += same(plain[cell].timestep, below[cell].timestep) ? 1 : 0;
    likeAbove += same(plain[cell].timestep, above[cell].timestep) ? 1 : 0;
    // four times the size, and hence four times the time step
    CHECK(same(aboveScaled[cell].timestep, 4.0 * above[cell].timestep));
  }
  CHECK(likeBelow > 0);
  CHECK(likeAbove > 0);
  CHECK(likeBelow + likeAbove == plain.size());
}

TEST_CASE("PUMLReader displaces the mesh first, and scales it then" *
          doctest::test_suite("geometry")) {
  using namespace pumlplacementtest;
  const auto plain = placedCells(Eigen::Vector3d::Zero(), Eigen::Matrix3d::Identity());

  const Eigen::Vector3d displacement(0.5, -2.0, 8.0);
  Eigen::Matrix3d sheared;
  sheared << 2.0, 0.5, 0.0, 0.0, 1.0, 0.25, 0.5, 0.0, 4.0;
  Eigen::Matrix3d mirrored = sheared;
  mirrored.row(2) *= -1.0;
  for (const auto& scaling : {sheared, mirrored}) {
    const auto placed = placedCells(displacement, scaling);
    for (std::size_t cell = 0; cell < plain.size(); ++cell) {
      CAPTURE(cell);
      const Eigen::Vector3d center = scaling * (plain[cell].center + displacement);
      CHECK((placed[cell].center - center).norm() <= 1e-12 * center.norm());
      // the cells keep the orientation that MeshReader::verifyMeshOrientation wants, also where
      // the scaling mirrors them
      CHECK(plain[cell].orientedVolume * placed[cell].orientedVolume > 0);
      CHECK(same(std::abs(placed[cell].orientedVolume),
                 std::abs(plain[cell].orientedVolume * scaling.determinant())));
    }
  }
}

TEST_CASE("A mesh file with /identify or /topology is periodic without saying so" *
          doctest::test_suite("geometry")) {
  using pumlplacementtest::topologyFormatWith;
  using seissol::initializer::parameters::TopologyFormat;
  CHECK(topologyFormatWith("") == TopologyFormat::Geometric);
  CHECK(topologyFormatWith("identify") == TopologyFormat::IdentifyVertex);
  CHECK(topologyFormatWith("topology") == TopologyFormat::IdentifyFace);
  // what the file says goes first
  CHECK(topologyFormatWith("identify", "geometric") == TopologyFormat::Geometric);
  CHECK(topologyFormatWith("identify", "identify-vertex") == TopologyFormat::IdentifyVertex);
  CHECK(topologyFormatWith("topology", "identify-face") == TopologyFormat::IdentifyFace);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_PUMLPLACEMENT_T_H_
