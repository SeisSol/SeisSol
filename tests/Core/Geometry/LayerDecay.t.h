// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_LAYERDECAY_T_H_
#define SEISSOL_TESTS_GEOMETRY_LAYERDECAY_T_H_

#include "BoxMesh.t.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/LayerDecay.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <mpi.h>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

namespace layerdecaytest {

using initializer::parameters::AbsorbingLayer;
using initializer::parameters::AbsorbingLayerParameters;

/// The decay in a layer that starts at the thickness of `layer` away from its faces, at `distance`
/// from them.
inline double decayAt(const AbsorbingLayer& layer, double distance) {
  return layer.decay(std::max(0.0, 1 - distance / layer.thickness));
}

/// Holds the decay in the layers `layers` of `mesh` against `expected`, which takes the position of
/// a vertex and whether its cell is one that was put in front of the mesh. Returns the number of
/// cells on all ranks in which the waves decay.
template <typename F>
std::size_t checkDecays(const geometry::MeshReader& mesh,
                        const AbsorbingLayerParameters& layers,
                        const F& expected) {
  const auto decays = geometry::layerDecays(mesh, layers);
  const auto& elements = mesh.getElements();
  REQUIRE(decays.size() == elements.size() * Cell::NumVertices);
  std::size_t damped = 0;
  for (const auto& element : elements) {
    bool decaysInCell = false;
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      const auto& xyz = mesh.getVertices()[element.vertices[i]].coords;
      CAPTURE(xyz[0]);
      CAPTURE(xyz[1]);
      CAPTURE(xyz[2]);
      const auto decay = decays[element.localId * Cell::NumVertices + i];
      CHECK(decay == doctest::Approx(expected(Eigen::Vector3d(xyz[0], xyz[1], xyz[2]),
                                              element.extruded.hasValue())));
      decaysInCell = decaysInCell || decay > 0;
    }
    damped += decaysInCell ? 1 : 0;
  }
  return Mpi::mpi.allreduce(damped, MPI_SUM);
}

} // namespace layerdecaytest

TEST_CASE("The waves decay in the cells of the mesh close to its boundary" *
          doctest::test_suite("geometry")) {
  using namespace layerdecaytest;
  // cells in front of the upper end of x, and layers in the mesh at the ends of y and the lower one
  // of z; none at the lower end of x and at the free surface
  const auto node = YAML::Load(R"(
        regular: 0, 6
        freeSurface: 1
        outflow:
            - 10
            - tags: 11
              layer: {thickness: 1.5, extrude: true}
            - tags: 12
              layer: none
            - tags: 13
              layer: {thickness: 2.5, strength: 1}
    )");
  const auto faceMap = parseFaceMap(node);
  const AbsorbingLayer general{.thickness = 1.75, .strength = 2, .output = false, .extrude = false};
  const AbsorbingLayerParameters layers{
      .general = general, .ofTags = parseAbsorbingLayers(node, general), .cells = 2, .growth = 1};
  const geometry::BoxMeshSpec spec{.cubes = {4, 3, 2},
                                   .origin = {-2, 0, 0},
                                   .extent = {4, 3, 2},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{12, 11}, {13, 10}, {10, 1}}},
                                   .group = {}};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap, {}, layers);
  const auto damped =
      checkDecays(*reader, layers, [&](const Eigen::Vector3d& position, bool extruded) {
        const auto inFront =
            extruded ? layers.at(11).decay((position(0) - 2) / layers.at(11).thickness) : 0.0;
        // the layers in the mesh go on in the cells in front of it, as its sides do
        return std::max({inFront,
                         decayAt(layers.at(13), position(1)),
                         decayAt(layers.at(10), 3 - position(1)),
                         decayAt(layers.at(10), position(2))});
      });
  // the layer at the lower end of z reaches beyond the middle, and so into all cells
  CHECK(damped == 6 * 4 * 3 * 2 + 3 * 2 * (2 * 3 * 2));
}

TEST_CASE("A layer in the mesh reaches across ranks" * doctest::test_suite("geometry")) {
  using namespace layerdecaytest;
  const auto faceMap = parseFaceMap(YAML::Load("{regular: 0, freeSurface: 1, outflow: 5}"));
  // turned about the z axis, so that no face of the layer lies along an axis
  const Eigen::Matrix3d turned =
      Eigen::AngleAxisd(0.4, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  const initializer::parameters::MeshTransform transform{.displacement = {0.5, -1, 3},
                                                         .scaling = turned};
  const geometry::BoxMeshSpec spec{.cubes = {8, 2, 2},
                                   .origin = {0, 0, 0},
                                   .extent = {8, 2, 2},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 1}, {1, 1}, {1, 1}}},
                                   .group = {}};
  // to the sixth layer of cubes; the vertices at its inner end are not in it any more
  const AbsorbingLayerParameters layers{
      .general = {.thickness = 6, .strength = 2, .output = false, .extrude = false},
      .ofTags = {},
      .cells = 0,
      .growth = 1};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap, transform, layers);
  CHECK(reader->getExtrudedCells().empty());
  const auto damped = checkDecays(*reader, layers, [&](const Eigen::Vector3d& position, bool) {
    const Eigen::Vector3d original = turned.transpose() * position - transform.displacement;
    return decayAt(layers.general, original(0));
  });
  CHECK(damped == 6 * 6 * 2 * 2);

  // a layer in which nothing decays
  auto idle = layers;
  idle.general.strength = 0;
  CHECK(checkDecays(*reader, idle, [](const Eigen::Vector3d&, bool) { return 0.0; }) == 0);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_LAYERDECAY_T_H_
