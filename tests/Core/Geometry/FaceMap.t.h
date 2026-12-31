// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/BasicTypedefs.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/FaceMap.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

TEST_CASE("Default face map" * doctest::test_suite("initializer")) {
  const auto map = defaultFaceMap();

  CHECK(map.at(0) == FaceType::Regular);
  CHECK(map.at(1) == FaceType::FreeSurface);
  CHECK(map.at(2) == FaceType::FreeSurfaceGravity);
  CHECK(map.at(3) == FaceType::DynamicRupture);
  CHECK(map.at(4) == FaceType::Dirichlet);
  CHECK(map.at(5) == FaceType::Outflow);
  CHECK(map.at(6) == FaceType::Regular);
  CHECK(map.at(7) == FaceType::Analytical);
  for (std::size_t i = 8; i <= 64; ++i) {
    CHECK_FALSE(map.at(i).has_value());
  }
  CHECK(map.at(65) == FaceType::DynamicRupture);
  CHECK(map.at(66) == FaceType::DynamicRupture);
  CHECK(map.at(100) == FaceType::DynamicRupture);
  CHECK(map.at(1000) == FaceType::DynamicRupture);
  CHECK(map.at(10000) == FaceType::DynamicRupture);
}

TEST_CASE("Default face map as input" * doctest::test_suite("initializer")) {
  const auto node = YAML::Load(R"(
        regular:
            - 0
            - 6
        freeSurface:
            - 1
        freeSurfaceGravity:
            - 2
        dynamicRupture:
            - 3
            - 65- # note the open range
        dirichlet:
            - 4
        outflow:
            - 5
        analytical:
            - 7
    )");
  const auto map = parseFaceMap(node);

  CHECK(map.at(0) == FaceType::Regular);
  CHECK(map.at(1) == FaceType::FreeSurface);
  CHECK(map.at(2) == FaceType::FreeSurfaceGravity);
  CHECK(map.at(3) == FaceType::DynamicRupture);
  CHECK(map.at(4) == FaceType::Dirichlet);
  CHECK(map.at(5) == FaceType::Outflow);
  CHECK(map.at(6) == FaceType::Regular);
  CHECK(map.at(7) == FaceType::Analytical);
  for (std::size_t i = 8; i <= 64; ++i) {
    CHECK_FALSE(map.at(i).has_value());
  }
  CHECK(map.at(65) == FaceType::DynamicRupture);
  CHECK(map.at(66) == FaceType::DynamicRupture);
  CHECK(map.at(100) == FaceType::DynamicRupture);
  CHECK(map.at(1000) == FaceType::DynamicRupture);
  CHECK(map.at(10000) == FaceType::DynamicRupture);
}

TEST_CASE("Custom face map input" * doctest::test_suite("initializer")) {
  const auto node = YAML::Load(R"(
        regular: 1, 3
        dynamicRupture:
            - 4
            - 6-10
            - 102-
        outflow: [2,5,11]
        dirichlet: 23
        freeSurface: 40-41, 44
        freeSurfaceGravity: [50-51, 54]
        analytical: []
        roller: 60-62
        fixed: 63
    )");
  const auto map = parseFaceMap(node);

  CHECK_FALSE(map.at(0).has_value());
  CHECK_FALSE(map.at(12).has_value());
  CHECK_FALSE(map.at(13).has_value());

  CHECK(map.at(1) == FaceType::Regular);
  CHECK(map.at(3) == FaceType::Regular);

  CHECK(map.at(4) == FaceType::DynamicRupture);
  CHECK(map.at(6) == FaceType::DynamicRupture);
  CHECK(map.at(7) == FaceType::DynamicRupture);
  CHECK(map.at(8) == FaceType::DynamicRupture);
  CHECK(map.at(9) == FaceType::DynamicRupture);
  CHECK(map.at(10) == FaceType::DynamicRupture);
  CHECK(map.at(102) == FaceType::DynamicRupture);
  CHECK(map.at(103) == FaceType::DynamicRupture);

  CHECK(map.at(2) == FaceType::Outflow);
  CHECK(map.at(5) == FaceType::Outflow);
  CHECK(map.at(11) == FaceType::Outflow);

  CHECK(map.at(23) == FaceType::Dirichlet);

  CHECK(map.at(40) == FaceType::FreeSurface);
  CHECK(map.at(41) == FaceType::FreeSurface);
  CHECK(map.at(44) == FaceType::FreeSurface);

  CHECK(map.at(50) == FaceType::FreeSurfaceGravity);
  CHECK(map.at(51) == FaceType::FreeSurfaceGravity);
  CHECK(map.at(54) == FaceType::FreeSurfaceGravity);

  CHECK(map.at(60) == FaceType::Roller);
  CHECK(map.at(62) == FaceType::Roller);
  CHECK(map.at(63) == FaceType::Fixed);
}

TEST_CASE("Face map from a file" * doctest::test_suite("initializer")) {
  const std::string path = "facemap-test.yaml";
  {
    std::ofstream file(path);
    file << "regular: 0\nfreeSurface: 9\ndynamicRupture: 3, 65-\n";
  }
  const auto map = parseFaceMap(loadFaceMap(path));
  CHECK(std::remove(path.c_str()) == 0);

  CHECK(map.at(0) == FaceType::Regular);
  CHECK(map.at(9) == FaceType::FreeSurface);
  CHECK(map.at(3) == FaceType::DynamicRupture);
  CHECK(map.at(70) == FaceType::DynamicRupture);
  CHECK_FALSE(map.at(1).has_value());
}

TEST_CASE("Face map entries that are maps" * doctest::test_suite("initializer")) {
  const auto node = YAML::Load(R"(
        regular:
            - 0, 6
            - tags: 100-110
              numflux: rusanov
            - groups: 2, 5-
              numflux: rusanov
            - tags: [120, 130-139]
        dynamicRupture:
            - 3
            - tags: 65-99
        outflow:
            tags: 5
    )");

  // the tags of the entries that are maps belong to their face type
  const auto map = parseFaceMap(node);
  CHECK(map.at(0) == FaceType::Regular);
  CHECK(map.at(100) == FaceType::Regular);
  CHECK(map.at(110) == FaceType::Regular);
  CHECK(map.at(120) == FaceType::Regular);
  CHECK(map.at(135) == FaceType::Regular);
  CHECK(map.at(70) == FaceType::DynamicRupture);
  CHECK(map.at(5) == FaceType::Outflow);
  CHECK_FALSE(map.at(111).has_value());
  // the groups of an entry are no tags
  CHECK_FALSE(map.at(2).has_value());

  // every entry, with its number among those of its type
  const std::array<std::pair<FaceType, std::size_t>, 7> expected{{{FaceType::Regular, 1},
                                                                  {FaceType::Regular, 2},
                                                                  {FaceType::Regular, 3},
                                                                  {FaceType::Regular, 4},
                                                                  {FaceType::DynamicRupture, 1},
                                                                  {FaceType::DynamicRupture, 2},
                                                                  {FaceType::Outflow, 1}}};
  std::size_t entries = 0;
  std::size_t maps = 0;
  forEachFaceMapEntry(node, [&](FaceType type, std::size_t number, const YAML::Node& entry) {
    REQUIRE(entries < expected.size());
    CHECK(type == expected[entries].first);
    CHECK(number == expected[entries].second);
    ++entries;
    maps += entry.IsMap() ? 1 : 0;
  });
  CHECK(entries == expected.size());
  CHECK(maps == 5);
}

TEST_CASE("Face map with layers in front of absorbing faces" * doctest::test_suite("initializer")) {
  const auto node = YAML::Load(R"(
        regular: 0
        freeSurface: {tags: 1}
        outflow:
            - 5, 8-9
            - tags: 105, 110-112
              layer: {thickness: 6000, strength: 1.5, output: true}
            - tags: [120, 130-]
              layer: none
            - tags: 125
              layer: {output: 1, extrude: no}
    )");
  const auto map = parseFaceMap(node);
  CHECK(map.at(1) == FaceType::FreeSurface);
  for (const auto tag : {5, 8, 9, 105, 110, 111, 112, 120, 125, 130, 1000}) {
    CAPTURE(tag);
    CHECK(map.at(tag) == FaceType::Outflow);
  }
  CHECK_FALSE(map.at(109).has_value());
  CHECK_FALSE(map.at(126).has_value());

  const initializer::parameters::AbsorbingLayerParameters layers{
      .general = {.thickness = 100, .strength = 3},
      .ofTags = parseAbsorbingLayers(node, {.thickness = 100, .strength = 3}),
      .cells = 0,
      .growth = 1};
  const auto checkLayer = [&](std::uint32_t tag, double thickness, double strength, bool output) {
    CAPTURE(tag);
    CHECK(layers.at(tag).thickness == thickness);
    CHECK(layers.at(tag).strength == strength);
    CHECK(layers.at(tag).output == output);
  };
  checkLayer(5, 100, 3, false);
  checkLayer(105, 6000, 1.5, true);
  checkLayer(111, 6000, 1.5, true);
  checkLayer(120, 0, 3, false);
  checkLayer(1000, 0, 3, false);
  checkLayer(125, 100, 3, true);
  CHECK(layers.at(105).extruded());
  CHECK_FALSE(layers.at(125).extruded());
  CHECK(layers.at(125).damps());

  // without a layer for all faces, there are only those of the face map
  CHECK(layers.enabled());
  CHECK(layers.damps());
  initializer::parameters::AbsorbingLayerParameters some;
  CHECK_FALSE(some.enabled());
  some.ofTags.addEntry(3, {.thickness = 0});
  CHECK_FALSE(some.enabled());
  some.ofTags.addEntry(5, {.thickness = 1, .strength = 0});
  CHECK(some.enabled());
  CHECK_FALSE(some.damps());
  CHECK(some.extruded());
  some.ofTags.addEntry(7, {.thickness = 1});
  CHECK(some.damps());

  // with a layer that takes no cells but those of the mesh, there are none to put in front of it
  initializer::parameters::AbsorbingLayerParameters inMesh;
  inMesh.general.thickness = 1;
  CHECK(inMesh.extruded());
  inMesh.general.extrude = false;
  CHECK(inMesh.enabled());
  CHECK(inMesh.damps());
  CHECK_FALSE(inMesh.extruded());
}

} // namespace seissol::unit_test
