// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/Plasticity/Solver/Storage.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The cells with hysteresis lie in a storage of their own, in the order of the cells" *
          doctest::test_suite("kernel")) {
  using namespace initializer;

  // two clusters in every configuration
  std::vector<ConfigId> configs;
  forEachConfig([&](auto cfg) { configs.push_back(configIdOf<decltype(cfg)>()); });
  const LTSColorMap map(EnumLayer<HaloType>({HaloType::Ghost, HaloType::Copy, HaloType::Interior}),
                        EnumLayer<std::size_t>({0, 1}),
                        EnumLayer<ConfigId>(configs));
  LTS::Storage cells;
  LTSPlasticity::addTo(cells, true);
  cells.setLayerCount(map);
  cells.fixate();
  for (auto& layer : cells.leaves()) {
    layer.setNumberOfCells(5 + layer.id());
  }
  cells.allocateVariables();
  cells.touchVariables();

  LTSHysteresis::Storage storage;
  LTSHysteresis::addTo(storage, cells);

  // every third cell of the layers of the second cluster has hysteresis
  std::vector<std::vector<std::uint32_t>> cellsOfLayer(map.size());
  std::size_t count = 0;
  for (const auto& layer : cells.leaves(Ghost)) {
    for (std::uint32_t cell = 1; layer.getIdentifier().lts == 1 && cell < layer.size(); cell += 3) {
      cellsOfLayer[layer.id()].push_back(cell);
      ++count;
    }
  }
  LTSHysteresis::layoutCells(storage, cells, cellsOfLayer);

  CHECK(storage.size(LayerMask(Ghost)) == count);
  for (auto& layer : cells.leaves(Ghost)) {
    CAPTURE(layer.id());
    auto& ofLayer = storage.layer(layer.id());
    CHECK(ofLayer.getIdentifier().halo == layer.getIdentifier().halo);
    CHECK(ofLayer.getIdentifier().lts == layer.getIdentifier().lts);
    CHECK(ofLayer.getIdentifier().config == layer.getIdentifier().config);
    const auto& expected = cellsOfLayer[layer.id()];
    REQUIRE(ofLayer.size() == expected.size());
    const auto* numbers = ofLayer.var<LTSHysteresis::Cell>();
    const auto* slots = layer.var<LTSPlasticity::HysteresisSlot>();
    for (std::uint32_t cell = 0; cell < layer.size(); ++cell) {
      CAPTURE(cell);
      if (std::ranges::find(expected, cell) == expected.end()) {
        CHECK(slots[cell] == 0);
      } else {
        REQUIRE(slots[cell] > 0);
        REQUIRE(slots[cell] <= expected.size());
        CHECK(numbers[slots[cell] - 1] == cell);
      }
    }
    CHECK(std::is_sorted(numbers, numbers + ofLayer.size()));
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto* stresses = ofLayer.template var<LTSHysteresis::Stresses>(Cfg());
      for (std::size_t i = 0; i < ofLayer.size(); ++i) {
        CHECK(std::all_of(std::begin(stresses[i]), std::end(stresses[i]), [](auto stress) {
          return stress == 0;
        }));
      }
    });
  }
}

} // namespace seissol::unit_test
