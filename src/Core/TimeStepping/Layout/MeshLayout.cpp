// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "MeshLayout.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Iterator.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

std::uint64_t mortonKey(const std::array<double, 3>& point,
                        const std::array<double, 3>& lo,
                        const std::array<double, 3>& hi) {
  constexpr auto Top = (std::uint64_t{1} << MortonBits) - 1;
  std::uint64_t key = 0;
  for (std::size_t axis = 0; axis < 3; ++axis) {
    const double extent = hi[axis] - lo[axis];
    const double scaled =
        extent > 0 ? (point[axis] - lo[axis]) / extent * static_cast<double>(Top) : 0.0;
    const auto quantized =
        static_cast<std::uint64_t>(std::clamp(scaled, 0.0, static_cast<double>(Top)));
    for (std::size_t bit = 0; bit < MortonBits; ++bit) {
      key |= ((quantized >> bit) & 1U) << (3 * bit + axis);
    }
  }
  return key;
}

namespace {

/// Sorts the cells of every interior layer along a Morton curve of their centroids
/// (CellOrder::Morton), over the bounding box of the rank's centroids; equal keys keep the
/// global-id order. Only the order within a layer changes: which cells form a layer (configuration,
/// cluster, halo) stays as it was.
void sortInteriorLayers(std::vector<ClusterMap>& clusters,
                        const LTSColorMap& colormap,
                        const geometry::MeshReader& meshReader) {
  const auto& elements = meshReader.getElements();
  const auto& vertices = meshReader.getVertices();

  std::vector<std::array<double, 3>> centroids(elements.size());
  std::array<double, 3> lo{};
  std::array<double, 3> hi{};
  lo.fill(std::numeric_limits<double>::max());
  hi.fill(std::numeric_limits<double>::lowest());
  for (std::size_t i = 0; i < elements.size(); ++i) {
    std::array<double, 3> centroid{};
    for (const auto vertex : elements[i].vertices) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        centroid[axis] += vertices[vertex].coords[axis];
      }
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
      centroid[axis] /= static_cast<double>(Cell::NumVertices);
      lo[axis] = std::min(lo[axis], centroid[axis]);
      hi[axis] = std::max(hi[axis], centroid[axis]);
    }
    centroids[i] = centroid;
  }

  std::vector<std::uint64_t> keys(elements.size());
  for (std::size_t i = 0; i < elements.size(); ++i) {
    keys[i] = mortonKey(centroids[i], lo, hi);
  }

  for (std::size_t i = 0; i < clusters.size(); ++i) {
    if (colormap.argument(i).halo != HaloType::Interior) {
      continue;
    }
    std::ranges::sort(clusters[i].cellMap, [&](std::size_t a, std::size_t b) {
      return keys[a] != keys[b] ? keys[a] < keys[b] : elements[a].globalId < elements[b].globalId;
    });
  }
}

} // namespace

std::vector<ClusterMap> layoutCells(const std::vector<std::size_t>& color,
                                    const std::vector<std::size_t>& ghostColor,
                                    const LTSColorMap& colormap,
                                    const geometry::MeshReader& meshReader,
                                    CellOrder order) {
  // add cells to color clusters
  std::vector<ClusterMap> clusters(colormap.size());

  // layout interior/copy w/o halo
  for (std::size_t i = 0; i < meshReader.getElements().size(); ++i) {
    clusters[color[i]].cellMap.push_back(i);
  }

  for (std::size_t i = 0; i < meshReader.linearGhostlayer().size(); ++i) {
    clusters[ghostColor[i]].cellMap.push_back(i);
  }

  // we keep the "old" layout:
  // * ghost and copy colors are matched to each other
  // * copy cells are duplicated, once per ghost color

  const auto colorAdjust = [&](std::size_t color, HaloType halo) {
    auto id = colormap.argument(color);
    id.halo = halo;
    return colormap.colorId(id);
  };

  // clustered halo
  for (std::size_t i = 0; i < clusters.size(); ++i) {
    if (colormap.argument(i).halo == HaloType::Copy) {
      std::map<std::pair<int, std::size_t>, std::vector<std::size_t>> byColor;
      std::size_t newCount = 0;
      for (const auto cell : clusters[i].cellMap) {
        std::set<std::pair<int, std::size_t>> neighborColors;
        for (std::size_t f = 0; f < Cell::NumFaces; ++f) {
          const auto& element = meshReader.getElements()[cell];

          if (element.neighborRanks[f] != seissol::Mpi::mpi.rank()) {
            const auto ghostLinear = meshReader.toLinearGhostlayer().at(
                {element.neighborRanks[f], element.mpiIndices[f]});
            const auto colorGhost = ghostColor[ghostLinear];
            neighborColors.emplace(element.neighborRanks[f], colorGhost);
          }
        }
        for (const auto& neighborColor : neighborColors) {
          byColor[neighborColor].push_back(cell);
        }
        newCount += neighborColors.size();
      }

      clusters[i].cellMap.clear();
      clusters[i].cellMap.reserve(newCount);
      clusters[i].regions.reserve(byColor.size());
      for (const auto& [id, cells] : byColor) {
        const auto [rank, color] = id;

        std::vector cellsCopy(cells.begin(), cells.end());
        std::ranges::sort(cellsCopy, [&](const auto& a, const auto& b) {
          return meshReader.getElements()[a].globalId < meshReader.getElements()[b].globalId;
        });
        clusters[i].cellMap.insert(clusters[i].cellMap.end(), cellsCopy.begin(), cellsCopy.end());
        const auto tag = colorAdjust(i, HaloType::Interior) +
                         colorAdjust(color, HaloType::Interior) * colormap.size();
        clusters[i].regions.emplace_back(tag, i, color, cells.size(), rank);
      }
    } else if (colormap.argument(i).halo == HaloType::Ghost) {
      const auto& neighbor = meshReader.getMPINeighbors();
      const auto& ghostlayer = meshReader.getGhostlayerMetadata();

      const auto globalId = [&](std::size_t id) {
        // take the first index here; linearGhostLayer will not contain empty vectors
        const auto& dId = meshReader.linearGhostlayer()[id];
        return ghostlayer.at(dId.rank)[dId.inRankIndices[0]].globalId;
      };

      std::map<std::pair<int, std::size_t>, std::vector<std::size_t>> byColor;
      std::size_t newCount = 0;
      for (const auto cell : clusters[i].cellMap) {
        const auto& linearCell = meshReader.linearGhostlayer()[cell];

        std::set<std::pair<int, std::size_t>> neighborColors;
        for (const auto index : linearCell.inRankIndices) {
          const auto& localInfo = neighbor.at(linearCell.rank).elements[index];
          const auto copyColor = color[localInfo.localElement];

          neighborColors.emplace(linearCell.rank, copyColor);
        }
        for (const auto& neighborColor : neighborColors) {
          byColor[neighborColor].push_back(cell);
        }
        newCount += neighborColors.size();
      }

      clusters[i].cellMap.clear();
      clusters[i].cellMap.reserve(newCount);
      clusters[i].regions.reserve(byColor.size());
      for (const auto& [id, cells] : byColor) {
        const auto [rank, color] = id;

        std::vector cellsCopy(cells.begin(), cells.end());
        std::ranges::sort(cellsCopy,
                          [&](const auto& a, const auto& b) { return globalId(a) < globalId(b); });
        clusters[i].cellMap.insert(clusters[i].cellMap.end(), cellsCopy.begin(), cellsCopy.end());
        const auto tag = colorAdjust(i, HaloType::Interior) +
                         colorAdjust(color, HaloType::Interior) * colormap.size();
        clusters[i].regions.emplace_back(tag, i, color, cells.size(), rank);
      }
    }
  }

  // the interior layers in the order asked for; the halo regions above keep theirs
  if (order == CellOrder::Morton) {
    sortInteriorLayers(clusters, colormap, meshReader);
  }

  return clusters;
}

CombinedLayers combineCopyInterior(std::vector<ClusterMap>& map,
                                   const LTSColorMap& colormap,
                                   const std::vector<std::size_t>& thresholds) {
  return combineCopyInteriorWhere(
      map, colormap, [&](std::size_t copyColor, std::size_t copyCells, std::size_t interiorCells) {
        const auto config = colormap.argument(copyColor).config;
        const auto threshold = config < thresholds.size() ? thresholds[config] : 0;
        return copyCells + interiorCells < threshold;
      });
}

CombinedLayers combineCopyInteriorWhere(
    std::vector<ClusterMap>& map,
    const LTSColorMap& colormap,
    const std::function<bool(std::size_t, std::size_t, std::size_t)>& combine) {
  const auto colorAdjust = [&](std::size_t color, HaloType halo) {
    auto id = colormap.argument(color);
    id.halo = halo;
    return colormap.colorId(id);
  };

  CombinedLayers combined;
  combined.copyLayers.resize(map.size(), false);
  for (std::size_t i = 0; i < map.size(); ++i) {
    if (colormap.argument(i).halo == HaloType::Copy) {
      const auto copyLayer = i;
      const auto interiorLayer = colorAdjust(i, HaloType::Interior);

      const auto copySize = map[copyLayer].cellMap.size();
      const auto interiorSize = map[interiorLayer].cellMap.size();

      if (combine(copyLayer, copySize, interiorSize)) {
        // the interior cells go behind the copy cells: the send regions only cover the leading
        // cells of a copy layer, so the halo stays as it is
        combined.copyLayers[copyLayer] = true;
        if (interiorSize > 0) {
          ++combined.moved;
        }
        map[copyLayer].cellMap.insert(map[copyLayer].cellMap.end(),
                                      map[interiorLayer].cellMap.begin(),
                                      map[interiorLayer].cellMap.end());
        map[interiorLayer].cellMap.clear();
      }
    }
  }
  return combined;
}

std::vector<bool> faceLayersBelow(const std::vector<std::vector<std::size_t>>& map,
                                  const LTSColorMap& colormap,
                                  std::size_t threshold) {
  std::vector<bool> below(map.size(), false);
  for (std::size_t i = 0; i < map.size(); ++i) {
    auto id = colormap.argument(i);
    if (id.halo == HaloType::Copy) {
      id.halo = HaloType::Interior;
      below[i] = map[i].size() + map[colormap.colorId(id)].size() < threshold;
    }
  }
  return below;
}

std::size_t combineCopyInteriorDR(std::vector<std::vector<std::size_t>>& map,
                                  const LTSColorMap& colormap,
                                  const std::vector<bool>& combine) {
  // the other way round than for the cells: the faces of the copy layer go to the interior layer,
  // whose face cluster then also waits for the ghost cells (see TimeManager::addClusters)
  std::size_t moved = 0;
  for (std::size_t i = 0; i < map.size() && i < combine.size(); ++i) {
    auto id = colormap.argument(i);
    if (id.halo == HaloType::Copy && combine[i]) {
      id.halo = HaloType::Interior;
      auto& interior = map[colormap.colorId(id)];
      if (!map[i].empty()) {
        ++moved;
      }
      interior.insert(interior.end(), map[i].begin(), map[i].end());
      map[i].clear();
    }
  }
  return moved;
}

std::vector<std::vector<std::size_t>> layoutDR(const std::vector<std::size_t>& color,
                                               const std::vector<std::size_t>& ghostColor,
                                               const LTSColorMap& colormap,
                                               const geometry::MeshReader& meshReader) {
  std::vector<std::vector<std::size_t>> clusters(colormap.size());

  const auto getColor = [&](const auto& id, const auto& idOther, std::size_t sideOther) {
    if (id.hasValue()) {
      return color[id.value()];
    } else {
      const auto rank = meshReader.getElements()[idOther.value()].neighborRanks[sideOther];
      const auto index = meshReader.getElements()[idOther.value()].mpiIndices[sideOther];

      return ghostColor[meshReader.toLinearGhostlayer().at(
          std::pair<int, std::size_t>{rank, index})];
    }
  };

  const auto colorAdjust = [&](std::size_t color, HaloType halo) {
    auto id = colormap.argument(color);
    id.halo = halo;
    return colormap.colorId(id);
  };

  const auto colorCompare = [&](std::size_t a, std::size_t b) {
    return colorAdjust(a, HaloType::Interior) == colorAdjust(b, HaloType::Interior);
  };

  const auto determineColor = [&](std::size_t a, std::size_t b) {
    const auto idA = colormap.argument(a);
    const auto idB = colormap.argument(b);

    if (idA.halo == HaloType::Ghost || idB.halo == HaloType::Ghost) {
      return colorAdjust(a, HaloType::Copy);
    } else {
      return colorAdjust(a, HaloType::Interior);
    }
  };

  for (const auto [i, fault] : common::enumerate(meshReader.getFault())) {
    const auto plusColor = getColor(fault.element, fault.neighborElement, fault.neighborSide);
    const auto minusColor = getColor(fault.neighborElement, fault.element, fault.side);

    if (!colorCompare(plusColor, minusColor)) {
      logError()
          << "The element setup differs around a fault face (currently, SeisSol requires both "
             "sides of a fault face to use the same configuration and LTS cluster). Aborting.";
    }

    clusters[determineColor(plusColor, minusColor)].emplace_back(i);
  }

  return clusters;
}

} // namespace seissol::initializer
