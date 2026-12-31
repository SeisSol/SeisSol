// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CellLayout.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Iterator.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/LtsSetup.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <unordered_map>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// Sends the global ids of the copy cells to the ranks whose ghost cells they are, and aborts where
/// these do not get the ids of their ghost cells.
void verifyHaloSetup(const LTS::Storage& ltsStorage, const std::vector<ClusterMap>& meshLayout) {
  // just verify everything. I.e. exchange the global IDs of copy and ghost layers, and see if they
  // match (or not).

  std::vector<std::size_t> copyGlobalIds(ltsStorage.size(Ghost | Interior));
  std::vector<std::size_t> ghostGlobalIds(ltsStorage.size(Copy | Interior));
  std::vector<MPI_Request> requests;

  std::size_t copyI = 0;
  std::size_t ghostI = 0;
  for (const auto& layer : ltsStorage.leaves(Interior)) {
    const auto& layout = meshLayout[layer.id()];
    std::size_t copyIL = 0;
    for (const auto& region : layout.regions) {
      auto& request = requests.emplace_back(MPI_REQUEST_NULL);
      if (layer.getIdentifier().halo == HaloType::Copy) {
        for (std::size_t i = 0; i < region.count; ++i) {
          copyGlobalIds[copyI + i] = layer.var<LTS::SecondaryInformation>()[copyIL + i].globalId;
        }
        MPI_Isend(&copyGlobalIds[copyI],
                  region.count,
                  seissol::Mpi::castToMpiType<std::size_t>(),
                  region.rank,
                  region.tag,
                  seissol::Mpi::mpi.comm(),
                  &request);
        copyI += region.count;
        copyIL += region.count;
      }
      if (layer.getIdentifier().halo == HaloType::Ghost) {
        MPI_Irecv(&ghostGlobalIds[ghostI],
                  region.count,
                  seissol::Mpi::castToMpiType<std::size_t>(),
                  region.rank,
                  region.tag,
                  seissol::Mpi::mpi.comm(),
                  &request);
        ghostI += region.count;
      }
    }
  }

  MPI_Waitall(requests.size(), requests.data(), MPI_STATUSES_IGNORE);

  std::size_t ghostC = 0;
  for (const auto& layer : ltsStorage.leaves(Copy | Interior)) {
    for (std::size_t i = 0; i < layer.size(); ++i) {
      if (layer.var<LTS::SecondaryInformation>()[i].globalId != ghostGlobalIds[ghostC]) {
        logError() << "Internal error: halo setup. Global IDs"
                   << layer.var<LTS::SecondaryInformation>()[i].globalId << "vs"
                   << ghostGlobalIds[ghostC];
      }
      ++ghostC;
    }
  }
}

} // namespace

LTSColorMap cellColorMap(std::size_t clusterCount, const std::vector<ConfigId>& configs) {
  std::vector<std::size_t> clusterMap(clusterCount);
  std::iota(clusterMap.begin(), clusterMap.end(), 0);

  return LTSColorMap(
      initializer::EnumLayer<HaloType>({HaloType::Ghost, HaloType::Copy, HaloType::Interior}),
      initializer::EnumLayer<std::size_t>(clusterMap),
      initializer::EnumLayer<ConfigId>(configs));
}

CellColors colorCells(const geometry::MeshReader& meshReader,
                      const LTSColorMap& colorMap,
                      const parameters::RunConfigs& runConfigs) {
  const auto rank = seissol::Mpi::mpi.rank();

  // every cell computes in the configuration of its mesh group, or in a companion of it where it
  // needs one (Element::variant), or in a lower order (Element::lowerOrder); ghost cells included
  CellColors colors;
  colors.cells.resize(meshReader.getElements().size());
  for (std::size_t i = 0; i < colors.cells.size(); ++i) {
    const auto& element = meshReader.getElements()[i];
    const auto halo = geometry::isCopy(element, rank) ? HaloType::Copy : HaloType::Interior;
    colors.cells[i] =
        colorMap.color(halo,
                       element.clusterId,
                       runConfigs.configOfCell(element.group, element.variant, element.lowerOrder));
  }

  colors.ghostCells.resize(meshReader.linearGhostlayer().size());
  for (const auto [i, linearGhost] : common::enumerate(meshReader.linearGhostlayer())) {
    const auto& element =
        meshReader.getGhostlayerMetadata().at(linearGhost.rank)[linearGhost.inRankIndices[0]];
    const auto halo = HaloType::Ghost;
    colors.ghostCells[i] =
        colorMap.color(halo,
                       element.clusterId,
                       runConfigs.configOfCell(element.group,
                                               static_cast<std::uint8_t>(element.variant),
                                               static_cast<std::uint8_t>(element.lowerOrder)));
  }
  return colors;
}

MeshLayout setupCells(const geometry::MeshReader& meshReader,
                      const MeshLayout& meshLayout,
                      const ClusterLayout& clusters,
                      std::size_t copyCount,
                      LTS::Storage& ltsStorage,
                      LTS::Backmap& backmap) {
  const auto rank = seissol::Mpi::mpi.rank();
  const auto ghostSize = meshReader.linearGhostlayer().size();

  auto meshLayoutCopy = meshLayout;
  for (auto& cluster : meshLayoutCopy) {
    for (auto& region : cluster.regions) {
      region.count *= copyCount;
    }
  }

  for (auto& layer : ltsStorage.leaves()) {
    layer.setNumberOfCells(meshLayout[layer.id()].cellMap.size() * copyCount);
  }
  ltsStorage.allocateVariables();
  ltsStorage.touchVariables();
  backmap.setSize(meshReader.getElements().size(), copyCount);

  StorageBackmap<Cell::NumFaces> backmapGhost;
  backmapGhost.setSize(ghostSize, copyCount);
  std::vector<std::vector<std::unordered_map<std::size_t, StoragePosition>>> backmapGhostMap(
      copyCount, std::vector<std::unordered_map<std::size_t, StoragePosition>>(ghostSize));

  logInfo() << "Setting up cell storage...";
  // just need pick a test variable that is available everywhere
  const auto* zero = ltsStorage.var<LTS::SecondaryInformation>();
  for (auto& layer : ltsStorage.leaves()) {
    auto* zeroLayer = layer.var<LTS::SecondaryInformation>();
    const auto& layout = meshLayout[layer.id()];
    auto regionIt = layout.regions.begin();
    std::size_t regionOffset = 0;

    const auto addToBackmapCopyInterior = [&](auto cell, auto index, auto copy) {
      return backmap.addElement(layer.id(), zero, zeroLayer, cell, copy, index);
    };
    const auto addToBackmapGhost = [&](auto cell, auto index, auto copy) {
      assert(regionIt != layout.regions.end());
      const auto dup = backmapGhost.addElement(layer.id(), zero, zeroLayer, cell, copy, index);
      backmapGhostMap.at(copy).at(cell)[regionIt->remoteId] =
          backmapGhost.getDup(cell, copy, dup).value();
      return dup;
    };
    const auto& addToBackmap = [&](auto cell, auto index, auto copy) {
      if (layer.getIdentifier().halo == HaloType::Ghost) {
        return addToBackmapGhost(cell, index, copy);
      } else {
        return addToBackmapCopyInterior(cell, index, copy);
      }
    };

    for (const auto [i, cell] : common::enumerate(layout.cellMap)) {
      while (regionIt != layout.regions.end() && i >= regionOffset + regionIt->count) {
        regionOffset += regionIt->count;
        ++regionIt;
      }

      for (std::size_t copy = 0; copy < copyCount; ++copy) {
        const auto idx = i * copyCount + copy;

        const auto dup = addToBackmap(cell, idx, copy);

        zeroLayer[idx].meshId = cell;
        zeroLayer[idx].copyId = copy;
        zeroLayer[idx].configId = layer.getIdentifier().config;
        zeroLayer[idx].clusterId = layer.getIdentifier().lts;
        zeroLayer[idx].duplicate = dup;
        zeroLayer[idx].halo = layer.getIdentifier().halo;
        zeroLayer[idx].rank = -1;
        zeroLayer[idx].color = layer.id();
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          zeroLayer[idx].neighborRanks[face] = -1;
          zeroLayer[idx].faceNeighbors[face] = StoragePosition::NullPosition;
        }
      }
    }
  }

  logInfo() << "Setting up cell information data...";
  for (auto& layer : ltsStorage.leaves()) {
    const auto& layout = meshLayout[layer.id()];
    auto* secondaryCellInformation = layer.var<LTS::SecondaryInformation>();
    auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto& cells = layout.cellMap;
    if (layer.getIdentifier().halo == HaloType::Interior ||
        layer.getIdentifier().halo == HaloType::Copy) {

#pragma omp parallel for schedule(static)
      for (std::size_t i = 0; i < layer.size(); ++i) {
        const auto cell = cells[i / copyCount];
        const auto index = i;
        const auto& element = meshReader.getElements()[cell];

        const auto copy = secondaryCellInformation[i].copyId;

        secondaryCellInformation[index].rank = rank;
        secondaryCellInformation[index].globalId = element.globalId;
        secondaryCellInformation[index].group = element.group;
        // decided where its time step is (see WeightAdjustable)
        cellInformation[index].weightAdjusted = element.weightAdjusted;
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          secondaryCellInformation[index].neighborRanks[face] = element.neighborRanks[face];
          cellInformation[index].faceTypes[face] = element.boundaries[face];
          cellInformation[index].faceRelations[face][0] = element.neighborSides[face];
          cellInformation[index].faceRelations[face][1] = element.sideOrientations[face];

          if (element.neighbors[face].hasValue() || element.neighborRanks[face] != rank) {
            const auto& neighbor = [&] {
              const bool ghostNeighbor = element.neighborRanks[face] != rank;
              if (ghostNeighbor) {
                const auto rank = element.neighborRanks[face];
                const auto mpiIndex = element.mpiIndices[face];
                const auto linear = meshReader.toLinearGhostlayer().at({rank, mpiIndex});
                // ghost layer
                return backmapGhostMap.at(copy).at(linear).at(layer.id());
              } else {
                // copy/interior layer
                assert(element.neighbors[face].hasValue());
                return backmap.get(element.neighbors[face].value(), copy);
              }
            }();

            secondaryCellInformation[index].faceNeighbors[face] = neighbor;
            cellInformation[index].neighborConfigIds[face] =
                ltsStorage.layer(neighbor.color).getIdentifier().config;
          } else {
            secondaryCellInformation[index].faceNeighbors[face] = StoragePosition::NullPosition;
            cellInformation[index].neighborConfigIds[face] =
                std::numeric_limits<std::uint32_t>::max();
          }
        }
      }
    } else if (layer.getIdentifier().halo == HaloType::Ghost) {

#pragma omp parallel for schedule(static)
      for (std::size_t i = 0; i < layer.size(); ++i) {
        const auto cell = cells[i / copyCount];

        const auto& linear = meshReader.linearGhostlayer()[cell];
        secondaryCellInformation[i].rank = linear.rank;

        const auto copy = secondaryCellInformation[i].copyId;

        for (const auto& index : linear.inRankIndices) {
          const auto& boundaryElement =
              meshReader.getMPINeighbors().at(linear.rank).elements[index];
          const auto neighbor = backmap.get(boundaryElement.localElement, copy);
          const auto& elementNeighbor = meshReader.getElements()[boundaryElement.localElement];

          const auto& metadata = meshReader.getGhostlayerMetadata().at(linear.rank)[index];
          secondaryCellInformation[i].globalId = metadata.globalId;
          secondaryCellInformation[i].group = metadata.group;
          // (the flux of the faces to it depends on it)
          cellInformation[i].weightAdjusted = metadata.weightAdjusted != 0;

          // equivalent to elementNeighbor.neighborSides[boundaryElement.localSide]
          const auto face = boundaryElement.neighborSide;

          secondaryCellInformation[i].faceNeighbors[face] = neighbor;

          secondaryCellInformation[i].neighborRanks[face] = rank;
          cellInformation[i].neighborConfigIds[face] =
              ltsStorage.layer(neighbor.color).getIdentifier().config;
          cellInformation[i].faceTypes[face] =
              elementNeighbor.boundaries[boundaryElement.localSide];
          cellInformation[i].faceRelations[face][0] = boundaryElement.localSide;
          cellInformation[i].faceRelations[face][1] =
              elementNeighbor.sideOrientations[boundaryElement.localSide];
        }
      }
    }
  }

  logInfo() << "Verify the halo setup...";
  verifyHaloSetup(ltsStorage, meshLayoutCopy);

  // pass 3: LTS setup, and the orientation of the faces the face traces rely on
  logInfo() << "Setting up LTS configuration...";
  deriveLtsSetups(meshLayoutCopy, clusters, ltsStorage);
  checkFaceOrientations(ltsStorage);

  return meshLayoutCopy;
}

} // namespace seissol::initializer
