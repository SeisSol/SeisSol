// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_CELLLAYOUT_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_CELLLAYOUT_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"

#include <cstddef>
#include <vector>

namespace seissol::initializer {

/**
 * The layers of the cells of a run: the ghost, copy and interior cells of each of its
 * `clusterCount` time clusters in each of the configurations `configs`.
 */
LTSColorMap cellColorMap(std::size_t clusterCount, const std::vector<ConfigId>& configs);

/**
 * The layer (the color in a LTSColorMap) of every cell of a mesh, and of every cell of its linear
 * ghost layer (see geometry::MeshReader::linearGhostlayer()).
 */
struct CellColors {
  std::vector<std::size_t> cells;
  std::vector<std::size_t> ghostCells;
};

/**
 * The layers of the cells of `meshReader` in `colorMap`: by whether they lie next to another rank,
 * by their time cluster, and by the configuration of their mesh group in `runConfigs`.
 */
CellColors colorCells(const geometry::MeshReader& meshReader,
                      const LTSColorMap& colorMap,
                      const parameters::RunConfigs& runConfigs);

/**
 * Lays out the cells of `meshReader` in `storage`, whose variables are registered and whose layers
 * are those of `colors` (fixated, see Storage::fixate()), with `copyCount` copies of every cell:
 * allocates the layers, maps the cells of the mesh and of the ghost layer to their places in
 * `backmap`, sets their cell information (the neighbors of their faces, the types and relations of
 * the faces, ...), checks with the other ranks that the halo matches, and derives what every cell
 * keeps for its neighbors (see deriveLtsSetups()). Collective.
 *
 * The cells of an interior layer follow each other in `cellOrder` (see CellOrder); those of the
 * copy and ghost layers in the order of their halo regions.
 *
 * Returns the cells of the layers with the regions of the halo, those of the copies included (see
 * bucketsAndCommunication()).
 */
MeshLayout setupCells(const geometry::MeshReader& meshReader,
                      const CellColors& colors,
                      std::size_t copyCount,
                      LTS::Storage& storage,
                      LTS::Backmap& backmap,
                      CellOrder cellOrder = CellOrder::Morton);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_CELLLAYOUT_H_
