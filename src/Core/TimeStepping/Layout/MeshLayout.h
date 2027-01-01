// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_MESHLAYOUT_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_MESHLAYOUT_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mpi.h>
#include <stdexcept>
#include <vector>

namespace seissol::initializer {

/// How the cells of an interior layer follow each other in storage (SEISSOL_CELL_ORDER). The copy
/// and ghost layers keep the global-id order per halo region either way, which both sides of an
/// exchange rely on.
enum class CellOrder {
  /// the mesh reader's element order: the file's order within a partition
  File,
  /// along a Morton curve of the cells' centroids, ties by global id, so that a cell's neighbors
  /// lie close to it in storage (the default)
  Morton
};

/// Bits per axis of a Morton key: three axes fill 63 bits.
constexpr unsigned MortonBits = 21;

/// The Morton key of `point` in the box [`lo`, `hi`]: each coordinate scaled to the box and
/// quantized to MortonBits bits, the bits interleaved with x in the lowest. Points outside the box
/// are clamped to it; an axis on which the box is flat contributes zeros.
std::uint64_t mortonKey(const std::array<double, 3>& point,
                        const std::array<double, 3>& lo,
                        const std::array<double, 3>& hi);

/// The MeshLayout of a mesh, from the colors of its elements (`color`) and of the cells of its
/// linear ghost layer (`ghostColor`).
std::vector<ClusterMap> layoutCells(const std::vector<std::size_t>& color,
                                    const std::vector<std::size_t>& ghostColor,
                                    const LTSColorMap& colormap,
                                    const geometry::MeshReader& meshReader,
                                    CellOrder order = CellOrder::Morton);

/**
 * What combineCopyInterior did: per color, whether the copy layer of that color took the interior
 * cells of its time cluster, and for how many clusters that moved cells.
 */
struct CombinedLayers {
  std::vector<bool> copyLayers;
  std::size_t moved{0};
};

/**
 * Moves the interior cells of each time cluster behind its copy cells, into the copy layer, where
 * the two layers hold fewer cells together than the threshold of their configuration
 * (`thresholds`, indexed by the configuration; none past its end): then the cluster computes them
 * in one go instead of two smaller ones, and gives up overlapping its interior with the halo
 * exchange.
 */
CombinedLayers combineCopyInterior(std::vector<ClusterMap>& map,
                                   const LTSColorMap& colormap,
                                   const std::vector<std::size_t>& thresholds);

/**
 * As above, where `combine(copyColor, copyCells, interiorCells)` holds for the copy layer of a time
 * cluster, the number of its cells and that of its interior layer.
 */
CombinedLayers combineCopyInteriorWhere(
    std::vector<ClusterMap>& map,
    const LTSColorMap& colormap,
    const std::function<bool(std::size_t, std::size_t, std::size_t)>& combine);

/**
 * The fault faces of the mesh (by their position in MeshReader::getFault()) by the color of their
 * layer, from the colors of the cells (`color`) and of the ghost cells (`ghostColor`): in the time
 * cluster of their two sides, which has to be the same; the copy layer of it where one of the sides
 * is a ghost cell, otherwise the interior one; and in the configuration that `configOfFace` gives,
 * out of those of the plus and of the minus side.
 */
std::vector<std::vector<std::size_t>>
    layoutDR(const std::vector<std::size_t>& color,
             const std::vector<std::size_t>& ghostColor,
             const LTSColorMap& colormap,
             const geometry::MeshReader& meshReader,
             const std::function<ConfigId(ConfigId, ConfigId)>& configOfFace);

/**
 * Per color, whether it is the copy layer of a time cluster whose copy and interior layers hold
 * fewer than `threshold` fault faces together.
 */
std::vector<bool> faceLayersBelow(const std::vector<std::vector<std::size_t>>& map,
                                  const LTSColorMap& colormap,
                                  std::size_t threshold);

/**
 * Moves the fault faces of the copy layer of each time cluster into its interior layer where
 * `combine` is set for the color of the copy layer; the interior faces then wait for the ghost
 * cells as well. Returns the number of clusters whose copy faces moved.
 */
std::size_t combineCopyInteriorDR(std::vector<std::vector<std::size_t>>& map,
                                  const LTSColorMap& colormap,
                                  const std::vector<bool>& combine);

} // namespace seissol::initializer
#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_MESHLAYOUT_H_
