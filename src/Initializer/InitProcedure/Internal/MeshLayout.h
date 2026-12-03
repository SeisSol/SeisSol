// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_INITIALIZER_INITPROCEDURE_INTERNAL_MESHLAYOUT_H_
#define SEISSOL_SRC_INITIALIZER_INITPROCEDURE_INTERNAL_MESHLAYOUT_H_

#include "Geometry/MeshReader.h"
#include "Initializer/BasicTypedefs.h"
#include "Initializer/TimeStepping/Halo.h"
#include "Memory/Tree/Colormap.h"

#include <array>
#include <cstdint>
#include <mpi.h>
#include <stdexcept>
#include <vector>

namespace seissol::initializer::internal {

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

std::vector<ClusterMap> layoutCells(const std::vector<std::size_t>& color,
                                    const std::vector<std::size_t>& ghostColor,
                                    const LTSColorMap& colormap,
                                    const geometry::MeshReader& meshReader,
                                    CellOrder order = CellOrder::Morton);

std::vector<std::vector<std::size_t>> layoutDR(const std::vector<std::size_t>& color,
                                               const std::vector<std::size_t>& ghostColor,
                                               const LTSColorMap& colormap,
                                               const geometry::MeshReader& meshReader);

} // namespace seissol::initializer::internal
#endif // SEISSOL_SRC_INITIALIZER_INITPROCEDURE_INTERNAL_MESHLAYOUT_H_
