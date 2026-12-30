// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_LTSSETUP_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_LTSSETUP_H_

#include "Core/Common/Constants.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <array>
#include <cstdint>

namespace seissol::initializer {

/**
 * Derives the storage requirements of a single cell. Exposed for testing; see the definition for
 * the encoding of the result.
 */
LtsSetup getLtsSetup(const CellLocalInformation& ownPrimary,
                     const SecondaryCellLocalInformation& ownSecondary,
                     const std::array<std::uint64_t, Cell::NumFaces>& neighborClusters,
                     const ClusterLayout& clusters);

void deriveLtsSetups(const MeshLayout& layout,
                     const ClusterLayout& clusters,
                     LTS::Storage& storage);

/**
 * Checks that every face a cell of this rank shares with a neighbor, a fault face included, has
 * the face orientation index zero, which the canonical vertex numbering of the mesh ensures. The
 * face traces rely on it: a cell writes its traces in its own parametrisation of a face and reads
 * the neighbor's through the one reflection of the face (see docs/face-traces.rst), which relates
 * the two parametrisations at that index alone.
 */
void checkFaceOrientations(LTS::Storage& storage);
} // namespace seissol::initializer
#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_LTSSETUP_H_
