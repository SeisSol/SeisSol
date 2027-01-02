// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_BUCKETS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_BUCKETS_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <cstddef>
#include <functional>

namespace seissol::initializer {

/**
 * Gives the cells of `storage` the memory for the buffers and derivatives that their LtsSetup asks
 * for, and for the coupling matrices of their faces, in the buckets of their layers, and points the
 * cells and faces to it. `layout` is what setupCells() returns. Behind its derivatives, a cell of
 * the configuration `config` gets `valuesBehindDerivatives(config)` further values, which are zero
 * so far (see solver::Feature::valuesBehindDerivatives()).
 *
 * Returns the regions of the buckets that the halo exchange sends and receives, by the colors of
 * the copy and the ghost layer; in a build for a device, those on the device.
 */
solver::HaloCommunication
    bucketsAndCommunication(LTS::Storage& storage,
                            const MeshLayout& layout,
                            const std::function<std::size_t(ConfigId)>& valuesBehindDerivatives);

} // namespace seissol::initializer
#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_BUCKETS_H_
