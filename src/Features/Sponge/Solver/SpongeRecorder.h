// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGERECORDER_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGERECORDER_H_

#include "Core/Memory/Descriptor/LTS.h"

namespace seissol::kernels {

/// Records the batches of the sponge of the copy and interior layers of `cells` on a device: the
/// cells that belong to it.
void recordSponge(LTS::Storage& cells);

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGERECORDER_H_
