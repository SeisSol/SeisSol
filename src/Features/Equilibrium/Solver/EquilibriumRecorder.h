// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMRECORDER_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMRECORDER_H_

#include "Core/Memory/Descriptor/LTS.h"

namespace seissol::equilibrium {

/// Records the batches of the pre-run for the equilibrium of the copy and interior layers of
/// `cells` on a device: all of their cells.
void recordEquilibrium(LTS::Storage& cells);

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMRECORDER_H_
