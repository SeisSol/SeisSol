// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_CONFIGBOUNDARYCHECK_H_
#define SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_CONFIGBOUNDARYCHECK_H_

#include "Core/Memory/Descriptor/LTS.h"

namespace seissol::initializer::internal {

/**
 * Checks the faces between cells of different configurations, and aborts with a combined
 * diagnostic if some of them cannot be computed.
 *
 * Across such a face, the trace of the time integral of the neighbor is converted into the
 * configuration of the cell (see kernels::Convertible). That needs the same number of fused
 * simulations in both, and a conversion between the two, which a damaged material has with no other
 * configuration; on GPUs, the conversion needs TensorForge. Dynamic rupture faces between
 * configurations are not supported.
 */
void checkConfigBoundaries(LTS::Storage& storage);

} // namespace seissol::initializer::internal
#endif // SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_CONFIGBOUNDARYCHECK_H_
