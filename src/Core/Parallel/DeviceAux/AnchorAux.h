// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_PARALLEL_DEVICEAUX_ANCHORAUX_H_
#define SEISSOL_SRC_CORE_PARALLEL_DEVICEAUX_ANCHORAUX_H_

namespace seissol::kernels::device::aux::anchor {

/**
 * Launches a kernel that does nothing, as the one node a graph begins or ends with (see
 * parallel::runtime::StreamRuntime::runGraph()).
 */
void launch(void* stream);

} // namespace seissol::kernels::device::aux::anchor

#endif // SEISSOL_SRC_CORE_PARALLEL_DEVICEAUX_ANCHORAUX_H_
