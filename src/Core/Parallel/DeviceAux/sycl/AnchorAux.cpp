// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Parallel/DeviceAux/AnchorAux.h"

#include <sycl/sycl.hpp>

namespace seissol::kernels::device::aux::anchor {

void launch(void* stream) {
  auto* queue = reinterpret_cast<sycl::queue*>(stream);
  queue->single_task([] {});
}

} // namespace seissol::kernels::device::aux::anchor
