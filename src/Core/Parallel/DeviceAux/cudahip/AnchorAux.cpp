// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Parallel/DeviceAux/AnchorAux.h"

#ifdef __HIP__
#include "hip/hip_runtime.h"
using StreamT = hipStream_t;
#endif
#ifdef __CUDACC__
using StreamT = cudaStream_t;
#endif

namespace seissol::kernels::device::aux::anchor {

namespace {
__global__ void anchorKernel() {}
} // namespace

void launch(void* stream) { anchorKernel<<<1, 1, 0, reinterpret_cast<StreamT>(stream)>>>(); }

} // namespace seissol::kernels::device::aux::anchor
