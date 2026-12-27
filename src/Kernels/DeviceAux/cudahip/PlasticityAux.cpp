// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Kernels/DeviceAux/PlasticityAux.h"

#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Model/Plasticity.h"
#include "Solver/MultipleSimulations.h"

#include <cmath>
#include <cstddef>

#ifdef __HIP__
#include "hip/hip_runtime.h"
using StreamT = hipStream_t;
#endif
#ifdef __CUDACC__
using StreamT = cudaStream_t;
#endif

namespace seissol::kernels::device::aux::plasticity {

template <typename Tensor>
__forceinline__ __device__ __host__ constexpr size_t leadDim() {
  if constexpr (multisim::MultisimEnabled) {
    return (Tensor::Stop[1] - Tensor::Start[1]) * (Tensor::Stop[0] - Tensor::Start[0]);
  } else {
    return Tensor::Stop[0] - Tensor::Start[0];
  }
}

static constexpr auto getblock(int size) {
  if constexpr (multisim::MultisimEnabled) {
    return dim3(multisim::NumSimulations, size);
  } else {
    return dim3(size);
  }
}

__forceinline__ __device__ auto linearidx() {
  if constexpr (multisim::MultisimEnabled) {
    return threadIdx.y * multisim::NumSimulations + threadIdx.x;
  } else {
    return threadIdx.x;
  }
}

__forceinline__ __device__ auto simidx() {
  if constexpr (multisim::MultisimEnabled) {
    return threadIdx.x;
  } else {
    return 0;
  }
}

__global__ void
    kernel_plasticityNonlinear(real** __restrict nodalStressTensors,
                               real** __restrict pstrainPtr,
                               unsigned* __restrict isAdjustableVector,
                               std::size_t* __restrict yieldCounter,
                               const seissol::model::PlasticityData* __restrict plasticity,
                               const unsigned* __restrict cellIndices,
                               double oneMinusIntegratingFactor) {
  real* __restrict qStressNodal = nodalStressTensors[blockIdx.x];
  const seissol::model::PlasticityData& cellPlasticity = plasticity[cellIndices[blockIdx.x]];
  real localStresses[NumStressComponents];

  constexpr auto ElementTensorsColumn = leadDim<init::QStressNodal>();
#pragma unroll
  for (int i = 0; i < NumStressComponents; ++i) {
    localStresses[i] = qStressNodal[linearidx() + ElementTensorsColumn * i];
  }

  // 1. Compute the mean stress for each node
  const real meanStress = (localStresses[0] + localStresses[1] + localStresses[2]) / 3.0F;

// 2. Compute deviatoric stress tensor
#pragma unroll
  for (int i = 0; i < 3; ++i) {
    localStresses[i] -= meanStress;
  }

  // 3. Compute the second invariant for each node
  real tau = 0.5 * (localStresses[0] * localStresses[0] + localStresses[1] * localStresses[1] +
                    localStresses[2] * localStresses[2]);
  tau += (localStresses[3] * localStresses[3] + localStresses[4] * localStresses[4] +
          localStresses[5] * localStresses[5]);
  tau = std::sqrt(tau);

  // 4. Compute the plasticity criteria
  const real cohesionTimesCosAngularFriction =
      cellPlasticity.cohesionTimesCosAngularFriction[linearidx()];
  const real sinAngularFriction = cellPlasticity.sinAngularFriction[linearidx()];
  const real taulim = std::max(static_cast<real>(0.0),
                               cohesionTimesCosAngularFriction - meanStress * sinAngularFriction);

  __shared__ bool isAdjusted;
  if (linearidx() == 0) {
    isAdjusted = false;
  }
  __syncthreads();

  // 5. Compute the yield factor
  real yieldfactor = 0.0;
  if (tau > taulim) {
    isAdjusted = true;
    yieldfactor = ((taulim / tau) - 1.0) * oneMinusIntegratingFactor;
  }

  // 6. Adjust deviatoric stress tensor if a node within a node exceeds the elasticity region
  __syncthreads();
  if (isAdjusted) {
    real* __restrict eta = pstrainPtr[blockIdx.x] + tensor::QStressNodal::size();
    real* __restrict localPstrain = pstrainPtr[blockIdx.x];

    // 0.5 dstrain_{ij} dstrain_{ij}, in which a shear component stands for the two entries ij
    // and ji of the tensor
    real pstrainSq = 0;

#pragma unroll
    for (int i = 0; i < NumStressComponents; ++i) {
      const int q = linearidx() + ElementTensorsColumn * i;

      const auto updatedStressNodal = localStresses[i] * yieldfactor;

      // the relaxation turns the stress it releases into plastic strain (see
      // Plasticity::computePlasticity)
      const real nodePstrainUpdate = -cellPlasticity.mufactor * updatedStressNodal;

      localPstrain[q] += nodePstrainUpdate;
      qStressNodal[q] = updatedStressNodal;

      pstrainSq += (i < 3 ? static_cast<real>(0.5) : static_cast<real>(1.0)) * nodePstrainUpdate *
                   nodePstrainUpdate;
    }

    eta[linearidx()] += std::sqrt(pstrainSq);
  }
  if (linearidx() == 0) {
    isAdjustableVector[blockIdx.x] = isAdjusted;
    if (isAdjusted) {
      // count the cell for the FLOPs of the yield, once, as the CPU does
      // (there's no atomicAdd for unsigned long / sometimes size_t, so take one of the other ones)
      static_assert(sizeof(unsigned long long) == sizeof(std::size_t));
      atomicAdd(reinterpret_cast<unsigned long long*>(yieldCounter), 1);
    }
  }
}

void plasticityNonlinear(real** __restrict nodalStressTensors,
                         real** __restrict pstrainPtr,
                         unsigned* __restrict isAdjustableVector,
                         std::size_t* __restrict yieldCounter,
                         const seissol::model::PlasticityData* __restrict plasticity,
                         const unsigned* __restrict cellIndices,
                         double oneMinusIntegratingFactor,
                         size_t numElements,
                         void* streamPtr) {
  // use Stop/Start to include padding (and possibly avoid masked warps/wavefronts)
  constexpr unsigned NumNodes = init::QStressNodal::Stop[multisim::BasisFunctionDimension] -
                                init::QStressNodal::Start[multisim::BasisFunctionDimension];
  const auto block = getblock(NumNodes);
  const dim3 grid(numElements, 1, 1);
  auto stream = reinterpret_cast<StreamT>(streamPtr);
  kernel_plasticityNonlinear<<<grid, block, 0, stream>>>(nodalStressTensors,
                                                         pstrainPtr,
                                                         isAdjustableVector,
                                                         yieldCounter,
                                                         plasticity,
                                                         cellIndices,
                                                         oneMinusIntegratingFactor);
}

} // namespace seissol::kernels::device::aux::plasticity
