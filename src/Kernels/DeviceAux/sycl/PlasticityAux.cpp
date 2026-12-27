// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Kernels/DeviceAux/PlasticityAux.h"

#include "GeneratedCode/init.h"
#include "Solver/MultipleSimulations.h"

#include <cmath>
#include <sycl/sycl.hpp>

namespace seissol::kernels::device::aux::plasticity {

template <typename Tensor>
constexpr size_t leadDim() {
  if constexpr (multisim::MultisimEnabled) {
    return (Tensor::Stop[1] - Tensor::Start[1]) * (Tensor::Stop[0] - Tensor::Start[0]);
  } else {
    return Tensor::Stop[0] - Tensor::Start[0];
  }
}

auto getrange(std::size_t size, std::size_t numElements) {
  if constexpr (multisim::MultisimEnabled) {
    return sycl::nd_range<1>({numElements * multisim::NumSimulations * size},
                             {multisim::NumSimulations * size});
  } else {
    return sycl::nd_range<1>({numElements * size}, {size});
  }
}

void plasticityNonlinear(real** __restrict nodalStressTensors,
                         real** __restrict pstrainPtr,
                         unsigned* __restrict isAdjustableVector,
                         std::size_t* __restrict yieldCounter,
                         const seissol::model::PlasticityData* __restrict plasticity,
                         const unsigned* __restrict cellIndices,
                         double oneMinusIntegratingFactor,
                         const size_t numElements,
                         void* streamPtr) {
  constexpr unsigned NumNodes = init::QStressNodal::Stop[multisim::BasisFunctionDimension] -
                                init::QStressNodal::Start[multisim::BasisFunctionDimension];

  auto queue = reinterpret_cast<sycl::queue*>(streamPtr);
  auto rng = getrange(NumNodes, numElements);

  queue->submit([&](sycl::handler& cgh) {
    sycl::local_accessor<int> isAdjusted(1, cgh);

    cgh.parallel_for(rng, [=](sycl::nd_item<1> item) {
      auto wid = item.get_group().get_group_id(0);
      auto tid = item.get_local_id(0);

      real* qStressNodal = nodalStressTensors[wid];
      const seissol::model::PlasticityData& cellPlasticity = plasticity[cellIndices[wid]];
      real localStresses[NumStressComponents];

      constexpr auto ElementTensorsColumn = leadDim<init::QStressNodal>();
#pragma unroll
      for (int i = 0; i < NumStressComponents; ++i) {
        localStresses[i] = qStressNodal[tid + ElementTensorsColumn * i];
      }

      // 1. Compute the mean stress for each node
      real meanStress = (localStresses[0] + localStresses[1] + localStresses[2]) / 3.0f;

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
          cellPlasticity.cohesionTimesCosAngularFriction[tid];
      const real sinAngularFriction = cellPlasticity.sinAngularFriction[tid];
      real taulim = cohesionTimesCosAngularFriction - meanStress * sinAngularFriction;
      taulim = std::max(static_cast<real>(0.0), taulim);

      if (tid == 0) {
        isAdjusted[0] = static_cast<unsigned>(false);
      }
      item.barrier();

      // 5. Compute the yield factor
      real yieldfactor = 0.0;
      if (tau > taulim) {
        isAdjusted[0] = static_cast<unsigned>(true);
        yieldfactor = ((taulim / tau) - 1.0) * oneMinusIntegratingFactor;
      }

      // 6. Adjust deviatoric stress tensor if a node within a node exceeds the elasticity region
      item.barrier();
      if (isAdjusted[0]) {
        real* __restrict eta = pstrainPtr[wid] + tensor::QStressNodal::size();
        real* __restrict localPstrain = pstrainPtr[wid];

        // 0.5 dstrain_{ij} dstrain_{ij}, in which a shear component stands for the two entries ij
        // and ji of the tensor
        real pstrainSq = 0;

#pragma unroll
        for (int i = 0; i < NumStressComponents; ++i) {
          const int q = tid + ElementTensorsColumn * i;

          const auto updatedStressNodal = localStresses[i] * yieldfactor;

          // the relaxation turns the stress it releases into plastic strain (see
          // Plasticity::computePlasticity)
          const real nodePstrainUpdate = -cellPlasticity.mufactor * updatedStressNodal;

          localPstrain[q] += nodePstrainUpdate;
          qStressNodal[q] = updatedStressNodal;

          pstrainSq += (i < 3 ? static_cast<real>(0.5) : static_cast<real>(1.0)) *
                       nodePstrainUpdate * nodePstrainUpdate;
        }

        eta[tid] += std::sqrt(pstrainSq);
      }
      if (tid == 0) {
        isAdjustableVector[wid] = isAdjusted[0];
        if (isAdjusted[0]) {
          auto yieldCounterAR =
              sycl::atomic_ref<std::size_t,
                               sycl::memory_order::relaxed,
                               sycl::memory_scope::device,
                               sycl::access::address_space::global_space>(*yieldCounter);

          // count the cell for the FLOPs of the yield, once, as the CPU does
          yieldCounterAR.fetch_add(1, sycl::memory_order::relaxed);
        }
      }
    });
  });
}

} // namespace seissol::kernels::device::aux::plasticity
