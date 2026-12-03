// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_PROXY_ALLOCATOR_H_
#define SEISSOL_SRC_PROXY_ALLOCATOR_H_

#include "Config.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Solver/DynamicRupture.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "WavePropagation/Solver/Local.h"
#include "WavePropagation/Solver/Neighbor.h"
#include "WavePropagation/Solver/Solver.h"

#include <unordered_set>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Kernels/BatchRecorders/Recorders.h"

#include <Device/device.h>
#endif

namespace seissol::proxy {

struct ProxyData {
  std::size_t cellCount;

  LTS::Storage ltsStorage;
  DynamicRupture::Storage drStorage;

  GlobalData globalDataOnHost;
  GlobalData globalDataOnDevice;

  // the traces of the time derivatives a fault face reads of either side
  real* fakeDerivatives = nullptr;
  real* fakeDerivativesHost = nullptr;

  // the time integral of every cell, which the predictor writes and the local kernel reads
  real* integrals = nullptr;

  kernels::Solver::TimeBasis<real> timeBasis{Config::ConvergenceOrder};

  kernels::Spacetime spacetimeKernel;
  kernels::Time timeKernel;
  kernels::Local localKernel;
  kernels::Neighbor neighborKernel;
  kernels::DynamicRupture dynRupKernel;

  seissol::memory::ManagedAllocator allocator;

  ProxyData(std::size_t cellCount, bool enableDR);

  initializer::LayerIdentifier layerId;

  // TODO: check copyability (probably not)

  private:
  void initGlobalData();
  void initDataStructures(bool enableDR);
  void initDataStructuresOnDevice(bool enableDR);
};

} // namespace seissol::proxy

#endif // SEISSOL_SRC_PROXY_ALLOCATOR_H_
