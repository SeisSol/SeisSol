// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_PROXY_ALLOCATOR_H_
#define SEISSOL_SRC_PROXY_ALLOCATOR_H_

#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Common/Real.h"
#include "Kernels/DynamicRupture.h"
#include "Kernels/Local.h"
#include "Kernels/Neighbor.h"
#include "Kernels/Solver.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/GlobalData.h"
#include "Memory/Tree/LTSTree.h"
#include "Memory/Tree/Layer.h"
#include "Parallel/Runtime/Stream.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Initializer/BatchRecorders/Recorders.h"

#include <Device/device.h>
#endif

namespace seissol::proxy {

/// The cells of a real mesh layer, with their neighbors and face relations, as the storage
/// offering's M2 harness writes them (prep_mesh.py): a header of two int64 (the cells, the ghost
/// cells), then per cell int32 neighbor[4] (an index; at or past the cells a ghost; -1 none), int8
/// relation[4] (the neighbor's face) and int8 type[4] (0 regular, 1 boundary, 3 dynamic rupture).
/// It lets the proxy run its kernels on a mesh's neighbors in a given cell order (e.g. the file's
/// or a Morton curve's) instead of random ones.
struct ProxyLayer {
  std::size_t ghosts{0};
  std::vector<std::array<std::int32_t, Cell::NumFaces>> neighbors;
  std::vector<std::array<std::int8_t, Cell::NumFaces>> relations;
  std::vector<std::array<std::int8_t, Cell::NumFaces>> types;
};

/// Reads a ProxyLayer; throws std::runtime_error where the file cannot be read.
std::shared_ptr<const ProxyLayer> readProxyLayer(const std::string& path);

/// The data the kernels of the proxy run on: one layer of cells and, if needed, of fault faces, in
/// the configuration `config`.
struct ProxyData {
  ProxyData(std::size_t cellCount,
            ConfigId config,
            std::shared_ptr<const ProxyLayer> meshLayer = nullptr);
  virtual ~ProxyData() = default;

  ProxyData(const ProxyData&) = delete;
  ProxyData(ProxyData&&) = delete;
  auto operator=(const ProxyData&) = delete;
  auto operator=(ProxyData&&) = delete;

  std::size_t cellCount;
  ConfigId config;
  /// the neighbors and relations of a real mesh layer, or none (random ones)
  std::shared_ptr<const ProxyLayer> meshLayer;

  LTS::Storage ltsStorage;
  DynamicRupture::Storage drStorage;

  seissol::memory::ManagedAllocator allocator;

  initializer::LayerIdentifier layerId;
};

/// The data of the proxy in the configuration `Cfg`, together with the kernels and the global data
/// of that configuration.
template <typename Cfg>
struct ProxyDataImpl : public ProxyData {
  using real = Real<Cfg>;

  ProxyDataImpl(std::size_t cellCount,
                bool enableDR,
                std::shared_ptr<const ProxyLayer> meshLayer = nullptr);

  GlobalData<Cfg> globalDataOnHost;
  GlobalData<Cfg> globalDataOnDevice;

  real* fakeDerivatives = nullptr;
  real* fakeDerivativesHost = nullptr;

  kernels::TimeBasis<Cfg> timeBasis{Cfg::ConvergenceOrder};

  kernels::Spacetime<Cfg> spacetimeKernel;
  kernels::Time<Cfg> timeKernel;
  kernels::Local<Cfg> localKernel;
  kernels::Neighbor<Cfg> neighborKernel;
  kernels::DynamicRupture<Cfg> dynRupKernel;

  private:
  void initGlobalData();
  void initDataStructures(bool enableDR);
  void initDataStructuresOnDevice(bool enableDR);
};

/// Allocates the data of the proxy in the configuration `config`; with `meshLayer`, on its cells
/// and neighbors (`cellCount` is then its number of cells).
std::shared_ptr<ProxyData> makeProxyData(ConfigId config,
                                         std::size_t cellCount,
                                         bool enableDR,
                                         std::shared_ptr<const ProxyLayer> meshLayer = nullptr);

/// Calls `function` with `data` as the data of its configuration, i.e. as a `ProxyDataImpl<Cfg>`.
template <typename F>
decltype(auto) dispatchProxyData(ProxyData& data, F&& function) {
  return dispatchConfig(data.config, [&](auto cfg) -> decltype(auto) {
    using Cfg = decltype(cfg);
    return std::invoke(std::forward<F>(function), static_cast<ProxyDataImpl<Cfg>&>(data));
  });
}

} // namespace seissol::proxy

#endif // SEISSOL_SRC_PROXY_ALLOCATOR_H_
