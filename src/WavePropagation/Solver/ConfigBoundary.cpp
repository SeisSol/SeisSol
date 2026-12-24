// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ConfigBoundary.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <any>
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
// the global data and the families of the device kernels
#include "Core/Memory/Typedefs.h"
#include "WavePropagation/Physics/Common.h"

#include <Device/device.h>
#include <cstdint>
#include <functional>
#include <utility>
#endif

namespace seissol::kernels {

namespace {

/// Converts `trace`, the trace a neighbor of the configuration `NeighborCfg` wrote on a face, into
/// `converted`, a trace of the configuration `Cfg` of the cell; if the neighbor is of another
/// family, with the coupling matrix `coupling` of the face, or for a companion into one in the
/// quantities of the neighbor (CoupledCorrectors).
template <typename Cfg, typename NeighborCfg>
void convertNeighborTrace(const Real<NeighborCfg>* trace,
                          Real<Cfg>* converted,
                          const Real<Cfg>* coupling) {
  using CellKernels = generated::ConfigBoundaryKernels<Cfg>;
  using NeighborKernels = generated::ConfigBoundaryKernels<NeighborCfg>;

  // the constants of the kernels are in the executable on the host
  static const auto NeighborPool = seissol::Pool<NeighborCfg>::host();
  static const auto CellPool = seissol::Pool<Cfg>::host();

  static_assert(std::is_same_v<CanonicalReal<Cfg>, CanonicalReal<NeighborCfg>>);
  alignas(Alignment) CanonicalReal<NeighborCfg>
      canonical[tensor::canonicalTrace<NeighborCfg>::size()];

  kernel::toCanonical<NeighborCfg> toCanonical;
  toCanonical.bindGlobals(NeighborPool);
  toCanonical.faceTrace = trace;
  toCanonical.canonicalTrace = canonical;
  toCanonical.execute();

  if constexpr (FamilyConvertible<Cfg, NeighborCfg>) {
    // the same canonical form: both configurations are of one family
    static_assert(CellKernels::CanonicalOrder == NeighborKernels::CanonicalOrder &&
                  CellKernels::CanonicalQuantities == NeighborKernels::CanonicalQuantities);
    static_assert(tensor::canonicalTrace<Cfg>::size() ==
                  tensor::canonicalTrace<NeighborCfg>::size());

    kernel::fromCanonical<Cfg> fromCanonical;
    fromCanonical.bindGlobals(CellPool);
    fromCanonical.canonicalTrace = canonical;
    fromCanonical.faceTraceNeighbor = converted;
    fromCanonical.execute();
  } else {
    // the canonical form of the family of the neighbor, which is coupled to the one of the cell
    constexpr auto Family = FamilyOf<NeighborCfg>;
    static_assert(CellKernels::CoupledCanonicalOrder[Family] == NeighborKernels::CanonicalOrder &&
                  CellKernels::CoupledCanonicalQuantities[Family] ==
                      NeighborKernels::CanonicalQuantities);
    static_assert(tensor::coupledCanonicalTrace<Cfg>::size(Family) ==
                  tensor::canonicalTrace<NeighborCfg>::size());

    kernel::fromCoupledCanonical<Cfg> fromCoupledCanonical;
    fromCoupledCanonical.bindGlobals(CellPool);
    fromCoupledCanonical.coupledCanonicalTrace(Family) = canonical;
    if constexpr (CoupledCorrectors<Cfg>) {
      fromCoupledCanonical.coupledTrace(Family) = converted;
    } else {
      assert(coupling != nullptr);
      fromCoupledCanonical.coupling(Family) = coupling;
      fromCoupledCanonical.faceTraceNeighbor = converted;
    }
    fromCoupledCanonical.execute(Family);
  }
}

#ifdef ACL_DEVICE
/// Runs `execute` for the device kernel `krnl` of `numElements` elements on `stream`, with the
/// temporary memory it needs.
template <typename Kernel, typename F>
void executeWithTemporaries(Kernel& krnl, std::size_t numElements, void* stream, F&& execute) {
  krnl.numElements = numElements;
  krnl.streamPtr = stream;
  void* temporaries = nullptr;
  if constexpr (Kernel::TmpMaxMemRequiredInBytes > 0) {
    const auto& device = ::device::DeviceInstance::instance();
    temporaries =
        device.api().allocMemAsync(Kernel::TmpMaxMemRequiredInBytes * numElements, stream);
    krnl.linearAllocator.initialize(static_cast<std::int8_t*>(temporaries));
  }
  std::invoke(std::forward<F>(execute));
  if (temporaries != nullptr) {
    ::device::DeviceInstance::instance().api().freeMemAsync(temporaries, stream);
  }
}
#endif

template <typename Cfg>
constexpr bool CanonicalOfMaterial = !generated::ConfigBoundaryKernels<Cfg>::ToCanonicalHost ||
                                     generated::ConfigBoundaryKernels<Cfg>::CanonicalQuantities ==
                                         model::MaterialOf<Cfg>::RiemannMaterial::NumQuantities;

} // namespace

template <typename Cfg>
bool coupledFace(const CellLocalInformation& cellInformation,
                 std::size_t face,
                 std::size_t* family) {
  const auto neighborConfig = cellInformation.neighborConfigIds[face];
  if (cellInformation.faceTypes[face] != FaceType::Regular ||
      traceCompatible(configIdOf<Cfg>(), neighborConfig)) {
    return false;
  }
  return dispatchConfig(neighborConfig, [&](auto neighborCfg) {
    using NeighborCfg = decltype(neighborCfg);
    if (family != nullptr) {
      *family = FamilyOf<NeighborCfg>;
    }
    return CoupledConvertible<Cfg, NeighborCfg> || TakesCorrector<Cfg, NeighborCfg>;
  });
}

bool alwaysWeightAdjusted(ConfigId config) {
  return dispatchConfig(config, [](auto cfg) { return AlwaysWeightAdjusted<decltype(cfg)>; });
}

bool weightAdjustedTowards(ConfigId cell, ConfigId neighbor) {
  if (traceCompatible(cell, neighbor)) {
    return false;
  }
  return dispatchConfig(cell, [&](auto cellCfg) {
    return dispatchConfig(neighbor, [&](auto neighborCfg) {
      return TakesCorrector<decltype(cellCfg), decltype(neighborCfg)>;
    });
  });
}

bool traceCompatible(ConfigId cell, ConfigId neighbor) {
  if (cell == neighbor || cell >= builtConfigCount() || neighbor >= builtConfigCount()) {
    return true;
  }
  // per pair of configurations, once
  static const auto Compatible = [] {
    const auto count = builtConfigCount();
    std::vector<bool> table(count * count, false);
    for (ConfigId first = 0; first < count; ++first) {
      for (ConfigId second = 0; second < count; ++second) {
        if (first == second) {
          table[first * count + second] = true;
          continue;
        }
        if (baseConfig(first) != baseConfig(second)) {
          continue;
        }
        table[first * count + second] = dispatchConfig(first, [&](auto firstCfg) {
          return dispatchConfig(second, [&](auto secondCfg) {
            using First = decltype(firstCfg);
            using Second = decltype(secondCfg);
            return std::is_same_v<Real<First>, Real<Second>> &&
                   SolverOf<First>::FaceTraceSize == SolverOf<Second>::FaceTraceSize &&
                   SolverOf<First>::FaceDerivativesSize == SolverOf<Second>::FaceDerivativesSize;
          });
        });
      }
    }
    return table;
  }();
  return Compatible[cell * builtConfigCount() + neighbor];
}

bool deviceConvertible(ConfigId cell, ConfigId neighbor) {
  return dispatchConfig(cell, [&](auto cellCfg) {
    return dispatchConfig(neighbor, [&](auto neighborCfg) {
      return DeviceConvertible<decltype(cellCfg), decltype(neighborCfg)>;
    });
  });
}

namespace configboundary {

recording::ConditionalKey timeKey(ConfigId neighbor) {
  using namespace seissol::recording;
  return ConditionalKey(
      *KernelNames::ConfigBoundary, *ComputationKind::WithLtsDerivatives, neighbor);
}

recording::ConditionalKey toCanonicalKey(ConfigId neighbor) {
  using namespace seissol::recording;
  return ConditionalKey(*KernelNames::ConfigBoundary, *ComputationKind::None, neighbor);
}

recording::ConditionalKey fromCanonicalKey() {
  using namespace seissol::recording;
  return ConditionalKey(*KernelNames::ConfigBoundary, *ComputationKind::None, *FaceId::Any, 0);
}

recording::ConditionalKey fromCoupledCanonicalKey(std::size_t family) {
  using namespace seissol::recording;
  // after fromCanonicalKey
  return ConditionalKey(
      *KernelNames::ConfigBoundary, *ComputationKind::None, *FaceId::Any, 1 + family);
}

recording::ConditionalKey correctorKey(std::size_t face, std::size_t family) {
  using namespace seissol::recording;
  return ConditionalKey(KernelNames::FaceCorrector || KernelNames::ConfigBoundary,
                        *ComputationKind::None,
                        face,
                        family);
}

} // namespace configboundary

template <typename Cfg>
ConfigBoundary<Cfg>::ConfigBoundary(const std::vector<ConfigId>& configs)
    : neighbors_(builtConfigCount()), devicePools_(builtConfigCount(), nullptr) {
  for (const auto config : configs) {
    if (!traceCompatible(configIdOf<Cfg>(), config)) {
      neighbors_.at(config) = Neighbor{};
      empty_ = false;
    }
  }
}

template <typename Cfg>
void ConfigBoundary<Cfg>::setIntervals(double timestep,
                                       double subTimeStart,
                                       double neighborTimestep) {
  for (ConfigId config = 0; config < neighbors_.size(); ++config) {
    if (neighbors_[config].has_value()) {
      dispatchConfig(config, [&](auto neighborCfg) {
        using NeighborCfg = decltype(neighborCfg);
        // in the time basis of the solver of the neighbor, as what its time kernel takes
        neighbors_[config]->subtimeCoeffs = timeBasis<NeighborCfg>().integrate(
            subTimeStart, timestep + subTimeStart, neighborTimestep);
      });
    }
  }
}

template <typename Cfg>
void ConfigBoundary<Cfg>::computeNeighborTraces(
    const CellLocalInformation& cellInformation,
    const std::array<real*, Cell::NumFaces>& coupling,
    const std::array<void*, Cell::NumFaces>& faceNeighbors,
    const real* zeroTrace,
    const std::array<real*, Cell::NumFaces>& traceBuffers,
    std::array<const real*, Cell::NumFaces>& neighborTraces,
    std::array<const real*, Cell::NumFaces>& coupledTraces) const {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const auto neighborConfig = cellInformation.neighborConfigIds[face];
    if (cellInformation.faceTypes[face] != FaceType::Regular ||
        traceCompatible(configIdOf<Cfg>(), neighborConfig)) {
      continue;
    }
    assert(neighborConfig < neighbors_.size() && neighbors_[neighborConfig].has_value());
    const auto& neighbor = neighbors_[neighborConfig].value();

    dispatchConfig(neighborConfig, [&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      // a neighbor of the same configuration is skipped above
      if constexpr (!std::is_same_v<NeighborCfg, Cfg>) {
        computeNeighborTrace<NeighborCfg>(cellInformation,
                                          face,
                                          neighbor,
                                          coupling[face],
                                          faceNeighbors[face],
                                          traceBuffers[face]);
        if constexpr (CoupledConvertible<Cfg, NeighborCfg> || TakesCorrector<Cfg, NeighborCfg>) {
          // the corrector applies the flux of the cell alone to the converted trace, and the jump
          // of the cell's own trace against zero; or the face has a corrector of its own
          neighborTraces[face] = zeroTrace;
          coupledTraces[face] = traceBuffers[face];
        } else {
          neighborTraces[face] = traceBuffers[face];
        }
      }
    });
  }
}

template <typename Cfg>
template <typename NeighborCfg>
void ConfigBoundary<Cfg>::computeNeighborTrace(const CellLocalInformation& cellInformation,
                                               std::size_t face,
                                               const Neighbor& neighbor,
                                               const real* coupling,
                                               const void* faceNeighbor,
                                               real* traceBuffer) {
  using NeighborReal = Real<NeighborCfg>;
  if constexpr (!Convertible<Cfg, NeighborCfg>) {
    // checkConfigBoundaries admits only the faces between the configurations that fuse the same
    // number of simulations
    logError() << "No conversion from the configuration"
               << configName(configValue(configIdOf<NeighborCfg>())) << "into"
               << configName(configValue(configIdOf<Cfg>())) << "was generated.";
  } else {
    alignas(Alignment) NeighborReal buffer[SolverOf<NeighborCfg>::FaceTraceSize];
    const NeighborReal* trace = nullptr;
    if (cellInformation.ltsSetup.neighborBuffer(face) != BufferType::Derivatives) {
      // the neighbor wrote the trace over the time step of the cell
      trace = static_cast<const NeighborReal*>(faceNeighbor);
    } else {
      // the neighbor takes a larger time step: the traces of its time derivatives, evaluated over
      // the part of it the cell takes, as in TimeCommon, in the time basis of the neighbor
      assert(!cellInformation.ltsSetup.neighborGTSRelation(face));
      const auto& coeffs =
          std::any_cast<const TimeCoefficients<NeighborCfg>&>(neighbor.subtimeCoeffs);
      Time<NeighborCfg> time;
      time.evaluateTrace(coeffs, static_cast<const NeighborReal*>(faceNeighbor), buffer);
      trace = buffer;
    }
    convertNeighborTrace<Cfg, NeighborCfg>(trace, traceBuffer, coupling);
  }
}

template <typename Cfg>
std::size_t ConfigBoundary<Cfg>::scratchBytes(ConfigId neighbor) {
  return dispatchConfig(neighbor, [&](auto neighborCfg) -> std::size_t {
    using NeighborCfg = decltype(neighborCfg);
    if constexpr (DeviceConvertible<Cfg, NeighborCfg>) {
      using configboundary::alignScratch;
      return alignScratch(SolverOf<NeighborCfg>::FaceTraceSize * sizeof(Real<NeighborCfg>)) +
             alignScratch(tensor::canonicalTrace<NeighborCfg>::size() *
                          sizeof(CanonicalReal<NeighborCfg>)) +
             alignScratch(neighborTraceSize<Cfg>() * sizeof(real));
    } else {
      return 0;
    }
  });
}

template <typename Cfg>
bool ConfigBoundary<Cfg>::hasBatchedCanonical(const recording::ConditionalTable& table,
                                              ConfigId neighbor) const {
  // (the traces that get evaluated first are among those that get converted)
  return neighbors_.at(neighbor).has_value() &&
         table.contains(configboundary::toCanonicalKey(neighbor));
}

template <typename Cfg>
void ConfigBoundary<Cfg>::computeBatchedCanonical(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM ConfigId neighbor,
    SEISSOL_GPU_PARAM void* stream) const {
#ifdef ACL_DEVICE
  dispatchConfig(neighbor, [&](auto neighborCfg) {
    using NeighborCfg = decltype(neighborCfg);
    if constexpr (!std::is_same_v<NeighborCfg, Cfg> && DeviceConvertible<Cfg, NeighborCfg>) {
      computeBatchedCanonicalOf<NeighborCfg>(table, neighbors_.at(neighbor).value(), stream);
    }
  });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void ConfigBoundary<Cfg>::computeBatchedFromCanonical(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) const {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  using Kernels = generated::ConfigBoundaryKernels<Cfg>;

  const auto* pool = static_cast<const GlobalData<Cfg>*>(devicePools_.at(configIdOf<Cfg>()));
  // from the canonical form of the family of the cells first, then from those of the coupled
  // families: each into the traces of other faces
  const auto keyOf = [](std::size_t part) {
    return part == 0 ? configboundary::fromCanonicalKey()
                     : configboundary::fromCoupledCanonicalKey(part - 1);
  };
  runtime.envShort(
      1 + model::FamilyCount,
      [&](void* stream, std::size_t part) {
        auto& entry = table.at(keyOf(part));
        auto* canonical =
            entry.template get<CanonicalReal<Cfg>*>(inner_keys::Wp::Id::CanonicalTrace);
        auto* traces = entry.template get<real*>(inner_keys::Wp::Id::FaceTraceNeighbor);
        assert(pool != nullptr);
        if (part == 0) {
          if constexpr (Kernels::Device) {
            kernel::gpu_fromCanonical<Cfg> krnl;
            krnl.bindGlobals(*pool);
            krnl.canonicalTrace =
                const_cast<const CanonicalReal<Cfg>**>(canonical->getDeviceDataPtr());
            krnl.faceTraceNeighbor = traces->getDeviceDataPtr();
            executeWithTemporaries(krnl, traces->getSize(), stream, [&] { krnl.execute(); });
          }
        } else {
          if constexpr (!std::is_void_v<kernel::gpu_fromCoupledCanonical<Cfg>>) {
            const std::size_t family = part - 1;
            kernel::gpu_fromCoupledCanonical<Cfg> krnl;
            krnl.bindGlobals(*pool);
            krnl.coupledCanonicalTrace(family) =
                const_cast<const CanonicalReal<Cfg>**>(canonical->getDeviceDataPtr());
            if constexpr (CoupledCorrectors<Cfg>) {
              krnl.coupledTrace(family) = traces->getDeviceDataPtr();
            } else {
              auto* coupling = entry.template get<real*>(inner_keys::Wp::Id::Coupling);
              krnl.coupling(family) = const_cast<const real**>(coupling->getDeviceDataPtr());
              krnl.faceTraceNeighbor = traces->getDeviceDataPtr();
            }
            executeWithTemporaries(krnl, traces->getSize(), stream, [&] { krnl.execute(family); });
          }
        }
      },
      [&](std::size_t part) {
        return (part == 0 ? Kernels::Device : Kernels::CoupledDevice[part - 1]) &&
               table.contains(keyOf(part));
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
template <typename NeighborCfg>
void ConfigBoundary<Cfg>::computeBatchedCanonicalOf(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM const Neighbor& neighbor,
    SEISSOL_GPU_PARAM void* stream) const {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  using NeighborReal = Real<NeighborCfg>;

  // the traces of the neighbors that take a larger time step, in their time basis
  {
    const ConditionalKey key = configboundary::timeKey(configIdOf<NeighborCfg>());
    if (table.contains(key)) {
      auto& entry = table.at(key);
      const auto& coeffs =
          std::any_cast<const TimeCoefficients<NeighborCfg>&>(neighbor.subtimeCoeffs);
      auto* derivatives = entry.get<NeighborReal*>(inner_keys::Wp::Id::FaceBuffer);
      auto* traces = entry.get<NeighborReal*>(inner_keys::Wp::Id::FaceTrace);
      Time<NeighborCfg> time;
      time.evaluateTraceBatched(coeffs,
                                const_cast<const NeighborReal**>(derivatives->getDeviceDataPtr()),
                                traces->getDeviceDataPtr(),
                                traces->getSize(),
                                stream);
    }
  }

  const ConditionalKey key = configboundary::toCanonicalKey(configIdOf<NeighborCfg>());
  if (table.contains(key)) {
    auto& entry = table.at(key);
    auto* traces = entry.get<NeighborReal*>(inner_keys::Wp::Id::FaceTrace);
    auto* canonical = entry.get<CanonicalReal<NeighborCfg>*>(inner_keys::Wp::Id::CanonicalTrace);
    const auto* pool =
        static_cast<const GlobalData<NeighborCfg>*>(devicePools_.at(configIdOf<NeighborCfg>()));
    assert(pool != nullptr);
    kernel::gpu_toCanonical<NeighborCfg> krnl;
    krnl.bindGlobals(*pool);
    krnl.faceTrace = const_cast<const NeighborReal**>(traces->getDeviceDataPtr());
    krnl.canonicalTrace = canonical->getDeviceDataPtr();
    executeWithTemporaries(krnl, traces->getSize(), stream, [&] { krnl.execute(); });
  }
#endif
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  static_assert(CanonicalOfMaterial<Cfg>);                                                         \
  template bool coupledFace<Cfg>(const CellLocalInformation&, std::size_t, std::size_t*);          \
  template class ConfigBoundary<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
