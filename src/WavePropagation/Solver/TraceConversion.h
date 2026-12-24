// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TRACECONVERSION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TRACECONVERSION_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/ConfigBoundary.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace seissol::kernels {

/// Writes `trace`, a trace of the configuration `Cfg` on a face, in the canonical form of its
/// family, of tensor::canonicalTrace<Cfg>::size() reals, to `canonical`.
template <typename Cfg>
void toCanonicalTrace(const Real<Cfg>* trace, CanonicalReal<Cfg>* canonical) {
  // the constants of the kernels are in the executable on the host
  static const auto HostPool = seissol::Pool<Cfg>::host();

  kernel::toCanonical<Cfg> krnl;
  krnl.bindGlobals(HostPool);
  krnl.faceTrace = trace;
  krnl.canonicalTrace = canonical;
  krnl.execute();
}

/// Writes the trace in the configuration `Cfg` that `canonical`, a trace in the canonical form of
/// its family, stands for, to `trace`.
template <typename Cfg>
void fromCanonicalTrace(const CanonicalReal<Cfg>* canonical, Real<Cfg>* trace) {
  static const auto HostPool = seissol::Pool<Cfg>::host();

  kernel::fromCanonical<Cfg> krnl;
  krnl.bindGlobals(HostPool);
  krnl.canonicalTrace = canonical;
  krnl.faceTraceNeighbor = trace;
  krnl.execute();
}

#ifdef ACL_DEVICE
/// Runs the device kernel `krnl`, which has all its operands, for a batch of `count` elements on
/// the stream of `runtime`, with the temporary memory that it takes; of a family, the member
/// `index`.
template <typename KernelT, typename... IndexT>
void executeBatched(KernelT& krnl,
                    std::size_t count,
                    parallel::runtime::StreamRuntime& runtime,
                    IndexT... index) {
  krnl.numElements = count;
  krnl.streamPtr = runtime.stream();
  if constexpr (KernelT::TmpMaxMemRequiredInBytes > 0) {
    auto temporaries = runtime.memoryHandle<std::int8_t>(KernelT::TmpMaxMemRequiredInBytes * count);
    krnl.linearAllocator.initialize(temporaries.get());
    krnl.execute(index...);
  } else {
    krnl.execute(index...);
  }
}

/// toCanonicalTrace for the `count` traces of a batch on the device, where the constants of the
/// kernels are in `pool`.
template <typename Cfg>
void toCanonicalTraces(const GlobalData<Cfg>& pool,
                       const Real<Cfg>** traces,
                       CanonicalReal<Cfg>** canonical,
                       std::size_t count,
                       parallel::runtime::StreamRuntime& runtime) {
  kernel::gpu_toCanonical<Cfg> krnl;
  krnl.bindGlobals(pool);
  krnl.faceTrace = traces;
  krnl.canonicalTrace = canonical;
  executeBatched(krnl, count, runtime);
}

/// The same for fromCanonicalTrace.
template <typename Cfg>
void fromCanonicalTraces(const GlobalData<Cfg>& pool,
                         const CanonicalReal<Cfg>** canonical,
                         Real<Cfg>** traces,
                         std::size_t count,
                         parallel::runtime::StreamRuntime& runtime) {
  kernel::gpu_fromCanonical<Cfg> krnl;
  krnl.bindGlobals(pool);
  krnl.canonicalTrace = canonical;
  krnl.faceTraceNeighbor = traces;
  executeBatched(krnl, count, runtime);
}
#endif

/// Converts `trace`, the trace a neighbor of the configuration `NeighborCfg` wrote on a face, into
/// `converted`, a trace of the configuration `Cfg` of the cell; if the neighbor is of another
/// family, with the coupling matrix `coupling` of the face, or for a companion into one in the
/// quantities of the neighbor (CoupledCorrectors), which needs none.
template <typename Cfg, typename NeighborCfg>
void convertNeighborTrace(const Real<NeighborCfg>* trace,
                          Real<Cfg>* converted,
                          const Real<Cfg>* coupling) {
  using CellKernels = generated::ConfigBoundaryKernels<Cfg>;
  using NeighborKernels = generated::ConfigBoundaryKernels<NeighborCfg>;

  static_assert(std::is_same_v<CanonicalReal<Cfg>, CanonicalReal<NeighborCfg>>);
  alignas(Alignment) CanonicalReal<NeighborCfg>
      canonical[tensor::canonicalTrace<NeighborCfg>::size()];
  toCanonicalTrace<NeighborCfg>(trace, canonical);

  if constexpr (FamilyConvertible<Cfg, NeighborCfg>) {
    // the same canonical form: both configurations are of one family
    static_assert(CellKernels::CanonicalOrder == NeighborKernels::CanonicalOrder &&
                  CellKernels::CanonicalQuantities == NeighborKernels::CanonicalQuantities);
    static_assert(tensor::canonicalTrace<Cfg>::size() ==
                  tensor::canonicalTrace<NeighborCfg>::size());
    fromCanonicalTrace<Cfg>(canonical, converted);
  } else {
    // the canonical form of the family of the neighbor, which is coupled to the one of the cell
    constexpr auto Family = FamilyOf<NeighborCfg>;
    static_assert(CellKernels::CoupledCanonicalOrder[Family] == NeighborKernels::CanonicalOrder &&
                  CellKernels::CoupledCanonicalQuantities[Family] ==
                      NeighborKernels::CanonicalQuantities);
    static_assert(tensor::coupledCanonicalTrace<Cfg>::size(Family) ==
                  tensor::canonicalTrace<NeighborCfg>::size());

    static const auto CellPool = seissol::Pool<Cfg>::host();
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

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TRACECONVERSION_H_
