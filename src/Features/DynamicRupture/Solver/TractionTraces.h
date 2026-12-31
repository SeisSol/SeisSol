// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Impedance.h" // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/TraceConversion.h"

#include <cstddef>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

/// What a fault hands its cells in the configurations with FaultHandsTraction: the traction that
/// the friction law imposes on a face, as the trace of a neighbor.
///
/// The law changes the state of a side by waves that enter its cell, so the change of the velocity
/// follows from that of the traction, and the flux into the cell is the one of a free surface under
/// the imposed traction. The corrector of the cell applies the operator of a free surface
/// (initializer::initializeCellLocalMatrices) to its own trace less the one that is written here,
/// as at a face with a neighbor. Both sides take the same traction, each in the parametrisation
/// that its neighbor across the fault would write a trace in.
namespace seissol::kernels {

/// Sets the matrix with which a fault face turns its traction into the stress of its traces
/// (DRGodunovData::tractionRotation): the columns of the tractions of `rotationOutOfFault`, the
/// rotation of the quantities out of the coordinates of the face (tensor::T).
template <typename Cfg>
void setTractionRotation(DRGodunovData<Cfg>& godunovData, const Real<Cfg>* rotationOutOfFault) {
  using Impedance = seissol::model::ImpedanceCompute<seissol::model::MaterialOf<Cfg>>;
  const auto outOfFault = init::T<Cfg>::view::create(rotationOutOfFault);
  init::tractionRotation<Cfg>::view::create(godunovData.tractionRotation)
      .forall([&](const auto* entry, auto& value) {
        value = outOfFault(entry[1], Impedance::TractionIndices[entry[0]]);
      });
}

/// Writes the traces of the traction `imposedTraction` that a fault face of the configuration `Cfg`
/// imposes at its points, in its coordinates, summed up over the step: `traces[0]` for the cell of
/// the plus side, and `traces[1]` for the one of the minus side. `godunovData` has the rotation of
/// the traction (setTractionRotation).
template <typename Cfg>
void writeTractionTraces(const DRGodunovData<Cfg>& godunovData,
                         const Real<Cfg>* imposedTraction,
                         seissol::DynamicRupture::TractionTraceArray<Cfg>& traces) {
  // the constants of the kernels are in the executable on the host
  static const auto HostPool = seissol::Pool<Cfg>::host();

  dynamicRupture::kernel::tractionTraces<Cfg> krnl;
  krnl.bindGlobals(HostPool);
  krnl.tractionRotation = godunovData.tractionRotation;
  krnl.imposedTraction = imposedTraction;
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    krnl.tractionTrace(side) = traces[side];
  }
  krnl.execute();
}

#ifdef ACL_DEVICE
/// How far DRGodunovData::tractionRotation is behind the rotation into the coordinates of the face,
/// DRGodunovData::dataTinvT, to which the batches of the faces point.
template <typename Cfg>
constexpr std::size_t TractionRotationOffset =
    (offsetof(DRGodunovData<Cfg>, tractionRotation) - offsetof(DRGodunovData<Cfg>, dataTinvT)) /
    sizeof(Real<Cfg>);

/// The same for the `count` faces of a batch on the device, where the constants of the kernels are
/// in `pool`, and `traces` points to both traces of each face; `rotations` to the rotations into
/// the coordinates of the faces.
template <typename Cfg>
void writeTractionTracesBatched(const GlobalData<Cfg>& pool,
                                const Real<Cfg>** rotations,
                                const Real<Cfg>** imposedTractions,
                                Real<Cfg>** traces,
                                std::size_t count,
                                parallel::runtime::StreamRuntime& runtime) {
  dynamicRupture::kernel::gpu_tractionTraces<Cfg> krnl;
  krnl.bindGlobals(pool);
  krnl.tractionRotation = rotations;
  krnl.extraOffset_tractionRotation = TractionRotationOffset<Cfg>;
  krnl.imposedTraction = imposedTractions;
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    krnl.tractionTrace(side) = traces;
    krnl.extraOffset_tractionTrace(side) = side * SolverOf<Cfg>::FaceTraceSize;
  }
  executeBatched(krnl, count, runtime.stream());
}

/// The same for all faces of a layer, with the batch in its table `table` (see
/// recording::DynamicRuptureRecorder); nothing where the fault hands its cells the imposed state.
template <typename Cfg>
void writeTractionTraces(const GlobalData<Cfg>& pool,
                         recording::ConditionalTable& table,
                         parallel::runtime::StreamRuntime& runtime) {
  if constexpr (FaultHandsTraction<Cfg>) {
    using namespace recording;
    using real = Real<Cfg>;
    const auto found = table.find(ConditionalKey(*KernelNames::DrTraction));
    if (found == table.end()) {
      return;
    }
    auto& batch = found->second;
    auto* imposedTractions = batch.template get<real*>(inner_keys::Dr::Id::ImposedTraction);
    writeTractionTracesBatched<Cfg>(
        pool,
        const_cast<const real**>(
            batch.template get<real*>(inner_keys::Dr::Id::TinvT)->getDeviceDataPtr()),
        const_cast<const real**>(imposedTractions->getDeviceDataPtr()),
        batch.template get<real*>(inner_keys::Dr::Id::TractionTraces)->getDeviceDataPtr(),
        imposedTractions->getSize(),
        runtime);
  }
}
#endif

/// What the traces of a face take; nothing where the fault hands its cells the imposed state.
template <typename Cfg>
PerformanceEstimate tractionTraceMetrics() {
  if constexpr (FaultHandsTraction<Cfg>) {
    return SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::tractionTraces<Cfg>,
                                   dynamicRupture::kernel::gpu_tractionTraces<Cfg>)();
  } else {
    return {};
  }
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_H_
