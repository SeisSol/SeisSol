// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXES_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/Storage.h"

#include <cassert>
#include <cstddef>
#include <cstdint>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Parallel/Runtime/Stream.h"

#include <iterator>
#endif

namespace seissol::kernels {

/// Lifts the flux the fault imposes on the fault face `face` of a cell (LTS::DRMapping) from the
/// points of the face into `target`, the operand the kernel adds to, e.g.
/// operand<tensor::Q>(update); `prototype` is a nodalFlux kernel with its globals bound.
template <typename Cfg, typename KernelT, typename TargetT>
void applyFaultFlux(const KernelT& prototype,
                    const TargetT& target,
                    LTS::Ref<Cfg>& data,
                    std::size_t face) {
  const auto& mapping = data.template get<LTS::DRMapping>()[face];
  assert(reinterpret_cast<std::uintptr_t>(mapping.godunov) % Vectorsize == 0);
  KernelT krnl = prototype;
  bindOperands<Cfg>(krnl,
                    target,
                    operand<tensor::QInterpolated>(mapping.godunov),
                    laidOutAs<FaultFluxLayout<Cfg>>(mapping.fluxSolver));
  krnl.execute(mapping.side, mapping.faceRelation);
}

/// The same for all the fault faces of a cell.
template <typename Cfg, typename KernelT, typename TargetT>
void applyFaultFluxes(const KernelT& prototype, const TargetT& target, LTS::Ref<Cfg>& data) {
  const auto& cellInformation = data.template get<LTS::CellInformation>();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      applyFaultFlux<Cfg>(prototype, target, data, face);
    }
  }
}

#ifdef ACL_DEVICE
/// applyFaultFluxes for the batches the recorder noted (recording::NeighIntegrationRecorder), one
/// per side and face relation, with a variable of these for `target`.
template <typename Cfg, typename KernelT, typename TargetT>
void applyFaultFluxesBatched(const KernelT& prototype,
                             const TargetT& target,
                             recording::ConditionalTable& table,
                             parallel::runtime::StreamRuntime& runtime) {
  using namespace seissol::recording;
  static_assert(std::size(KernelT::ExecutePtrs) == *DrFaceRelations::Count);
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // the side is the minor index here, cf. the NeighIntegrationRecorder
    const auto keyOf = [&](std::size_t relation) {
      return ConditionalKey(*KernelNames::NeighborFlux,
                            *FaceKinds::DynamicRupture,
                            face,
                            face + Cell::NumFaces * relation);
    };
    // The face relations of one face are different cells. Only the ones with cells get a branch,
    // and so a node in a graph.
    runtime.envMany(
        *DrFaceRelations::PerFace,
        [&](void* stream, std::size_t relation) {
          KernelT krnl = prototype;
          bindOperandsBatched<Cfg>(krnl,
                                   table[keyOf(relation)],
                                   target,
                                   operand<tensor::QInterpolated>(inner_keys::Wp::Id::Godunov),
                                   laidOutAs<FaultFluxLayout<Cfg>>(inner_keys::Wp::Id::FluxSolver));
          runBatched<Cfg>(krnl, stream, face, relation);
        },
        [&](std::size_t relation) { return table.contains(keyOf(relation)); });
  }
}
#endif

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXES_H_
