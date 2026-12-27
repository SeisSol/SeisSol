// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"

/**
 * The variables of the cells that the nonlinear solver keeps in the storage of the cells (see LTS):
 * what the nodes of a cell hold of its internal variables beyond the polynomials, and on the
 * device, the scratchpads of what the host keeps per cell on its stack. While it runs the predictor
 * and the local integral of one cell after the other (LocalTmp), that is the operator the recursion
 * transports by in a step, and the integrals of the sources over the step, which the local integral
 * adds; within the neighbor integral of a cell that may be curved (CurvedParameters), what the
 * faces of the cell lift, until the inverse of its mass matrix is applied to it.
 */
namespace seissol::LTS {

// (one real where the configuration has none, as a variable needs a size)
template <typename Cfg>
using InternalDeviationArray =
    Real<Cfg>[zeroGuard(kernels::size<tensor::internalDeviation<Cfg>>())];

/// The damage and the breakage at the nodes of the step less the polynomials of the cell there,
/// where every node stops on its own (DamageStop): what a polynomial cannot hold of a field that
/// stops at some of the nodes and grows at others. The dofs hold the projection of the whole, so it
/// is zero in the beginning, and its own projection stays zero. With DamageStop::Limiter, all of it
/// stays zero.
struct InternalDeviation : public initializer::VariantVariable<InternalDeviationArray> {};
/// On the device: the operator by which the recursion of the predictor transports a cell in this
/// step.
struct TransportScratch : public initializer::VariantScratchpad<Real> {};
/// On the device: the integral of the sources of a cell over the step, which the local integral
/// adds.
struct SourceIntegralScratch : public initializer::VariantScratchpad<Real> {};
/// On the device: the same for the InternalDeviation of a cell whose nodes stop on their own.
struct DeviationIntegralScratch : public initializer::VariantScratchpad<Real> {};
/// On the device: what the faces of a cell that may be curved lift in the neighbor integral, until
/// the inverse of its mass matrix is applied to it.
struct CurvedUpdateScratch : public initializer::VariantScratchpad<Real> {};

} // namespace seissol::LTS

namespace seissol::kernels::solver::nonlinearck {

/// Adds the variables of the nonlinear solver to the storage of the cells `storage`. The nodes of
/// a cell get memory where each of them stops on its own.
inline void addStorage(LTS::Storage& storage, const SimulationSettings& settings) {
  using namespace initializer;
  storage.add<LTS::InternalDeviation>(
      settings.internalAtPoints ? LayerMask(Ghost)
                                : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
      PagesizeHeap,
      LTS::allocationModeWP(LTS::AllocationPreset::Dofs));

  if constexpr (isDeviceOn()) {
    storage.add<LTS::TransportScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
    storage.add<LTS::SourceIntegralScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
    storage.add<LTS::DeviationIntegralScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
    storage.add<LTS::CurvedUpdateScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
  }
}

/// Whether the nodes of the cells of `storage` have memory for internal variables of their own.
inline bool hasInternalAtPoints(const LTS::Storage& storage) {
  return storage.info<LTS::InternalDeviation>().mask == initializer::LayerMask(Ghost);
}

template <typename Cfg>
void setScratchpadSizes(LTS::Layer& layer) {
  layer.setEntrySize<LTS::TransportScratch>(
      layer.size() * kernels::familySize<tensor::transport<Cfg>>() * sizeof(Real<Cfg>));
  layer.setEntrySize<LTS::SourceIntegralScratch>(
      layer.size() * kernels::size<tensor::sourceI<Cfg>>() * sizeof(Real<Cfg>));
  // (only where the nodes have memory for what they gain)
  const bool atPoints = layer.var<LTS::InternalDeviation>(Cfg()) != nullptr;
  layer.setEntrySize<LTS::DeviationIntegralScratch>(
      atPoints ? layer.size() * kernels::size<tensor::deviationI<Cfg>>() * sizeof(Real<Cfg>) : 0);
  layer.setEntrySize<LTS::CurvedUpdateScratch>(
      layer.size() * kernels::size<tensor::curvedUpdate<Cfg>>() * sizeof(Real<Cfg>));
}

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_
