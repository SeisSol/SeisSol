// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"

/**
 * The variables of the cells that the nonlinear solver keeps in the storage of the cells (see LTS):
 * on the device, the scratchpads of what the host keeps per cell on its stack. While it runs the
 * predictor and the local integral of one cell after the other (LocalTmp), that is the operator the
 * recursion transports by in a step, and the integral of the sources over the step, which the
 * local integral adds; within the neighbor integral of a cell that may be curved
 * (CurvedParameters), what the faces of the cell lift, until the inverse of its mass matrix is
 * applied to it.
 */
namespace seissol::LTS {

struct TransportScratch : public initializer::VariantScratchpad<Real> {};
struct SourceIntegralScratch : public initializer::VariantScratchpad<Real> {};
struct CurvedUpdateScratch : public initializer::VariantScratchpad<Real> {};

} // namespace seissol::LTS

namespace seissol::kernels::solver::nonlinearck {

inline void addStorage(LTS::Storage& storage) {
  if constexpr (isDeviceOn()) {
    storage.add<LTS::TransportScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
    storage.add<LTS::SourceIntegralScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
    storage.add<LTS::CurvedUpdateScratch>(
        initializer::LayerMask(), Alignment, initializer::AllocationMode::DeviceOnly);
  }
}

template <typename Cfg>
void setScratchpadSizes(LTS::Layer& layer) {
  layer.setEntrySize<LTS::TransportScratch>(
      layer.size() * kernels::familySize<tensor::transport<Cfg>>() * sizeof(Real<Cfg>));
  layer.setEntrySize<LTS::SourceIntegralScratch>(
      layer.size() * kernels::size<tensor::sourceI<Cfg>>() * sizeof(Real<Cfg>));
  layer.setEntrySize<LTS::CurvedUpdateScratch>(
      layer.size() * kernels::size<tensor::curvedUpdate<Cfg>>() * sizeof(Real<Cfg>));
}

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_STORAGE_H_
