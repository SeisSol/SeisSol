// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LocalIntegrationRecorder.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "SolverRecording.h"
#include "WavePropagation/Solver/FaceOutputs.h"
#include "WavePropagation/Solver/LocalBoundary.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverBatches.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <cassert>
#include <cstddef>
#include <numeric>
#include <vector>

using namespace seissol::initializer;
using namespace seissol::recording;

namespace {

/// see derivativeKeepingThreshold()
std::vector<std::size_t>& keepingThresholds() {
  static std::vector<std::size_t> thresholds(seissol::builtConfigCount(), NeverKeepDerivatives);
  return thresholds;
}

} // namespace

std::size_t seissol::recording::derivativeKeepingThreshold(seissol::ConfigId config) {
  return keepingThresholds().at(config);
}

void seissol::recording::setDerivativeKeepingThreshold(seissol::ConfigId config,
                                                       std::size_t cells) {
  keepingThresholds().at(config) = cells;
}

template <typename Cfg>
PredictorCells seissol::recording::predictorCells(LTS::Layer& layer) {
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  PredictorCells cells;
  for (unsigned cell = 0; cell < layer.size(); ++cell) {
    (needsDerivatives(cellInformation[cell]) ? cells.writing : cells.keeping).push_back(cell);
  }
  const auto threshold = derivativeKeepingThreshold(seissol::configIdOf<Cfg>());
  const bool worthIt = threshold != NeverKeepDerivatives &&
                       (cells.writing.empty() || cells.keeping.size() >= threshold);
  if (!kernels::Spacetime<Cfg>::KeepsDerivativesOnDevice || !worthIt) {
    cells.writing.resize(layer.size());
    std::iota(cells.writing.begin(), cells.writing.end(), 0U);
    cells.keeping.clear();
  }
  return cells;
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  recordTimeAndVolumeIntegrals();
  // the boundary conditions that the local integral computes
  kernels::LocalBoundary<Cfg>::recordBatches(
      layer, dQPtrs_, idofsPtrs_, fluxTargets_, g_, hostFaces_, deviceFaces_);
  recordFaceOutputs();
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordTimeAndVolumeIntegrals() {
  real* integratedDofsScratch = static_cast<real*>(
      currentLayer_->var<LTS::IntegratedDofsScratch>(Cfg(), AllocationPlace::Device));
  real* derivativesScratch = static_cast<real*>(
      currentLayer_->var<LTS::DerivativesScratch>(Cfg(), AllocationPlace::Device));

  const auto size = currentLayer_->size();
  idofsPtrs_.assign(size, nullptr);
  dQPtrs_.assign(size, nullptr);
  fluxTargets_.assign(size, nullptr);
  if (size > 0) {
    std::vector<real*> dofsPtrs(size, nullptr);
    std::vector<real*> integralsPtrs(size, nullptr);
    std::vector<real*> localPtrs(size, nullptr);
    // what the solver of the configuration takes beyond that
    typename SolverBatchesOf<Cfg>::Time solverBatch;
    // the weight-adjusted cells: their flux buffers, the field the weight comes back to, and the
    // material at their samples
    std::vector<real*> fluxBufferPtrs;
    std::vector<real*> weightTargetPtrs;
    std::vector<real*> weightLocalPtrs;

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);

      // dofs
      dofsPtrs[cell] = static_cast<real*>(data.template get<LTS::Dofs>());
      integralsPtrs[cell] = static_cast<real*>(data.template get<LTS::Integrals>());

      // the time integral and the time derivatives of a cell stay in the scratch memory of the
      // layer: what the cell leaves on its faces, it writes from there (recordFaceOutputs)
      idofsPtrs_[cell] = integratedDofsScratch + cell * kernels::SolverOf<Cfg>::IntegralsSize;

      // stars
      localPtrs[cell] = reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>());
      solverBatch.add(*currentLayer_, cell);

      fluxTargets_[cell] = fluxTargetOf<Cfg>(*currentLayer_, cell);
      if (fluxTargets_[cell] != liftedFieldOf<Cfg>(*currentLayer_, cell)) {
        fluxBufferPtrs.push_back(fluxTargets_[cell]);
        weightTargetPtrs.push_back(liftedFieldOf<Cfg>(*currentLayer_, cell));
        weightLocalPtrs.push_back(localPtrs[cell]);
      }
    }

    // only the derivatives that the predictor writes out take memory
    const auto cells = predictorCells<Cfg>(*currentLayer_);
    std::vector<real*> derivativesPtrs;
    derivativesPtrs.reserve(cells.writing.size());
    for (const auto cell : cells.writing) {
      dQPtrs_[cell] =
          derivativesScratch + derivativesPtrs.size() * kernels::SolverOf<Cfg>::DerivativesSize;
      derivativesPtrs.push_back(dQPtrs_[cell]);
    }

    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    checkKey(key);

    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals, integralsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs_);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargets_);

    solverBatch.setTo((*currentTable_)[key]);

    if constexpr (kernels::Spacetime<Cfg>::KeepsDerivativesOnDevice) {
      const auto recordCells = [&](ComputationKind kind, const std::vector<unsigned>& numbers) {
        if (!numbers.empty()) {
          const ConditionalKey cellsKey(*KernelNames::Time, *kind);
          checkKey(cellsKey);
          (*currentTable_)[cellsKey].set(inner_keys::Indices::Id::Cells, numbers);
        }
      };
      recordCells(ComputationKind::WithDerivatives, cells.writing);
      recordCells(ComputationKind::WithoutDerivatives, cells.keeping);
      if (!derivativesPtrs.empty()) {
        const ConditionalKey writingKey(*KernelNames::Time, *ComputationKind::WithDerivatives);
        (*currentTable_)[writingKey].set(inner_keys::Wp::Id::Derivatives, derivativesPtrs);
      }
    } else {
      (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, derivativesPtrs);
    }

    if (!fluxBufferPtrs.empty()) {
      // the local integral clears the buffers, the neighbour integral applies the weight to them
      const ConditionalKey weightKey(*KernelNames::WeightAdjust);
      checkKey(weightKey);
      (*currentTable_)[weightKey].set(inner_keys::Wp::Id::FluxBuffer, fluxBufferPtrs);
      if constexpr (Cfg::Solver == SolverType::LinearCKAnelastic) {
        (*currentTable_)[weightKey].set(inner_keys::Wp::Id::DofsExt, weightTargetPtrs);
      } else {
        (*currentTable_)[weightKey].set(inner_keys::Wp::Id::Dofs, weightTargetPtrs);
      }
      (*currentTable_)[weightKey].set(inner_keys::Wp::Id::LocalIntegrationData, weightLocalPtrs);
    }
  }
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordFaceOutputs() {
  const auto size = currentLayer_->size();
  if (size == 0) {
    return;
  }
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  auto* faceBuffers = currentLayer_->var<LTS::FaceBuffersDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  const auto* surfaceSlots = currentLayer_->var<LTS::SurfaceSlots>();

  kernels::FaceOutputBatches<Cfg> batches(idofsPtrs_, dQPtrs_);
  for (std::size_t cell = 0; cell < size; ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      auto* trace = faceTraces[cell][face];
      // the four traces of a cell lie one after the other (see initializer::allocateTransferInfo),
      // which a kernel that writes them as one block relies on
      assert(trace == faceTraces[cell][0] + face * kernels::SolverOf<Cfg>::FaceTraceSize);

      // (no layer without faces of the surface has displacements, see SurfaceLTS; and the condition
      // with gravity moves its faces itself)
      const bool moves = deviceFaces_.displacements != nullptr &&
                         surfaceSlots[cell][face] != LTS::NoSurfaceSlot &&
                         cellInformation[cell].faceTypes[face] != FaceType::FreeSurfaceGravity;
      // (the trace for a neighbor at the same step is copied only where it crosses to another rank,
      // see initializer::allocateTransferInfo)
      batches.set(cell,
                  face,
                  trace,
                  cellInformation[cell].ltsSetup.faceBuffer(face),
                  faceBuffers[cell][face],
                  moves ? deviceFaces_.displacements[surfaceSlots[cell][face]] : nullptr);
    }
  }
  batches.record(*currentTable_, batches.merges());
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template PredictorCells seissol::recording::predictorCells<Cfg>(LTS::Layer&);                    \
  template class seissol::recording::LocalIntegrationRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
