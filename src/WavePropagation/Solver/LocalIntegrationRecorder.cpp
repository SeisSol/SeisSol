// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LocalIntegrationRecorder.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/Condition.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "SolverRecording.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/LocalBoundary.h"
#include "WavePropagation/Solver/SolverBatches.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  recordTimeAndVolumeIntegrals();
  // the boundary conditions that the local integral computes, where the solver has them
  if constexpr (kernels::HasLocalBoundary<Cfg>) {
    kernels::LocalBoundary<Cfg>::recordBatches(
        layer, dQPtrs_, idofsPtrs_, fluxTargets_, g_, hostFaces_, deviceFaces_);
  }
  recordFaceTraces();
  recordDisplacements();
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
      // layer: what the cell leaves on its faces, it writes from there (recordFaceTraces)
      idofsPtrs_[cell] = integratedDofsScratch + cell * kernels::SolverOf<Cfg>::IntegralsSize;
      dQPtrs_[cell] = derivativesScratch + cell * kernels::SolverOf<Cfg>::DerivativesSize;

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

    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    checkKey(key);

    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals, integralsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs_);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, dQPtrs_);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargets_);

    solverBatch.setTo((*currentTable_)[key]);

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
void LocalIntegrationRecorder<Cfg>::recordFaceTraces() {
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  auto* faceBuffers = currentLayer_->var<LTS::FaceBuffersDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();

  const auto size = currentLayer_->size();
  // the four faces of every cell, face after face: the kernel that writes the traces of the four
  // at once reads them so (kernels::writeFaceTracesBatched); where the kernels of the faces take
  // one face (kernels::FusesFaces), a batch per face reads the traces of that face
  std::vector<real*> tracePtrs(Cell::NumFaces * size);
  // by the face, the cells that write the traces of their time derivatives there
  using PerFace = std::array<std::vector<real*>, Cell::NumFaces>;
  PerFace derivativesPtrs{};
  PerFace faceDerivativesPtrs{};
  // a trace accumulated over the steps of a neighbor that takes fewer
  std::vector<real*> accumulatedTracePtrs;
  std::vector<real*> accumulatedBufferPtrs;
  // a trace for a neighbor at the same step on another rank, copied into the buffer of the face
  // that crosses there (see initializer::allocateTransferInfo)
  std::vector<real*> crossingTracePtrs;
  std::vector<real*> crossingBufferPtrs;

  for (std::size_t cell = 0; cell < size; ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      // the four traces of a cell lie one after the other (see initializer::allocateTransferInfo),
      // which a kernel that writes them as one block relies on
      assert(faceTraces[cell][face] ==
             faceTraces[cell][0] + face * kernels::SolverOf<Cfg>::FaceTraceSize);
      tracePtrs[face * size + cell] = faceTraces[cell][face];

      const auto type = cellInformation[cell].ltsSetup.faceBuffer(face);
      if (type == BufferType::Derivatives) {
        derivativesPtrs[face].push_back(dQPtrs_[cell]);
        faceDerivativesPtrs[face].push_back(faceBuffers[cell][face]);
      } else if (type == BufferType::AccumulatedIntegrals) {
        accumulatedTracePtrs.push_back(faceTraces[cell][face]);
        accumulatedBufferPtrs.push_back(faceBuffers[cell][face]);
      } else if (type == BufferType::StepIntegrals &&
                 faceBuffers[cell][face] != faceTraces[cell][face]) {
        crossingTracePtrs.push_back(faceTraces[cell][face]);
        crossingBufferPtrs.push_back(faceBuffers[cell][face]);
      }
    }
  }

  if (size > 0) {
    if constexpr (kernels::FusesFaces<Cfg>) {
      const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::None);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs_);
      (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, tracePtrs);
    } else {
      // every cell of the layer, once per face (kernels::internal::runFaceBatches)
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::None, face);
        checkKey(key);
        const auto first = tracePtrs.begin() + static_cast<std::ptrdiff_t>(face * size);
        std::vector<real*> faceTracePtrs(first, first + static_cast<std::ptrdiff_t>(size));
        (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs_);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, faceTracePtrs);
      }
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (!faceDerivativesPtrs[face].empty()) {
      const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::WithDerivatives, face);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, derivativesPtrs[face]);
      (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, faceDerivativesPtrs[face]);
    }
  }

  if (!accumulatedBufferPtrs.empty()) {
    const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::WithLtsBuffers);
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, accumulatedTracePtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, accumulatedBufferPtrs);
  }

  if (!crossingBufferPtrs.empty()) {
    const ConditionalKey key(*KernelNames::FaceTrace, *ComputationKind::WithGtsBuffers);
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, crossingTracePtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, crossingBufferPtrs);
  }
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordDisplacements() {
  if (deviceFaces_.displacements == nullptr) {
    // no faces of the surface (see SurfaceLTS)
    return;
  }
  const auto* surfaceSlots = currentLayer_->var<LTS::SurfaceSlots>();
  std::array<std::vector<real*>, Cell::NumFaces> iVelocitiesPtrs{{}};
  std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto dataHost = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Host);

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto isRequired = surfaceSlots[cell][face] != LTS::NoSurfaceSlot;
      const auto notFreeSurfaceGravity =
          dataHost.template get<LTS::CellInformation>().faceTypes[face] !=
          FaceType::FreeSurfaceGravity;

      if (isRequired && notFreeSurfaceGravity) {
        auto iview = init::I<Cfg>::view::create(idofsPtrs_[cell]);
        // gpu_addVelocity reads the three integrated velocities as consecutive columns of I,
        // starting at this pointer. Where they start depends on the equation (column 6 for the
        // elastic ones, column 1 for the acoustic ones); a wrong column reads other quantities or,
        // past the last one, the integrals of other cells, without any error at runtime.
        static_assert(model::MaterialOf<Cfg>::VelocityOffset + Cell::Dim <=
                      tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg> + 1]);
        iVelocitiesPtrs[face].push_back(
            &multisim::multisimWrap<Cfg>(iview, 0, 0, model::MaterialOf<Cfg>::VelocityOffset));
        displacementsPtrs[face].push_back(deviceFaces_.displacements[surfaceSlots[cell][face]]);
      }
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (!displacementsPtrs[face].empty()) {
      const ConditionalKey key(*KernelNames::FaceDisplacements, *ComputationKind::None, face);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Ivelocities, iVelocitiesPtrs[face]);
      (*currentTable_)[key].set(inner_keys::Wp::Id::FaceDisplacement, displacementsPtrs[face]);
    }
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class seissol::recording::LocalIntegrationRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
