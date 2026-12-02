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
#include "WavePropagation/Solver/LocalBoundary.h"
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
  idofsAddressRegistry_.clear();

  recordTimeAndVolumeIntegrals();
  // the boundary conditions that the local integral computes
  kernels::LocalBoundary<Cfg>::recordBatches(layer, dQPtrs_, g_);
  recordLocalFluxIntegral();
  recordDisplacements();
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordTimeAndVolumeIntegrals() {
  real* integratedDofsScratch = static_cast<real*>(
      currentLayer_->var<LTS::IntegratedDofsScratch>(Cfg(), AllocationPlace::Device));
  real* derivativesScratch = static_cast<real*>(
      currentLayer_->var<LTS::DerivativesScratch>(Cfg(), AllocationPlace::Device));

  const auto size = currentLayer_->size();
  if (size > 0) {
    std::vector<real*> dofsPtrs(size, nullptr);
    std::vector<real*> integralsPtrs(size, nullptr);
    std::vector<real*> localPtrs(size, nullptr);
    std::vector<real*> idofsPtrs;
    std::vector<real*> ltsBuffers;
    std::vector<real*> idofsForLtsBuffers;
    // what the solver of the configuration takes beyond that
    typename SolverBatchesOf<Cfg>::Time solverBatch;

    idofsPtrs.reserve(size);
    dQPtrs_.resize(size);

    const auto* derivatives = currentLayer_->var<LTS::DerivativesDevice>(Cfg());
    const auto* stepIntegrals = currentLayer_->var<LTS::StepIntegralsDevice>(Cfg());
    const auto* accumulatedIntegrals = currentLayer_->var<LTS::AccumulatedIntegralsDevice>(Cfg());

    for (unsigned cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Host);

      // dofs
      dofsPtrs[cell] = static_cast<real*>(data.template get<LTS::Dofs>());
      integralsPtrs[cell] = static_cast<real*>(data.template get<LTS::Integrals>());

      // idofs
      real* nextIdofPtr = &integratedDofsScratch[integratedDofsAddressCounter_];
      const bool hasStepIntegrals =
          dataHost.template get<LTS::CellInformation>().ltsSetup.hasBuffer(
              BufferType::StepIntegrals);
      const bool hasAccumulatedIntegrals =
          dataHost.template get<LTS::CellInformation>().ltsSetup.hasBuffer(
              BufferType::AccumulatedIntegrals);

      // we always need space for the step integral right now

      real* stepPtr = nullptr;
      if (hasStepIntegrals) {
        stepPtr = stepIntegrals[cell];
      } else {
        stepPtr = nextIdofPtr;
        integratedDofsAddressCounter_ += kernels::SolverOf<Cfg>::IntegralsSize;
      }

      idofsPtrs.push_back(stepPtr);
      idofsAddressRegistry_[cell] = stepPtr;

      if (hasAccumulatedIntegrals) {
        ltsBuffers.push_back(accumulatedIntegrals[cell]);
        idofsForLtsBuffers.push_back(stepPtr);
      }

      // derivatives
      const bool isDerivativesProvided =
          dataHost.template get<LTS::CellInformation>().ltsSetup.hasBuffer(BufferType::Derivatives);
      if (isDerivativesProvided) {
        dQPtrs_[cell] = derivatives[cell];

      } else {
        dQPtrs_[cell] = &derivativesScratch[derivativesAddressCounter_];
        derivativesAddressCounter_ += seissol::kernels::SolverOf<Cfg>::DerivativesSize;
      }

      // stars
      localPtrs[cell] = reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>());
      solverBatch.add(*currentLayer_, cell);
    }
    // just to be sure that we took all branches while filling in idofsPtrs vector
    assert(dofsPtrs.size() == idofsPtrs.size());

    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    checkKey(key);

    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals, integralsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, dQPtrs_);

    if (!idofsForLtsBuffers.empty()) {
      const ConditionalKey key(*KernelNames::Time, *ComputationKind::WithLtsBuffers);

      (*currentTable_)[key].set(inner_keys::Wp::Id::Buffers, ltsBuffers);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsForLtsBuffers);
    }

    solverBatch.setTo((*currentTable_)[key]);
  }
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordLocalFluxIntegral() {
  const auto size = currentLayer_->size();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    std::vector<real*> idofsPtrs;
    std::vector<real*> dofsPtrs;
    std::vector<real*> localPtrs;

    typename SolverBatchesOf<Cfg>::Flux solverBatch;

    idofsPtrs.reserve(size);
    dofsPtrs.reserve(size);
    localPtrs.reserve(size);

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Host);

      // no element local contribution in the case of dynamic rupture boundary conditions
      if (dataHost.template get<LTS::CellInformation>().faceTypes[face] !=
          FaceType::DynamicRupture) {
        idofsPtrs.push_back(idofsAddressRegistry_[cell]);
        dofsPtrs.push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
        localPtrs.push_back(reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));
        solverBatch.add(*currentLayer_, cell);
      }
    }

    // NOTE: we can check any container, but we must check that a set is not empty!
    if (!dofsPtrs.empty()) {
      const ConditionalKey key(*KernelNames::LocalFlux, !FaceKinds::DynamicRupture, face);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
      solverBatch.setTo((*currentTable_)[key]);
    }
  }
}

template <typename Cfg>
void LocalIntegrationRecorder<Cfg>::recordDisplacements() {
  auto* faceDisplacements = currentLayer_->var<LTS::FaceDisplacementsDevice>(Cfg());
  std::array<std::vector<real*>, Cell::NumFaces> iVelocitiesPtrs{{}};
  std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto dataHost = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Host);

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto isRequired = faceDisplacements[cell][face] != nullptr;
      const auto notFreeSurfaceGravity =
          dataHost.template get<LTS::CellInformation>().faceTypes[face] !=
          FaceType::FreeSurfaceGravity;

      if (isRequired && notFreeSurfaceGravity) {
        auto iview = init::I<Cfg>::view::create(idofsAddressRegistry_[cell]);
        // gpu_addVelocity reads the three integrated velocities as consecutive columns of I,
        // starting at this pointer. Where they start depends on the equation (column 6 for the
        // elastic ones, column 1 for the acoustic ones); a wrong column reads other quantities or,
        // past the last one, the integrals of other cells, without any error at runtime.
        static_assert(model::MaterialOf<Cfg>::VelocityOffset + Cell::Dim <=
                      tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg> + 1]);
        iVelocitiesPtrs[face].push_back(
            &multisim::multisimWrap<Cfg>(iview, 0, 0, model::MaterialOf<Cfg>::VelocityOffset));
        displacementsPtrs[face].push_back(faceDisplacements[cell][face]);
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
