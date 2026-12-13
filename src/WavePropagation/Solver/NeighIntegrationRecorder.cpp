// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "NeighIntegrationRecorder.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/tensor.h"
#include "SolverRecording.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverBatches.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  recordNeighborTraces();
  recordConfigBoundaryBatches();
  recordFaceCorrectors();
  recordDynamicRuptureFluxes();
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordNeighborTraces() {
  const auto* faceNeighborsDevice = currentLayer_->var<LTS::FaceNeighborsDevice>();
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  real* tracesScratch = static_cast<real*>(
      currentLayer_->var<LTS::IntegratedDofsScratch>(Cfg(), AllocationPlace::Device));
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  const auto size = currentLayer_->size();
  neighborTraces_.assign(size, {});
  coupledTraces_.assign(size, {});

  // A neighbor that writes the traces of its time derivatives on a face takes a larger time step
  // (see LtsSetup); they are evaluated over the part of it the cell takes, into the scratch memory
  // of the layer.
  std::vector<real*> derivativesPtrs;
  std::vector<real*> tracePtrs;
  std::size_t evaluated = 0;

  for (std::size_t cell = 0; cell < size; ++cell) {
    const auto& ltsSetup = cellInformation[cell].ltsSetup;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      auto* neighborBuffer = static_cast<real*>(faceNeighborsDevice[cell][face]);
      if (cellInformation[cell].faceTypes[face] != FaceType::Regular) {
        neighborTraces_[cell][face] = zeroTrace;
      } else if (!kernels::traceCompatible(configIdOf<Cfg>(),
                                           cellInformation[cell].neighborConfigIds[face])) {
        // a neighbor of another configuration, converted (see kernels::ConfigBoundary)
        assert(neighborBuffer != nullptr);
        recordConfigBoundaryFace(cell, face);
      } else if (ltsSetup.neighborBuffer(face) != BufferType::Derivatives) {
        // the neighbor wrote the trace over the time step of the cell
        neighborTraces_[cell][face] = neighborBuffer;
      } else {
        assert(!ltsSetup.neighborGTSRelation(face));
        real* trace = tracesScratch + evaluated * kernels::SolverOf<Cfg>::FaceTraceSize;
        ++evaluated;
        neighborTraces_[cell][face] = trace;
        derivativesPtrs.push_back(neighborBuffer);
        tracePtrs.push_back(trace);
      }
    }
  }

  if (!tracePtrs.empty()) {
    const ConditionalKey key(*KernelNames::NeighborFlux, *ComputationKind::WithLtsDerivatives);
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, derivativesPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTraceNeighbor, tracePtrs);
  }
}

template <typename Cfg>
void* NeighIntegrationRecorder<Cfg>::allocateConfigBoundaryScratch(std::size_t bytes) {
  auto* scratch = static_cast<std::uint8_t*>(
      currentLayer_->var<LTS::ConfigBoundaryScratch>(AllocationPlace::Device));
  void* region = scratch + configBoundaryScratchCounter_;
  configBoundaryScratchCounter_ += kernels::configboundary::alignScratch(bytes);
  return region;
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordConfigBoundaryFace(std::size_t cell, std::size_t face) {
  const auto& cellInformation = currentLayer_->var<LTS::CellInformation>()[cell];
  void* neighborBuffer = currentLayer_->var<LTS::FaceNeighborsDevice>()[cell][face];
  const auto neighborConfig = cellInformation.neighborConfigIds[face];
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  dispatchConfig(neighborConfig, [&](auto neighborCfg) {
    using NeighborCfg = decltype(neighborCfg);
    if constexpr (!std::is_same_v<NeighborCfg, Cfg> &&
                  kernels::DeviceConvertible<Cfg, NeighborCfg>) {
      // the neighbor in the canonical form, once per neighbor face
      auto found = canonicalRegistry_.find(neighborBuffer);
      if (found == canonicalRegistry_.end()) {
        auto& batches = configBoundaryBatches_.at(neighborConfig);
        void* trace = neighborBuffer;
        if (cellInformation.ltsSetup.neighborBuffer(face) == BufferType::Derivatives) {
          // the trace of the neighbor over the interval of the cell, in its configuration, first
          trace = allocateConfigBoundaryScratch(kernels::SolverOf<NeighborCfg>::FaceTraceSize *
                                                sizeof(Real<NeighborCfg>));
          batches.derivatives.push_back(neighborBuffer);
          batches.traces.push_back(trace);
        }
        static_assert(std::is_same_v<kernels::CanonicalReal<NeighborCfg>, Canonical>);
        auto* canonical = static_cast<Canonical*>(allocateConfigBoundaryScratch(
            tensor::canonicalTrace<NeighborCfg>::size() * sizeof(Canonical)));
        batches.toCanonical.push_back(trace);
        batches.canonical.push_back(canonical);
        found = canonicalRegistry_.emplace(neighborBuffer, canonical).first;
      }

      // converted into the configuration of the layer
      auto* converted = static_cast<real*>(
          allocateConfigBoundaryScratch(kernels::SolverOf<Cfg>::FaceTraceSize * sizeof(real)));
      if constexpr (kernels::FamilyConvertible<Cfg, NeighborCfg>) {
        fromCanonical_.push_back(found->second);
        converted_.push_back(converted);
        neighborTraces_[cell][face] = converted;
      } else {
        constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
        fromCoupledCanonical_.at(Family).push_back(found->second);
        coupledConverted_.at(Family).push_back(converted);
        auto* coupling = currentLayer_->var<LTS::CouplingDevice>(Cfg())[cell][face];
        assert(coupling != nullptr);
        coupling_.at(Family).push_back(coupling);
        // the corrector applies the flux of the cell alone to the converted trace, and the jump of
        // the cell's own trace against zero (see kernels::applyFaceCorrectors)
        neighborTraces_[cell][face] = zeroTrace;
        coupledTraces_[cell][face] = converted;
      }
    } else {
      logError() << "The faces between the configurations"
                 << configName(configValue(neighborConfig)) << "and"
                 << configName(configValue(configIdOf<Cfg>())) << "cannot be computed on GPUs.";
    }
  });
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordConfigBoundaryBatches() {
  for (ConfigId neighborConfig = 0; neighborConfig < configBoundaryBatches_.size();
       ++neighborConfig) {
    auto& batches = configBoundaryBatches_[neighborConfig];
    if (batches.toCanonical.empty()) {
      continue;
    }
    dispatchConfig(neighborConfig, [&](auto neighborCfg) {
      using NeighborReal = Real<decltype(neighborCfg)>;
      const auto typed = [](const std::vector<void*>& pointers) {
        std::vector<NeighborReal*> result(pointers.size());
        std::transform(pointers.begin(), pointers.end(), result.begin(), [](void* pointer) {
          return static_cast<NeighborReal*>(pointer);
        });
        return result;
      };

      if (!batches.traces.empty()) {
        const auto key = kernels::configboundary::timeKey(neighborConfig);
        checkKey(key);
        auto derivatives = typed(batches.derivatives);
        auto traces = typed(batches.traces);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, derivatives);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, traces);
      }

      const auto key = kernels::configboundary::toCanonicalKey(neighborConfig);
      checkKey(key);
      auto traces = typed(batches.toCanonical);
      (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, traces);
      (*currentTable_)[key].set(inner_keys::Wp::Id::CanonicalTrace, batches.canonical);
    });
  }

  if (!converted_.empty()) {
    const auto key = kernels::configboundary::fromCanonicalKey();
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Wp::Id::CanonicalTrace, fromCanonical_);
    (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTraceNeighbor, converted_);
  }
  for (std::size_t family = 0; family < model::FamilyCount; ++family) {
    if (!coupledConverted_[family].empty()) {
      const auto key = kernels::configboundary::fromCoupledCanonicalKey(family);
      checkKey(key);
      auto& entry = (*currentTable_)[key];
      entry.set(inner_keys::Wp::Id::CanonicalTrace, fromCoupledCanonical_[family]);
      entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, coupledConverted_[family]);
      entry.set(inner_keys::Wp::Id::Coupling, coupling_[family]);
    }
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordFaceCorrectors() {
  if constexpr (kernels::FusesFaces<Cfg>) {
    recordFusedFaceCorrectors();
  } else {
    recordFaceSideCorrectors();
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordFaceSideCorrectors() {
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();

  // The kernels of a face take one face and the side of it as a member of their family: a batch
  // per face and side (kernels::faceSideKey) of the cells on that side of that face, with their own
  // integration data and that of their neighbors, where the operands of the face are. A fault face
  // takes no corrector where the solver says so (kernels::CorrectsFaultFaces), and none of these
  // cells neighbors a cell of another configuration (see ConfigBoundary::convertible).
  constexpr std::size_t Groups = Cell::NumFaces * 2;
  std::vector<std::vector<real*>> tracePtrs(Groups);
  std::vector<std::vector<real*>> neighborTracePtrs(Groups);
  std::vector<std::vector<real*>> fluxTargetPtrs(Groups);
  std::vector<std::vector<real*>> localPtrs(Groups);
  std::vector<std::vector<real*>> neighborPtrs(Groups);

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto type = cellInformation[cell].faceTypes[face];
      if (!appliesFaceCorrector<Cfg>(type) ||
          (!kernels::CorrectsFaultFaces<Cfg> && type == FaceType::DynamicRupture)) {
        continue;
      }
      if (coupledTraces_[cell][face] != nullptr) {
        logError() << "A face of a cell of a configuration whose kernels of a face take one face "
                      "converts the trace of its neighbor, which these kernels cannot apply.";
      }
      const auto group = face * 2 + cellInformation[cell].traceSides[face];
      tracePtrs[group].push_back(faceTraces[cell][face]);
      neighborTracePtrs[group].push_back(neighborTraces_[cell][face]);
      fluxTargetPtrs[group].push_back(fluxTargetOf<Cfg>(*currentLayer_, cell));
      localPtrs[group].push_back(
          reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));
      neighborPtrs[group].push_back(
          reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>()));
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t side = 0; side < 2; ++side) {
      const auto group = face * 2 + side;
      if (tracePtrs[group].empty()) {
        continue;
      }
      const auto key =
          kernels::faceSideKey(*KernelNames::FaceCorrector, *ComputationKind::None, face, side);
      checkKey(key);
      auto& entry = (*currentTable_)[key];
      entry.set(inner_keys::Wp::Id::FaceTrace, tracePtrs[group]);
      entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, neighborTracePtrs[group]);
      entry.set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs[group]);
      entry.set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs[group]);
      entry.set(inner_keys::Wp::Id::NeighborIntegrationData, neighborPtrs[group]);
    }
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordFusedFaceCorrectors() {
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);
  real* sideOperators = currentLayer_->var<LTS::TraceSideOperators>(Cfg(), AllocationPlace::Device);
  constexpr auto SideOperatorSize = kernels::traceSideOperatorsSize<Cfg>() / 2;

  const auto size = currentLayer_->size();
  if (size == 0) {
    return;
  }

  // the four faces of every cell, face after face, each with the operator of the side the cell is
  // on there (CellLocalInformation::traceSides): the kernel that applies the correctors of the four
  // at once reads them so (kernels::applyFaceCorrectorsBatched). A face that takes no corrector
  // (appliesFaceCorrector) reads a trace of zeros on both sides, which its corrector turns into
  // nothing.
  std::vector<real*> tracePtrs(Cell::NumFaces * size);
  std::vector<real*> neighborTracePtrs(Cell::NumFaces * size);
  std::vector<real*> sidePtrs(Cell::NumFaces * size);
  // what the faces lift into, see fluxTargetOf, and where a cell keeps the operators of its faces
  std::vector<real*> fluxTargetPtrs(size);
  std::vector<real*> localPtrs(size);
  // the cells with a face towards a neighbor of another family: the same once more, with the
  // converted trace of the neighbor as the own one of that face and zeros elsewhere, against the
  // operator of the side of the neighbor (see kernels::applyFaceCorrectors)
  std::vector<std::size_t> coupledCells;

  for (std::size_t cell = 0; cell < size; ++cell) {
    auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
    fluxTargetPtrs[cell] = fluxTargetOf<Cfg>(*currentLayer_, cell);
    localPtrs[cell] = reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>());

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto index = face * size + cell;
      sidePtrs[index] = sideOperators + cellInformation[cell].traceSides[face] * SideOperatorSize;
      if (appliesFaceCorrector<Cfg>(cellInformation[cell].faceTypes[face])) {
        tracePtrs[index] = faceTraces[cell][face];
        neighborTracePtrs[index] = neighborTraces_[cell][face];
      } else {
        tracePtrs[index] = zeroTrace;
        neighborTracePtrs[index] = zeroTrace;
      }
    }
    if (std::ranges::any_of(coupledTraces_[cell],
                            [](const real* trace) { return trace != nullptr; })) {
      coupledCells.push_back(cell);
    }
  }

  const ConditionalKey key(*KernelNames::FaceCorrector, *ComputationKind::None);
  checkKey(key);
  (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, tracePtrs);
  (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTraceNeighbor, neighborTracePtrs);
  (*currentTable_)[key].set(inner_keys::Wp::Id::TraceSide, sidePtrs);
  (*currentTable_)[key].set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs);
  (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);

  if (!coupledCells.empty()) {
    const auto coupledSize = coupledCells.size();
    std::vector<real*> coupledTracePtrs(Cell::NumFaces * coupledSize);
    std::vector<real*> coupledZeroPtrs(Cell::NumFaces * coupledSize, zeroTrace);
    std::vector<real*> coupledSidePtrs(Cell::NumFaces * coupledSize);
    std::vector<real*> coupledTargetPtrs(coupledSize);
    std::vector<real*> neighborPtrs(coupledSize);
    for (std::size_t i = 0; i < coupledSize; ++i) {
      const auto cell = coupledCells[i];
      auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
      coupledTargetPtrs[i] = fluxTargetPtrs[cell];
      neighborPtrs[i] = reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>());
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const auto index = face * coupledSize + i;
        coupledTracePtrs[index] =
            coupledTraces_[cell][face] != nullptr ? coupledTraces_[cell][face] : zeroTrace;
        coupledSidePtrs[index] = sidePtrs[face * size + cell];
      }
    }
    const ConditionalKey coupledKey(KernelNames::FaceCorrector || KernelNames::ConfigBoundary);
    checkKey(coupledKey);
    auto& entry = (*currentTable_)[coupledKey];
    entry.set(inner_keys::Wp::Id::FaceTrace, coupledTracePtrs);
    entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, coupledZeroPtrs);
    entry.set(inner_keys::Wp::Id::TraceSide, coupledSidePtrs);
    entry.set(inner_keys::Wp::Id::FluxTarget, coupledTargetPtrs);
    entry.set(inner_keys::Wp::Id::NeighborIntegrationData, neighborPtrs);
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordDynamicRuptureFluxes() {
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drFluxTargets {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drDofs {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drGodunov {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drFluxSolver {};

  const auto* drMappingDevice = currentLayer_->var<LTS::DRMappingDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();

  // what the solver of the configuration takes beyond that, per face in a vector: a
  // value-initialized std::array of the batches (`{}`) makes NVHPC 24.9 fail with an internal error
  // in lower_dynamic_init, and one without an initializer is uninitialized for clang-tidy
  using SolverBatch = SolverBatchesOf<Cfg>::Flux;
  std::vector<std::array<SolverBatch, *DrFaceRelations::Count>> drSolverBatches(*FaceId::Count);

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);

    for (std::size_t face = 0; face < Cell::NumFaces; face++) {
      if (cellInformation[cell].faceTypes[face] == FaceType::DynamicRupture) {
        const std::size_t faceRelation =
            drMappingDevice[cell][face].side + 4 * drMappingDevice[cell][face].faceRelation;
        assert((*DrFaceRelations::Count) > faceRelation &&
               "incorrect face relation count in dyn. rupture has been detected");
        assert(drMappingDevice[cell][face].side == static_cast<std::int8_t>(face) &&
               "the batched neighbor integral only visits the side of the face itself");
        drDofs[face][faceRelation].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
        drFluxTargets[face][faceRelation].push_back(fluxTargetOf<Cfg>(*currentLayer_, cell));
        drGodunov[face][faceRelation].push_back(drMappingDevice[cell][face].godunov);
        drFluxSolver[face][faceRelation].push_back(drMappingDevice[cell][face].fluxSolver);
        drSolverBatches[face][faceRelation].add(*currentLayer_, cell);
      }
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t faceRelation = 0; faceRelation < (*DrFaceRelations::Count); ++faceRelation) {
      if (!drDofs[face][faceRelation].empty()) {
        const ConditionalKey key(
            *KernelNames::NeighborFlux, *FaceKinds::DynamicRupture, face, faceRelation);
        checkKey(key);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, drDofs[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FluxTarget,
                                  drFluxTargets[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Godunov, drGodunov[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FluxSolver, drFluxSolver[face][faceRelation]);
        drSolverBatches[face][faceRelation].setTo((*currentTable_)[key]);
      }
    }
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class seissol::recording::NeighIntegrationRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
