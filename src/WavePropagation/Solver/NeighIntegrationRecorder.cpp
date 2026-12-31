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
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/tensor.h"
#include "SolverRecording.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/IntegralExchange.h"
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
std::size_t seissol::recording::evaluatedTracesStart(std::size_t integrals,
                                                     const CorrectionForm& form) {
  // Whatever the cells of the layer turn out to do: the scratch memory gets its size before their
  // matrices are there.
  const bool keepsIntegrals = (kernels::Spacetime<Cfg>::JoinsStepsOnDevice && form.joinsSteps) ||
                              leastIntegralReaders<Cfg>(form) != NeverReadIntegrals;
  return keepsIntegrals ? integrals * kernels::SolverOf<Cfg>::IntegralsSize : 0;
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  recordNeighborTraces();
  recordConfigBoundaryBatches();
  recordFaceCorrectors();
  if (!FaultHandsTraction<Cfg>) {
    recordDynamicRuptureFluxes();
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordNeighborTraces() {
  const auto* faceNeighborsDevice = currentLayer_->var<LTS::FaceNeighborsDevice>();
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  const auto* drMappingDevice = currentLayer_->var<LTS::DRMappingDevice>(Cfg());
  const auto* boundarySlots = currentLayer_->var<LTS::BoundarySlots>();
  real* tracesScratch =
      static_cast<real*>(
          currentLayer_->var<LTS::IntegratedDofsScratch>(Cfg(), AllocationPlace::Device)) +
      evaluatedTracesStart<Cfg>(
          integrals_.ofLayer(currentLayer_->id()).count(currentLayer_->size()), form_);
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  const auto size = currentLayer_->size();
  substeps_ = 1;
  for (std::size_t cell = 0; cell < size; ++cell) {
    substeps_ = std::max<std::size_t>(substeps_, cellInformation[cell].ltsSetup.neighborSubsteps());
  }
  neighborTraces_.assign(size, {});
  neighborTraceSteps_.assign(size, {});
  coupledTraces_.assign(size, {});
  coupledFamilies_.assign(size, {});

  // A neighbor that writes the traces of its time derivatives on a face takes a much larger time
  // step (see LtsSetup); they are evaluated over the part of it the cell takes, into the scratch
  // memory of the layer.
  std::vector<real*> derivativesPtrs;
  std::vector<real*> tracePtrs;
  std::size_t evaluated = 0;

  for (std::size_t cell = 0; cell < size; ++cell) {
    const auto& ltsSetup = cellInformation[cell].ltsSetup;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      auto* neighborBuffer = static_cast<real*>(faceNeighborsDevice[cell][face]);
      if (FaultHandsTraction<Cfg> &&
          cellInformation[cell].faceTypes[face] == FaceType::DynamicRupture) {
        neighborTraces_[cell][face] = drMappingDevice[cell][face].tractionTrace;
      } else if (SurfaceHandsPressure<Cfg> &&
                 cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
        neighborTraces_[cell][face] = deviceFaces_.gravity[boundarySlots[cell][face]].pressureTrace;
      } else if (cellInformation[cell].faceTypes[face] != FaceType::Regular) {
        neighborTraces_[cell][face] = zeroTrace;
      } else if (!kernels::traceCompatible(configIdOf<Cfg>(),
                                           cellInformation[cell].neighborConfigIds[face])) {
        // a neighbor of another configuration, converted (see kernels::ConfigBoundary)
        assert(neighborBuffer != nullptr);
        recordConfigBoundaryFace(cell, face);
      } else if (ltsSetup.neighborBuffer(face) != BufferType::Derivatives) {
        // the neighbor wrote the trace over the time step of the cell, or over each of several
        neighborTraces_[cell][face] = neighborBuffer;
        if (ltsSetup.neighborBuffer(face) == BufferType::SubstepIntegrals) {
          neighborTraceSteps_[cell][face] = kernels::SolverOf<Cfg>::FaceTraceSize;
        }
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
        batches.toCanonical.resize(substeps_);
        for (std::size_t substep = 0; substep < substeps_; ++substep) {
          batches.toCanonical[substep].push_back(
              static_cast<Real<NeighborCfg>*>(trace) +
              cellInformation.ltsSetup.neighborTraceIndex(face, substep) *
                  kernels::SolverOf<NeighborCfg>::FaceTraceSize);
        }
        batches.canonical.push_back(canonical);
        found = canonicalRegistry_.emplace(neighborBuffer, canonical).first;
      }

      // converted into the configuration of the layer, or for a companion into what the corrector
      // of the face reads
      constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
      auto* converted = static_cast<real*>(
          allocateConfigBoundaryScratch(kernels::neighborTraceSize<Cfg>() * sizeof(real)));
      if constexpr (kernels::FamilyConvertible<Cfg, NeighborCfg>) {
        fromCanonical_.push_back(found->second);
        converted_.push_back(converted);
      } else {
        fromCoupledCanonical_.at(Family).push_back(found->second);
        coupledConverted_.at(Family).push_back(converted);
        if constexpr (!kernels::CoupledCorrectors<Cfg>) {
          auto* coupling = currentLayer_->var<LTS::CouplingDevice>(Cfg())[cell][face];
          assert(coupling != nullptr);
          coupling_.at(Family).push_back(coupling);
        }
      }
      if constexpr (!kernels::TakesCorrector<Cfg, NeighborCfg>) {
        // read as the trace of a neighbor of the configuration of the layer
        neighborTraces_[cell][face] = converted;
      } else {
        // the face has a corrector of its own (kernels::CoupledCorrector)
        neighborTraces_[cell][face] =
            currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);
        coupledTraces_[cell][face] = converted;
        coupledFamilies_[cell][face] = Family;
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
        const auto derivatives = typed(batches.derivatives);
        const auto traces = typed(batches.traces);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceBuffer, derivatives);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceTrace, traces);
      }

      const auto key = kernels::configboundary::toCanonicalKey(neighborConfig);
      checkKey(key);
      std::vector<NeighborReal*> traces;
      for (const auto& ofSubstep : batches.toCanonical) {
        const auto pointers = typed(ofSubstep);
        traces.insert(traces.end(), pointers.begin(), pointers.end());
      }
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
      if constexpr (!kernels::CoupledCorrectors<Cfg>) {
        entry.set(inner_keys::Wp::Id::Coupling, coupling_[family]);
      }
    }
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordFaceCorrectors() {
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  const auto size = currentLayer_->size();
  if (size == 0) {
    return;
  }

  // what the faces lift into, see fluxTargetOf, and where a cell keeps the operators of its faces
  std::vector<real*> fluxTargetPtrs(size);
  std::vector<real*> localPtrs(size);
  // The cells whose correctors take the flux from the numbers of the waves at their faces, and
  // those that take it from matrices (FactoredFlux). That is up to the cell, whatever the others of
  // the layer have: so its result does not depend on the partition.
  std::vector<unsigned> cellsWithNumbers;
  std::vector<unsigned> cellsWithMatrices;
  // and those that need no traces, as they read the time integrals of their neighbors
  std::vector<unsigned> cellsWithIntegrals;
  const auto& readers = integrals_.ofLayer(currentLayer_->id()).readers;

  for (std::size_t cell = 0; cell < size; ++cell) {
    fluxTargetPtrs[cell] = fluxTargetOf<Cfg>(*currentLayer_, cell);
    localPtrs[cell] =
        reinterpret_cast<real*>(&currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device)
                                     .template get<LTS::LocalIntegration>());
    const auto position = static_cast<unsigned>(cell);
    if (!readers.empty() && readers[cell]) {
      cellsWithIntegrals.push_back(position);
    } else if (FactoredFlux<Cfg> && cellInformation[cell].factoredFlux) {
      cellsWithNumbers.push_back(position);
    } else {
      cellsWithMatrices.push_back(position);
    }
  }

  const auto recordCells = [&](const ConditionalKey& key, const std::vector<unsigned>& cells) {
    if (cells.empty()) {
      return;
    }
    // the four faces of every cell, face after face: the kernel that applies the correctors of the
    // four at once reads them so (kernels::applyFaceCorrectorsBatched). A face that takes no
    // corrector (appliesFaceCorrector), or one of its own (kernels::CoupledCorrector), reads a
    // trace of zeros on both sides, which its corrector turns into nothing.
    const auto count = cells.size();
    std::vector<real*> tracePtrs(Cell::NumFaces * count, zeroTrace);
    // (for each of the steps `substeps_`, one after the other)
    std::vector<real*> neighborTracePtrs(substeps_ * Cell::NumFaces * count, zeroTrace);
    for (std::size_t i = 0; i < count; ++i) {
      const auto cell = cells[i];
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (!appliesFaceCorrector<Cfg>(cellInformation[cell].faceTypes[face]) ||
            (NodalMaterial<Cfg> && coupledTraces_[cell][face] != nullptr)) {
          continue;
        }
        const auto index = face * count + i;
        tracePtrs[index] = faceTraces[cell][face];
        for (std::size_t substep = 0; substep < substeps_; ++substep) {
          neighborTracePtrs[substep * Cell::NumFaces * count + index] =
              neighborTraces_[cell][face] + substep * neighborTraceSteps_[cell][face];
        }
      }
    }
    checkKey(key);
    auto& entry = (*currentTable_)[key];
    entry.set(inner_keys::Wp::Id::FaceTrace, tracePtrs);
    entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, neighborTracePtrs);
    if constexpr (FactoredFlux<Cfg> || kernels::Spacetime<Cfg>::JoinsStepsOnDevice ||
                  kernels::ReadsNeighborIntegrals<Cfg>) {
      // the kernel takes the numbers of its cells, as others of the layer may take another kernel
      // (see also JoinedStep), and finds what they hold themselves by these numbers
      entry.set(inner_keys::Indices::Id::Cells, cells);
    }
    entry.set(inner_keys::Wp::Id::FluxTarget, fluxTargetPtrs);
    entry.set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
  };
  recordCells(ConditionalKey(*KernelNames::FaceCorrector, *ComputationKind::None),
              cellsWithMatrices);
  if constexpr (FactoredFlux<Cfg>) {
    recordCells(ConditionalKey(KernelNames::FaceCorrector || KernelNames::FluxNumbers),
                cellsWithNumbers);
  }
  if (!cellsWithIntegrals.empty()) {
    recordIntegralCorrectors(cellsWithIntegrals, fluxTargetPtrs, localPtrs);
  }

  if constexpr (NodalMaterial<Cfg>) {
    recordCoupledCorrectors(fluxTargetPtrs);
  }
  if constexpr (OwnTraceFluxes<Cfg>) {
    recordOwnTraceCorrectors(fluxTargetPtrs);
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordOwnTraceCorrectors(
    const std::vector<real*>& fluxTargets) {
  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  real* zeroTrace = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  std::vector<std::size_t> cells;
  for (std::size_t cell = 0; cell < currentLayer_->size(); ++cell) {
    if (cellInformation[cell].ownTraceFluxes != 0) {
      cells.push_back(cell);
    }
  }
  if (cells.empty()) {
    return;
  }

  std::vector<real*> tracePtrs(Cell::NumFaces * cells.size(), zeroTrace);
  const std::vector<real*> neighborTracePtrs(Cell::NumFaces * cells.size(), zeroTrace);
  std::vector<real*> targetPtrs(cells.size());
  std::vector<real*> neighborPtrs(cells.size());
  for (std::size_t i = 0; i < cells.size(); ++i) {
    const auto cell = cells[i];
    auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);
    targetPtrs[i] = fluxTargets[cell];
    neighborPtrs[i] = reinterpret_cast<real*>(&data.template get<LTS::NeighboringIntegration>());
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation[cell].hasOwnTraceFlux(face)) {
        tracePtrs[face * cells.size() + i] = faceTraces[cell][face];
      }
    }
  }

  const ConditionalKey key(KernelNames::FaceCorrector || KernelNames::OwnTrace);
  checkKey(key);
  auto& entry = (*currentTable_)[key];
  entry.set(inner_keys::Wp::Id::FaceTrace, tracePtrs);
  entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, neighborTracePtrs);
  entry.set(inner_keys::Wp::Id::FluxTarget, targetPtrs);
  entry.set(inner_keys::Wp::Id::NeighborIntegrationData, neighborPtrs);
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordIntegralCorrectors(
    const std::vector<unsigned>& cells,
    const std::vector<real*>& fluxTargets,
    const std::vector<real*>& localIntegration) {
  const auto* cellInformation = currentLayer_->var<LTS::CellInformation>();
  const auto* secondaryInformation = currentLayer_->var<LTS::SecondaryInformation>();
  // (a face without a neighbor reads zeros, on whichever side)
  real* zeros = currentLayer_->var<LTS::ZeroFaceTrace>(Cfg(), AllocationPlace::Device);

  // of every cell of the layer, as the kernel finds them by the number of the cell
  const auto size = currentLayer_->size();
  std::vector<real*> integralPtrs(size);
  std::vector<int> sides(size * Cell::NumFaces);
  for (std::size_t cell = 0; cell < size; ++cell) {
    integralPtrs[cell] = integrals_.integralOf<Cfg>(StoragePosition(currentLayer_->id(), cell, 0),
                                                    BufferType::StepIntegrals);
  }
  // for each of the steps `substeps_`, one after the other, as for the traces
  const auto count = cells.size();
  std::vector<real*> neighborPtrs(substeps_ * Cell::NumFaces * count, zeros);
  for (std::size_t i = 0; i < count; ++i) {
    const auto cell = cells[i];
    const auto& information = cellInformation[cell];
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (information.faceTypes[face] != FaceType::Regular) {
        continue;
      }
      sides[cell * Cell::NumFaces + face] = information.faceRelations[face][0];
      auto* integral = integrals_.integralOf<Cfg>(secondaryInformation[cell].faceNeighbors[face],
                                                  information.ltsSetup.neighborBuffer(face));
      for (std::size_t substep = 0; substep < substeps_; ++substep) {
        neighborPtrs[(substep * Cell::NumFaces + face) * count + i] =
            integral + information.ltsSetup.neighborTraceIndex(face, substep) *
                           kernels::SolverOf<Cfg>::IntegralsSize;
      }
    }
  }

  const ConditionalKey key(KernelNames::FaceCorrector || KernelNames::NeighborIntegrals);
  checkKey(key);
  auto& entry = (*currentTable_)[key];
  entry.set(inner_keys::Indices::Id::Cells, cells);
  entry.set(inner_keys::Indices::Id::NeighborSides, sides);
  entry.set(inner_keys::Wp::Id::Idofs, integralPtrs);
  entry.set(inner_keys::Wp::Id::NeighborIdofs, neighborPtrs);
  entry.set(inner_keys::Wp::Id::FluxTarget, fluxTargets);
  entry.set(inner_keys::Wp::Id::LocalIntegrationData, localIntegration);
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordCoupledCorrectors(const std::vector<real*>& fluxTargets) {
  struct Batch {
    std::vector<real*> traces;
    std::vector<real*> neighborTraces;
    std::vector<real*> targets;
    std::vector<real*> coupling;
  };
  std::vector<std::array<Batch, model::FamilyCount>> batches(Cell::NumFaces);

  auto* faceTraces = currentLayer_->var<LTS::FaceTracesDevice>(Cfg());
  const auto* coupling = currentLayer_->var<LTS::CouplingDevice>(Cfg());
  for (std::size_t cell = 0; cell < currentLayer_->size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (coupledTraces_[cell][face] == nullptr) {
        continue;
      }
      assert(coupling[cell][face] != nullptr);
      auto& batch = batches[face].at(coupledFamilies_[cell][face]);
      batch.traces.push_back(faceTraces[cell][face]);
      batch.neighborTraces.push_back(coupledTraces_[cell][face]);
      batch.targets.push_back(fluxTargets[cell]);
      batch.coupling.push_back(coupling[cell][face]);
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t family = 0; family < model::FamilyCount; ++family) {
      const auto& batch = batches[face][family];
      if (batch.traces.empty()) {
        continue;
      }
      const auto key = kernels::configboundary::correctorKey(face, family);
      checkKey(key);
      auto& entry = (*currentTable_)[key];
      entry.set(inner_keys::Wp::Id::FaceTrace, batch.traces);
      entry.set(inner_keys::Wp::Id::FaceTraceNeighbor, batch.neighborTraces);
      entry.set(inner_keys::Wp::Id::FluxTarget, batch.targets);
      entry.set(inner_keys::Wp::Id::Coupling, batch.coupling);
    }
  }
}

template <typename Cfg>
void NeighIntegrationRecorder<Cfg>::recordDynamicRuptureFluxes() {
  // The faces of a cell add to the same memory. So the batches come in rounds, for the first such
  // face of all cells, the second one, and so on: those of a round have different cells, and can
  // run at the same time. Few cells have more than one face of dynamic rupture.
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
    std::size_t round = 0;

    for (std::size_t face = 0; face < Cell::NumFaces; face++) {
      if (cellInformation[cell].faceTypes[face] == FaceType::DynamicRupture) {
        const std::size_t faceRelation =
            drMappingDevice[cell][face].side + 4 * drMappingDevice[cell][face].faceRelation;
        assert((*DrFaceRelations::Count) > faceRelation &&
               "incorrect face relation count in dyn. rupture has been detected");
        assert(drMappingDevice[cell][face].side == static_cast<std::int8_t>(face) &&
               "the batched neighbor integral only visits the side of the face itself");
        drDofs[round][faceRelation].push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
        drFluxTargets[round][faceRelation].push_back(fluxTargetOf<Cfg>(*currentLayer_, cell));
        drGodunov[round][faceRelation].push_back(drMappingDevice[cell][face].godunov);
        drFluxSolver[round][faceRelation].push_back(drMappingDevice[cell][face].fluxSolver);
        drSolverBatches[round][faceRelation].add(*currentLayer_, cell);
        ++round;
      }
    }
  }

  for (std::size_t round = 0; round < Cell::NumFaces; ++round) {
    for (std::size_t faceRelation = 0; faceRelation < (*DrFaceRelations::Count); ++faceRelation) {
      if (!drDofs[round][faceRelation].empty()) {
        const ConditionalKey key(
            *KernelNames::NeighborFlux, *FaceKinds::DynamicRupture, round, faceRelation);
        checkKey(key);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, drDofs[round][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FluxTarget,
                                  drFluxTargets[round][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Godunov, drGodunov[round][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FluxSolver,
                                  drFluxSolver[round][faceRelation]);
        drSolverBatches[round][faceRelation].setTo((*currentTable_)[key]);
      }
    }
  }
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template std::size_t seissol::recording::evaluatedTracesStart<Cfg>(std::size_t,                  \
                                                                     const CorrectionForm&);       \
  template class seissol::recording::NeighIntegrationRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
