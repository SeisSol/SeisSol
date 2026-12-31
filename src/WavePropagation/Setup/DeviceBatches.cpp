// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DeviceBatches.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/IntegralExchange.h"
#include "WavePropagation/Solver/LocalIntegrationRecorder.h"
#include "WavePropagation/Solver/NeighIntegrationRecorder.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cstddef>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// Sets the sizes of the scratchpads of a layer of cells of the configuration `Cfg`: the time
/// integral of every cell, with what `integrals` has beside these, and the time derivatives of the
/// cells that need them, from which they write their traces (see LocalIntegrationRecorder); and in
/// the memory of the integrals, once the traces are written, or behind them, the traces of the
/// neighbors that take a larger time step over the interval of each cell (see
/// recording::evaluatedTracesStart).
template <typename Cfg>
void sizeScratchpads(LTS::Layer& layer,
                     const recording::CorrectionForm& correction,
                     const recording::IntegralExchange& integrals) {
  using real = Real<Cfg>;
  constexpr size_t NodalDisplacementsSize = tensor::averageNormalDisplacement<Cfg>::size();

  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* faceNeighbors = layer.var<LTS::FaceNeighborsDevice>();

  std::size_t evaluatedNeighborTraces{0};
  std::size_t nodalDisplacementsCounter{0};
  std::size_t analyticCounter = 0;
  // at most, as each face counts here, but a neighbor only once in the recorder
  std::size_t configBoundaryBytes = 0;

  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto* neighborBuffer = static_cast<const real*>(faceNeighbors[cell][face]);
      const auto neighborConfig = cellInformation[cell].neighborConfigIds[face];
      const bool regular =
          cellInformation[cell].faceTypes[face] == FaceType::Regular && neighborBuffer != nullptr;

      if (regular && !kernels::traceCompatible(configIdOf<Cfg>(), neighborConfig)) {
        // its trace goes into the scratch of the faces between configurations
        configBoundaryBytes += kernels::ConfigBoundary<Cfg>::scratchBytes(neighborConfig);
      } else if (regular &&
                 cellInformation[cell].ltsSetup.neighborBuffer(face) == BufferType::Derivatives) {
        ++evaluatedNeighborTraces;
      }

      if (cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
        ++nodalDisplacementsCounter;
      }

      if (cellInformation[cell].faceTypes[face] == FaceType::Analytical) {
        ++analyticCounter;
      }
    }
  }

  const auto count = integrals.ofLayer(layer.id()).count(layer.size());
  const auto integratedDofsReals =
      std::max(count * kernels::SolverOf<Cfg>::IntegralsSize,
               recording::evaluatedTracesStart<Cfg>(count, correction) +
                   evaluatedNeighborTraces * kernels::SolverOf<Cfg>::FaceTraceSize);

  layer.setEntrySize<LTS::IntegratedDofsScratch>(integratedDofsReals * sizeof(real));
  // (as if no neighbor read integrals: which of them do is not known yet, and then only fewer cells
  // write their derivatives)
  layer.setEntrySize<LTS::DerivativesScratch>(
      recording::predictorCells<Cfg>(layer, {}).writing.size() *
      kernels::SolverOf<Cfg>::DerivativesSize * sizeof(real));
  layer.setEntrySize<LTS::NodalAvgDisplacements>(nodalDisplacementsCounter *
                                                 NodalDisplacementsSize * sizeof(real));

  LTS::setSolverScratchpadSizes<Cfg>(layer);

  layer.setEntrySize<LTS::AnalyticScratch>(analyticCounter * tensor::INodal<Cfg>::size() *
                                           sizeof(real));
  layer.setEntrySize<LTS::ConfigBoundaryScratch>(configBoundaryBytes);
}

} // namespace

void sizeWavePropagationScratchpads(LTS::Storage& cells,
                                    const recording::CorrectionForm& correction) {
  const recording::IntegralExchange integrals(cells, correction, false);
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { sizeScratchpads<decltype(cfg)>(layer, correction, integrals); });
  }
}

void recordWavePropagation(LTS::Storage& cells,
                           double gravitationalAcceleration,
                           Boundary::Storages* boundaryStorages,
                           SurfaceLTS::Storage* surfaceStorage,
                           const recording::CorrectionForm& correction) {
  const recording::IntegralExchange integrals(cells, correction, true);
  // every layer is recorded in its configuration
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      // the data of the faces of the boundary conditions of the layer, on the host and the device
      BoundaryFacesOfLayer<Cfg> hostFaces{};
      BoundaryFacesOfLayer<Cfg> deviceFaces{};
      if (boundaryStorages != nullptr) {
        hostFaces =
            Boundary::facesOfLayer<Cfg>(*boundaryStorages, layer.id(), AllocationPlace::Host);
        deviceFaces =
            Boundary::facesOfLayer<Cfg>(*boundaryStorages, layer.id(), AllocationPlace::Device);
      }
      if (surfaceStorage != nullptr) {
        hostFaces.displacements = SurfaceLTS::displacementsOfLayer<Cfg>(
            *surfaceStorage, layer.id(), AllocationPlace::Host);
        deviceFaces.displacements = SurfaceLTS::displacementsOfLayer<Cfg>(
            *surfaceStorage, layer.id(), AllocationPlace::Device);
      }
      recording::LocalIntegrationRecorder<Cfg>(
          gravitationalAcceleration, hostFaces, deviceFaces, integrals)
          .record(layer);
      recording::NeighIntegrationRecorder<Cfg>(correction, integrals).record(layer);
    });
  }
}

void logIntegralReaders(LTS::Storage& cells, const recording::CorrectionForm& correction) {
  const recording::IntegralExchange integrals(cells, correction, true);
  std::vector<std::size_t> counts(4);
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if (recording::leastIntegralReaders<Cfg>(correction) != recording::NeverReadIntegrals) {
        const auto& ofLayer = integrals.ofLayer(layer.id());
        counts[0] += layer.size();
        counts[1] += std::count(ofLayer.readers.begin(), ofLayer.readers.end(), true);
        counts[2] += ofLayer.summing.size();
        counts[3] += ofLayer.dividing.size();
      }
    });
  }
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  if (counts[0] != 0) {
    logInfo() << "Of" << counts[0] << "cells," << counts[1]
              << "take the traces of their neighbors from the time integrals of these; for that,"
              << counts[2] << "cells sum up their integrals over the steps of a neighbor, and"
              << counts[3] << "leave some over parts of their step (SEISSOL_NEIGHBOR_INTEGRALS).";
  }
}

} // namespace seissol::initializer
