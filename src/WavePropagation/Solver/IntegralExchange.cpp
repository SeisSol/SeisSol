// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "IntegralExchange.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/FaceOutputs.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>

namespace seissol::recording {

namespace {

/// The place of `cell` in the ascending list `cells`, which has it.
std::size_t placeOf(const std::vector<unsigned>& cells, std::size_t cell) {
  const auto found = std::ranges::lower_bound(cells, cell);
  assert(found != cells.end() && *found == cell);
  return found - cells.begin();
}

void sortWithoutDuplicates(std::vector<unsigned>& cells) {
  std::ranges::sort(cells);
  const auto rest = std::ranges::unique(cells);
  cells.erase(rest.begin(), rest.end());
}

} // namespace

template <typename Cfg>
std::size_t leastIntegralReaders(const CorrectionForm& form) {
  if (!kernels::ReadsNeighborIntegrals<Cfg> ||
      (kernels::Spacetime<Cfg>::JoinsStepsOnDevice && form.joinsSteps)) {
    return NeverReadIntegrals;
  }
  constexpr auto Best = PrefersIntegrals<Cfg> ? kernels::FaceOutputBatches<Cfg>::MostMergedCells + 1
                                              : NeverReadIntegrals;
  return form.leastIntegralReaders.value_or(Best);
}

IntegralExchange::IntegralExchange(LTS::Storage& cells,
                                   const CorrectionForm& form,
                                   bool fluxesKnown)
    : cells_(&cells), layers_(cells.getColorMap().size()) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      layers_[layer.id()].readers = findReaders<decltype(cfg)>(layer, form, fluxesKnown);
    });
  }
  for (auto& layer : cells.leaves(Ghost)) {
    addReadersOf(layer);
  }
  for (auto& integrals : layers_) {
    sortWithoutDuplicates(integrals.summing);
    sortWithoutDuplicates(integrals.dividing);
  }
}

const IntegralsOfLayer& IntegralExchange::ofLayer(std::size_t color) const {
  static const IntegralsOfLayer Nothing{};
  return layers_.empty() ? Nothing : layers_.at(color);
}

bool IntegralExchange::reads(const initializer::StoragePosition& cell) const {
  const auto& readers = ofLayer(cell.color).readers;
  return !readers.empty() && readers[cell.cell];
}

template <typename Cfg>
Real<Cfg>* IntegralExchange::integralOf(const initializer::StoragePosition& cell,
                                        BufferType type) const {
  assert(cells_ != nullptr);
  auto& layer = cells_->layer(cell.color);
  const auto& integrals = ofLayer(cell.color);
  std::size_t place = cell.cell;
  if (type == BufferType::AccumulatedIntegrals) {
    place = layer.size() + placeOf(integrals.summing, cell.cell);
  } else if (type == BufferType::SubstepIntegrals) {
    place = layer.size() + integrals.summing.size() +
            placeOf(integrals.dividing, cell.cell) * integrals.substeps;
  }
  auto* memory = static_cast<Real<Cfg>*>(
      layer.var<LTS::IntegratedDofsScratch>(Cfg(), initializer::AllocationPlace::Device));
  return memory + place * kernels::SolverOf<Cfg>::IntegralsSize;
}

template <typename Cfg>
std::vector<bool> IntegralExchange::findReaders(LTS::Layer& layer,
                                                const CorrectionForm& form,
                                                bool fluxesKnown) const {
  const auto leastCells = leastIntegralReaders<Cfg>(form);
  if (leastCells > layer.size()) {
    return {};
  }

  // whether a neighbor leaves the integral that stands for a trace in a buffer of the type `type`
  const auto leaves = [&](const initializer::StoragePosition& neighbor, BufferType type) {
    const auto& neighbors = cells_->layer(neighbor.color);
    const auto& identifier = neighbors.getIdentifier();
    if (identifier.halo == HaloType::Ghost || identifier.config != configIdOf<Cfg>()) {
      return false;
    }
    switch (type) {
    case BufferType::StepIntegrals:
      return true;
    case BufferType::AccumulatedIntegrals:
    case BufferType::SubstepIntegrals:
      return neighbors.size() >= leastCells;
    case BufferType::Derivatives:
      break;
    }
    return false;
  };

  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
  std::vector<bool> readers(layer.size());
  std::size_t count = 0;
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    const auto& information = cellInformation[cell];
    // the kernel takes the flux from the numbers of the waves if the build has them (see
    // FactoredFlux), and has no part for the trace of the cell alone
    bool reads = !fluxesKnown || (information.ownTraceFluxes == 0 &&
                                  (!FactoredFlux<Cfg> || information.factoredFlux));
    for (std::size_t face = 0; face < Cell::NumFaces && reads; ++face) {
      const auto type = information.faceTypes[face];
      reads = type == FaceType::Regular
                  ? leaves(secondaryInformation[cell].faceNeighbors[face],
                           information.ltsSetup.neighborBuffer(face))
                  : type == FaceType::FreeSurface || type == FaceType::Outflow;
    }
    readers[cell] = reads;
    count += reads ? 1 : 0;
  }
  if (count == 0 || count < leastCells) {
    return {};
  }
  return readers;
}

void IntegralExchange::addReadersOf(LTS::Layer& layer) {
  const auto& readers = layers_[layer.id()].readers;
  if (readers.empty()) {
    return;
  }
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (!readers[cell]) {
      continue;
    }
    const auto& information = cellInformation[cell];
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (information.faceTypes[face] != FaceType::Regular) {
        continue;
      }
      const auto& neighbor = secondaryInformation[cell].faceNeighbors[face];
      auto& integrals = layers_[neighbor.color];
      if (information.ltsSetup.neighborBuffer(face) == BufferType::SubstepIntegrals) {
        integrals.dividing.push_back(static_cast<unsigned>(neighbor.cell));
        integrals.substeps =
            std::max<std::size_t>(integrals.substeps, information.ltsSetup.neighborSubsteps());
      } else if (information.ltsSetup.neighborBuffer(face) == BufferType::AccumulatedIntegrals) {
        integrals.summing.push_back(static_cast<unsigned>(neighbor.cell));
      }
    }
  }
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template std::size_t leastIntegralReaders<Cfg>(const CorrectionForm&);                           \
  template Real<Cfg>* IntegralExchange::integralOf<Cfg>(const initializer::StoragePosition&,       \
                                                        BufferType) const;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::recording
