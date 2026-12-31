// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "JoinedStep.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <functional>
#include <iterator>
#include <optional>
#include <vector>

namespace seissol::recording {

namespace {

/// The keys of the batches of the correctors (kernels::BatchedFaceCorrectors).
std::array<ConditionalKey, 2> correctorKeys() {
  return {ConditionalKey(*KernelNames::FaceCorrector, *ComputationKind::None),
          ConditionalKey(KernelNames::FaceCorrector || KernelNames::FluxNumbers)};
}

/// The batch of the correctors that a cell is in, as which of how many cells.
struct CorrectorPlace {
  const BatchTable* batch{nullptr};
  std::size_t index{0};
  std::size_t count{0};
};

std::vector<CorrectorPlace> correctorPlaces(const ConditionalTable& table, std::size_t size) {
  std::vector<CorrectorPlace> places(size);
  for (const auto& key : correctorKeys()) {
    if (table.contains(key)) {
      const auto& batch = table.at(key);
      const auto& cells = batch.get<unsigned>(inner_keys::Indices::Id::Cells)->getHostData();
      for (std::size_t i = 0; i < cells.size(); ++i) {
        places[cells[i]] = {.batch = &batch, .index = i, .count = cells.size()};
      }
    }
  }
  return places;
}

/// Sets the traces that the correctors of the cells `cells` read, face after face, from those of
/// the batches of the layer: once, or for each of the steps within one of a neighbor with a larger
/// time step that wrote integrals over them (see NeighIntegrationRecorder).
template <typename RealT>
void setTraces(BatchTable& batch,
               const std::vector<CorrectorPlace>& places,
               const std::vector<unsigned>& cells) {
  const auto set = [&](auto variable) {
    std::vector<const std::vector<RealT*>*> pointers;
    pointers.reserve(cells.size());
    for (const auto cell : cells) {
      assert(places[cell].batch != nullptr);
      pointers.push_back(&places[cell].batch->template get<RealT*>(variable)->getHostData());
    }
    const auto faces = pointers.front()->size() / places[cells.front()].count;
    assert(faces > 0 && faces % Cell::NumFaces == 0);
    std::vector<RealT*> selected;
    selected.reserve(faces * cells.size());
    for (std::size_t face = 0; face < faces; ++face) {
      for (std::size_t i = 0; i < cells.size(); ++i) {
        const auto& place = places[cells[i]];
        assert(pointers[i]->size() == faces * place.count);
        selected.push_back((*pointers[i])[face * place.count + place.index]);
      }
    }
    batch.set(variable, selected);
  };
  set(inner_keys::Wp::Id::FaceTrace);
  set(inner_keys::Wp::Id::FaceTraceNeighbor);
}

} // namespace

template <typename RealT>
JoinedStep divideBatches(ConditionalTable& table, const std::vector<bool>& joins) {
  // (the copies of the batches share what they hold)
  JoinedStep result{.joined = {}, .others = table};

  const auto places = correctorPlaces(table, joins.size());

  for (const auto kind : {ComputationKind::WithDerivatives, ComputationKind::WithoutDerivatives}) {
    const ConditionalKey key(*KernelNames::Time, *kind);
    if (!table.contains(key)) {
      continue;
    }
    const auto& predictor = table.at(key);
    const auto& cells = predictor.get<unsigned>(inner_keys::Indices::Id::Cells)->getHostData();
    const auto* derivatives = predictor.get<RealT*>(inner_keys::Wp::Id::Derivatives);

    // moves the cells that join, or the others, into a batch of their own
    const auto divide = [&](ConditionalTable& target, bool joining) {
      std::vector<unsigned> selected;
      std::vector<RealT*> selectedDerivatives;
      for (std::size_t i = 0; i < cells.size(); ++i) {
        if (joins[cells[i]] == joining) {
          selected.push_back(cells[i]);
          if (derivatives != nullptr) {
            selectedDerivatives.push_back(derivatives->getHostData()[i]);
          }
        }
      }
      target.erase(key);
      if (!selected.empty()) {
        auto& batch = target[key];
        batch.set(inner_keys::Indices::Id::Cells, selected);
        if (derivatives != nullptr) {
          batch.set(inner_keys::Wp::Id::Derivatives, selectedDerivatives);
        }
      }
      return selected;
    };

    const auto joining = divide(result.joined, true);
    if (!joining.empty()) {
      setTraces<RealT>(result.joined[key], places, joining);
    }
    divide(result.others, false);
  }

  for (const auto& key : correctorKeys()) {
    if (!table.contains(key)) {
      continue;
    }
    const auto& cells = table.at(key).get<unsigned>(inner_keys::Indices::Id::Cells)->getHostData();
    std::vector<unsigned> others;
    std::ranges::copy_if(
        cells, std::back_inserter(others), [&](unsigned cell) { return !joins[cell]; });
    if (others.empty()) {
      result.others.erase(key);
    } else {
      auto& batch = result.others[key];
      batch.set(inner_keys::Indices::Id::Cells, others);
      setTraces<RealT>(batch, places, others);
    }
  }
  return result;
}

template JoinedStep divideBatches<float>(ConditionalTable&, const std::vector<bool>&);
template JoinedStep divideBatches<double>(ConditionalTable&, const std::vector<bool>&);

template <typename Cfg>
std::optional<JoinedStep> joinedStep(LTS::Layer& layer,
                                     std::size_t leastCells,
                                     const std::function<bool(std::size_t cell)>& untouched) {
  if constexpr (kernels::Spacetime<Cfg>::JoinsStepsOnDevice) {
    // a cell at a fault has no flux beside those of its correctors
    static_assert(FaultHandsTraction<Cfg>);
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    std::vector<bool> joins(layer.size());
    std::size_t count = 0;
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      // (the kernel has the flux in one of its two forms, see FactoredFlux)
      joins[cell] = untouched(cell) && (!FactoredFlux<Cfg> || cellInformation[cell].factoredFlux);
      count += joins[cell] ? 1 : 0;
    }
    if (count > 0 && (count >= leastCells || count == layer.size())) {
      return divideBatches<Real<Cfg>>(layer.getConditionalTable(), joins);
    }
  }
  return {};
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template std::optional<JoinedStep> joinedStep<Cfg>(                                              \
      LTS::Layer&, std::size_t, const std::function<bool(std::size_t)>&);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::recording
