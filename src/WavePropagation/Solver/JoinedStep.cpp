// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "JoinedStep.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

namespace seissol::recording {

namespace {

/// Sets the traces that the correctors of the cells `cells` read, face after face, from those of
/// all `size` cells of the layer.
template <typename RealT>
void setTraces(BatchTable& batch,
               const BatchTable& layer,
               std::size_t size,
               const std::vector<unsigned>& cells) {
  const auto set = [&](auto variable) {
    const auto& pointers = layer.get<RealT*>(variable)->getHostData();
    assert(pointers.size() == Cell::NumFaces * size);
    std::vector<RealT*> selected;
    selected.reserve(Cell::NumFaces * cells.size());
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      for (const auto cell : cells) {
        selected.push_back(pointers[face * size + cell]);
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

  const ConditionalKey correctorKey(*KernelNames::FaceCorrector, *ComputationKind::None);
  assert(table.contains(correctorKey));
  const auto& correctors = table.at(correctorKey);

  std::vector<unsigned> otherCells;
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
      setTraces<RealT>(result.joined[key], correctors, joins.size(), joining);
    }
    const auto others = divide(result.others, false);
    otherCells.insert(otherCells.end(), others.begin(), others.end());
  }

  if (otherCells.empty()) {
    result.others.erase(correctorKey);
  } else {
    std::ranges::sort(otherCells);
    auto& batch = result.others[correctorKey];
    batch.set(inner_keys::Indices::Id::Cells, otherCells);
    setTraces<RealT>(batch, correctors, joins.size(), otherCells);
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
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    std::vector<bool> joins(layer.size());
    std::size_t count = 0;
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const bool atFault = std::ranges::any_of(cellInformation[cell].faceTypes, [](auto type) {
        return type == FaceType::DynamicRupture;
      });
      joins[cell] = !atFault && untouched(cell);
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
