// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// (a batch keeps a copy of itself in the memory of the device, so there are none without one)
#ifdef ACL_DEVICE

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "WavePropagation/Solver/JoinedStep.h"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace seissol::unit_test {

/// The batches that the kernels of a layer of five cells take: the predictor writes the derivatives
/// of the cells `writing` out, and keeps those of the others. The neighbors write a trace for each
/// of two steps of the cells. The pointers go nowhere.
struct JoinedStepLayer {
  static constexpr std::size_t Size = 5;
  static constexpr std::size_t Substeps = 2;

  static recording::ConditionalKey predictorKey(recording::ComputationKind kind) {
    return recording::ConditionalKey(*recording::KernelNames::Time, *kind);
  }
  /// the correctors with the flux matrices of the faces, or with the numbers of the waves there
  static recording::ConditionalKey correctorKey(bool numbers = false) {
    using recording::KernelNames;
    return numbers
               ? recording::ConditionalKey(KernelNames::FaceCorrector || KernelNames::FluxNumbers)
               : recording::ConditionalKey(*KernelNames::FaceCorrector,
                                           *recording::ComputationKind::None);
  }

  float* trace(std::size_t face, std::size_t cell) { return &memory[face * Size + cell]; }
  float* neighborTrace(std::size_t substep, std::size_t face, std::size_t cell) {
    return &memory[((1 + substep) * Cell::NumFaces + face) * Size + cell];
  }
  float* derivatives(std::size_t cell) { return &memory[Traces * Size + cell]; }
  float* operators(std::size_t cell) { return &memory[(Traces + 1) * Size + cell]; }

  /// The cells `writing` leave their derivatives, and the correctors of the cells `withNumbers`
  /// take the flux from numbers.
  explicit JoinedStepLayer(const std::vector<unsigned>& writing,
                           const std::vector<unsigned>& withNumbers = {}) {
    using namespace recording;
    std::vector<unsigned> cells[2]{writing, {}};
    std::vector<float*> writtenDerivatives;
    writtenDerivatives.reserve(writing.size());
    for (const auto cell : writing) {
      writtenDerivatives.push_back(derivatives(cell));
    }
    std::vector<unsigned> withMatrices;
    std::vector<float*> operatorPtrs;
    for (unsigned cell = 0; cell < Size; ++cell) {
      if (std::ranges::find(withNumbers, cell) == withNumbers.end()) {
        withMatrices.push_back(cell);
      }
      operatorPtrs.push_back(operators(cell));
      if (std::ranges::find(writing, cell) == writing.end()) {
        cells[1].push_back(cell);
      }
    }
    auto& writes = table[predictorKey(ComputationKind::WithDerivatives)];
    writes.set(inner_keys::Indices::Id::Cells, cells[0]);
    writes.set(inner_keys::Wp::Id::Derivatives, writtenDerivatives);
    if (!cells[1].empty()) {
      table[predictorKey(ComputationKind::WithoutDerivatives)].set(inner_keys::Indices::Id::Cells,
                                                                   cells[1]);
    }

    for (const bool numbers : {false, true}) {
      const auto& corrected = numbers ? withNumbers : withMatrices;
      if (!corrected.empty()) {
        auto& correctors = table[correctorKey(numbers)];
        correctors.set(inner_keys::Indices::Id::Cells, corrected);
        correctors.set(inner_keys::Wp::Id::LocalIntegrationData, operatorPtrs);
        correctors.set(inner_keys::Wp::Id::FaceTrace, traces(corrected, false));
        correctors.set(inner_keys::Wp::Id::FaceTraceNeighbor, traces(corrected, true));
      }
    }
  }

  /// the traces of the cells `cells`, face after face; those of the neighbors step after step
  std::vector<float*> traces(const std::vector<unsigned>& cells, bool neighbor) {
    std::vector<float*> result;
    for (std::size_t substep = 0; substep < (neighbor ? Substeps : 1); ++substep) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        for (const auto cell : cells) {
          result.push_back(neighbor ? neighborTrace(substep, face, cell) : trace(face, cell));
        }
      }
    }
    return result;
  }

  static constexpr std::size_t Traces = (1 + Substeps) * Cell::NumFaces;
  std::vector<float> memory = std::vector<float>((Traces + 2) * Size);
  recording::ConditionalTable table;
};

inline const std::vector<unsigned>& cellsOf(recording::BatchTable& batch) {
  return batch.get<unsigned>(recording::inner_keys::Indices::Id::Cells)->getHostData();
}

template <typename IdT>
const std::vector<float*>& pointersOf(recording::BatchTable& batch, IdT id) {
  return batch.get<float*>(id)->getHostData();
}

TEST_CASE("The batches of a layer where one kernel joins the steps of some cells" *
          doctest::test_suite("kernel")) {
  using namespace recording;
  using Cells = std::vector<unsigned>;
  JoinedStepLayer layer({0, 3});
  const auto writing = JoinedStepLayer::predictorKey(ComputationKind::WithDerivatives);
  const auto keeping = JoinedStepLayer::predictorKey(ComputationKind::WithoutDerivatives);
  const auto correctors = JoinedStepLayer::correctorKey();

  auto step = divideBatches<float>(layer.table, {true, true, false, false, true});

  // the cells that join, by the member of the predictor, with what their correctors read
  REQUIRE(step.joined.size() == 2);
  CHECK(cellsOf(step.joined.at(writing)) == Cells{0});
  CHECK(pointersOf(step.joined.at(writing), inner_keys::Wp::Id::Derivatives) ==
        std::vector<float*>{layer.derivatives(0)});
  CHECK(cellsOf(step.joined.at(keeping)) == Cells{1, 4});
  for (const auto& key : {writing, keeping}) {
    auto& batch = step.joined.at(key);
    CHECK(pointersOf(batch, inner_keys::Wp::Id::FaceTrace) == layer.traces(cellsOf(batch), false));
    CHECK(pointersOf(batch, inner_keys::Wp::Id::FaceTraceNeighbor) ==
          layer.traces(cellsOf(batch), true));
  }

  // the others: the kernels get them alone, but still find the operators of all cells
  REQUIRE(step.others.size() == 3);
  CHECK(cellsOf(step.others.at(writing)) == Cells{3});
  CHECK(pointersOf(step.others.at(writing), inner_keys::Wp::Id::Derivatives) ==
        std::vector<float*>{layer.derivatives(3)});
  CHECK(cellsOf(step.others.at(keeping)) == Cells{2});
  auto& others = step.others.at(correctors);
  CHECK(cellsOf(others) == Cells{2, 3});
  CHECK(pointersOf(others, inner_keys::Wp::Id::FaceTrace) == layer.traces({2, 3}, false));
  CHECK(pointersOf(others, inner_keys::Wp::Id::FaceTraceNeighbor) == layer.traces({2, 3}, true));
  CHECK(pointersOf(others, inner_keys::Wp::Id::LocalIntegrationData).size() ==
        JoinedStepLayer::Size);

  // and the layer keeps its own
  CHECK(cellsOf(layer.table.at(writing)) == Cells{0, 3});
  CHECK(cellsOf(layer.table.at(keeping)) == Cells{1, 2, 4});
  CHECK(cellsOf(layer.table.at(correctors)) == Cells{0, 1, 2, 3, 4});
  CHECK(pointersOf(layer.table.at(correctors), inner_keys::Wp::Id::FaceTrace) ==
        layer.traces({0, 1, 2, 3, 4}, false));
}

TEST_CASE("The batches of a layer where one kernel joins the steps of all cells" *
          doctest::test_suite("kernel")) {
  using namespace recording;
  JoinedStepLayer layer({0, 1, 2, 3, 4});
  // a batch of something else, which stays
  const ConditionalKey other(*KernelNames::FaceTrace, *ComputationKind::None);
  layer.table[other].set(inner_keys::Indices::Id::Cells, std::vector<unsigned>{1});

  auto step = divideBatches<float>(layer.table, std::vector<bool>(JoinedStepLayer::Size, true));

  REQUIRE(step.joined.size() == 1);
  CHECK(cellsOf(step.joined.at(JoinedStepLayer::predictorKey(ComputationKind::WithDerivatives)))
            .size() == JoinedStepLayer::Size);
  // (a kernel without cells has no batch)
  REQUIRE(step.others.size() == 1);
  CHECK(cellsOf(step.others.at(other)) == std::vector<unsigned>{1});
}

TEST_CASE("The batches of a joined step where the correctors are two kernels" *
          doctest::test_suite("kernel")) {
  using namespace recording;
  using Cells = std::vector<unsigned>;
  JoinedStepLayer layer({0, 3}, {0, 1, 4});
  const auto withMatrices = JoinedStepLayer::correctorKey(false);
  const auto withNumbers = JoinedStepLayer::correctorKey(true);

  // cells of both kernels, whose traces are at other places of the lists there
  auto step = divideBatches<float>(layer.table, {false, true, true, true, false});

  const auto writing = JoinedStepLayer::predictorKey(ComputationKind::WithDerivatives);
  const auto keeping = JoinedStepLayer::predictorKey(ComputationKind::WithoutDerivatives);
  REQUIRE(step.joined.size() == 2);
  CHECK(cellsOf(step.joined.at(writing)) == Cells{3});
  CHECK(cellsOf(step.joined.at(keeping)) == Cells{1, 2});
  for (const auto& key : {writing, keeping}) {
    auto& batch = step.joined.at(key);
    CHECK(pointersOf(batch, inner_keys::Wp::Id::FaceTrace) == layer.traces(cellsOf(batch), false));
    CHECK(pointersOf(batch, inner_keys::Wp::Id::FaceTraceNeighbor) ==
          layer.traces(cellsOf(batch), true));
  }

  // nothing is left for the kernel with the matrices
  CHECK(step.others.count(withMatrices) == 0);
  auto& others = step.others.at(withNumbers);
  CHECK(cellsOf(others) == Cells{0, 4});
  CHECK(pointersOf(others, inner_keys::Wp::Id::FaceTrace) == layer.traces({0, 4}, false));
  CHECK(pointersOf(others, inner_keys::Wp::Id::FaceTraceNeighbor) == layer.traces({0, 4}, true));
}

} // namespace seissol::unit_test

#endif // ACL_DEVICE
