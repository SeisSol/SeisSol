// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MEMORY_BATCH_DEVICEGRAPH_H_
#define SEISSOL_SRC_CORE_MEMORY_BATCH_DEVICEGRAPH_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/ConditionalKey.h"

#include <cstddef>

namespace seissol::initializer {
struct GraphKey {
  explicit GraphKey(ComputeGraphType userGraphType,
                    double userTimeWidth = 0.0,
                    bool withDisplacements = false)
      : graphType(userGraphType), timeWidth(userTimeWidth), withDisplacements(withDisplacements) {}

  /// for work that evaluates what neighbors with a larger time step wrote: also with the start of
  /// the step within theirs, and the width of theirs
  GraphKey(ComputeGraphType userGraphType,
           double userTimeWidth,
           double subTimeStart,
           double neighborTimeWidth)
      : graphType(userGraphType), timeWidth(userTimeWidth), subTimeStart(subTimeStart),
        neighborTimeWidth(neighborTimeWidth) {}

  bool operator==(const GraphKey& other) const {
    return ((graphType == other.graphType) && (timeWidth == other.timeWidth) &&
            (withDisplacements == other.withDisplacements) &&
            (subTimeStart == other.subTimeStart) && (neighborTimeWidth == other.neighborTimeWidth));
  }

  ComputeGraphType graphType{};
  double timeWidth{};
  bool withDisplacements{};
  double subTimeStart{};
  double neighborTimeWidth{};
};

struct GraphKeyHash {
  std::size_t operator()(const GraphKey& key) const {
    std::size_t result = 0;
    recording::hashCombine(result, static_cast<size_t>(key.graphType));
    recording::hashCombine(result, key.timeWidth);
    recording::hashCombine(result, static_cast<size_t>(key.withDisplacements));
    recording::hashCombine(result, key.subTimeStart);
    recording::hashCombine(result, key.neighborTimeWidth);
    return result;
  }
};
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_DEVICEGRAPH_H_
