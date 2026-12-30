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
/// The key of a graph of device work that a layer keeps to launch it again (see
/// Layer::getDeviceComputeGraphHandle()). A graph holds the arguments its kernels were recorded
/// with, so the key has the time step width (zero if the work does not take it), whether the
/// displacements of the faces are part of the work, and which step within one of a neighbor with a
/// larger time step the work reads the data for (StepParams::substep; zero if it reads none).
struct GraphKey {
  explicit GraphKey(ComputeGraphType userGraphType,
                    double userTimeWidth = 0.0,
                    bool withDisplacements = false,
                    std::size_t substep = 0)
      : graphType(userGraphType), timeWidth(userTimeWidth), withDisplacements(withDisplacements),
        substep(substep) {}

  bool operator==(const GraphKey& other) const = default;

  ComputeGraphType graphType{};
  double timeWidth{};
  bool withDisplacements{};
  std::size_t substep{};
};

/// The hash of a GraphKey, of all its members.
struct GraphKeyHash {
  std::size_t operator()(const GraphKey& key) const {
    std::size_t result = 0;
    recording::hashCombine(result, static_cast<size_t>(key.graphType));
    recording::hashCombine(result, key.timeWidth);
    recording::hashCombine(result, static_cast<size_t>(key.withDisplacements));
    recording::hashCombine(result, key.substep);
    return result;
  }
};
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_DEVICEGRAPH_H_
