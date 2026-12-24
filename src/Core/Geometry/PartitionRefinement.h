// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_PARTITIONREFINEMENT_H_
#define SEISSOL_SRC_CORE_GEOMETRY_PARTITIONREFINEMENT_H_

#include <PUML/PartitionGraph.h>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::geometry {

/**
 * Takes part in the partitioning of the cells (see PUMLReader::Partitioning): it changes what the
 * partitioner gets, and the partition that the partitioner returns. The calls are collective.
 */
class PartitionRefinement {
  public:
  PartitionRefinement() = default;
  virtual ~PartitionRefinement() = default;
  PartitionRefinement(const PartitionRefinement&) = delete;
  PartitionRefinement& operator=(const PartitionRefinement&) = delete;
  PartitionRefinement(PartitionRefinement&&) = delete;
  PartitionRefinement& operator=(PartitionRefinement&&) = delete;

  /// Before the partitioner runs on `graph`: may change the weights of the cells of this rank (a
  /// block of `weightsPerVertex` per cell), and the shares of all weights that the parts are to get
  /// (they sum up to one). There may be fewer parts than ranks afterwards, if refine() maps them.
  virtual void prepare(PUML::TETPartitionGraph& graph,
                       std::vector<std::uint64_t>& vertexWeights,
                       std::size_t weightsPerVertex,
                       std::vector<double>& shares) = 0;

  /// After it has run: turns the part of each cell of this rank into the rank the cell goes to.
  virtual void refine(PUML::TETPartitionGraph& graph, std::vector<int>& partition) = 0;
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_PARTITIONREFINEMENT_H_
