// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MeshPartitioning.h"

#include "Core/Geometry/PUMLReader.h"
#include "Core/Geometry/PartitioningLib.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/Placement/ClusterPlacement.h"
#include "Core/TimeStepping/Clustering/VertexWeights/VertexWeightModel.h"

#include <PUML/Partition.h>
#include <optional>
#include <string>
#include <utils/logger.h>

namespace seissol::initializer {

const ClusteringResult& clusterAndPartition(geometry::PUMLReader& reader,
                                            Clustering& clustering,
                                            VertexWeightModel& weightModel,
                                            const std::string& partitioningLib,
                                            double tpwgt,
                                            const PlacementSettings& placement) {
  logInfo() << "Compute clustering.";
  const auto& result = clustering.compute(reader.topologyMesh(),
                                          reader.topologyArrays(),
                                          reader.geometryMesh(),
                                          reader.geometryArrays(),
                                          reader.vertexOrders());
  weightModel.build(result);

  std::optional<ClusterPlacement> clusterPlacement;
  if (placement.changesPartition()) {
    if (weightModel.nWeightsPerVertex() == 1 &&
        toPartitionerType(partitioningLib) != PUML::PartitionerType::None) {
      clusterPlacement.emplace(placement, result);
    } else {
      logWarning() << "The partition stays as the partitioner makes it, without ranks reserved for "
                      "the smallest time cluster and without leveling: that takes a partitioner, "
                      "and a single weight per cell.";
    }
  }
  reader.partition(
      geometry::PUMLReader::Partitioning{
          .vertexWeights = weightModel.vertexWeights(),
          .weightsPerVertex = weightModel.nWeightsPerVertex(),
          .imbalance = weightModel.imbalances()[0] - 1.0,
          .clusterIds = result.clusterIds.data(),
          .timesteps = result.timesteps.cellTimeStepWidths.data(),
          .weightAdjusted = result.timesteps.weightAdjusted.data(),
          .curved = result.timesteps.curved.data(),
          .variants = result.timesteps.variants.data(),
          .refinement = clusterPlacement.has_value() ? &clusterPlacement.value() : nullptr},
      partitioningLib,
      tpwgt);
  return result;
}

} // namespace seissol::initializer
