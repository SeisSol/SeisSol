// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERINGWRITER_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERINGWRITER_H_

#include "Core/Memory/Tree/Layer.h"

#include <string>
#include <type_traits>
#include <vector>

namespace seissol::io {
class WrittenFiles;
} // namespace seissol::io

namespace seissol::writer {

/// Writes how many cells and dynamic rupture faces the layers of each rank have, by time cluster,
/// to `<prefix>-clustering.csv`, and prints the sizes over all ranks.
class ClusteringWriter {
  public:
  ClusteringWriter(std::string outputPrefix, std::string runId);
  /// Records a layer of this rank: `profilingId` is its id, `localClusterId` its time cluster.
  void addCluster(unsigned profilingId,
                  unsigned localClusterId,
                  HaloType layerType,
                  std::size_t size,
                  std::size_t dynRupSize,
                  double timestep,
                  long updateFactor);
  /// Writes the table, and adds it to `files`. Collective; all ranks have to have recorded the same
  /// layers in the same order.
  void write(io::WrittenFiles& files) const;

  /// What addCluster() has recorded, in one array per field.
  struct ClusteringInformation {
    std::vector<int> ranks;
    std::vector<int> localRanks;
    std::vector<int> profilingIds;
    std::vector<int> localClusterIds;
    std::vector<std::underlying_type_t<HaloType>> layerTypes;
    std::vector<std::size_t> sizes;
    std::vector<std::size_t> dynamicRuptureSizes;
    std::vector<double> timesteps;
    std::vector<long> updateFactors;
  };

  private:
  std::string outputPrefix_;
  std::string runId_;
  ClusteringInformation clusteringInformation_;
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERINGWRITER_H_
