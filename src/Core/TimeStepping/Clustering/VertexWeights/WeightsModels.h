// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_WEIGHTSMODELS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_WEIGHTSMODELS_H_

#include "Core/TimeStepping/Clustering/VertexWeights/VertexWeightModel.h"

namespace seissol::initializer {

/// One constraint: the work of a cell, i.e. its cost times its updates per step of the largest time
/// cluster.
class ExponentialWeights : public VertexWeightModel {
  protected:
  std::size_t evaluateNumberOfConstraints() final { return 1; }
  void setVertexWeights() final;
  void setAllowedImbalances() final;
};

/// Two constraints: the work of a cell as in ExponentialWeights, and the number of cells, which
/// stands for the memory.
class ExponentialBalancedWeights : public VertexWeightModel {
  protected:
  std::size_t evaluateNumberOfConstraints() final { return 2; }
  void setVertexWeights() final;
  void setAllowedImbalances() final;
};

/// One constraint per time cluster: a cell weighs its cost in that of its cluster and nothing in
/// the others, so that each cluster gets spread evenly over the ranks.
class EncodedBalancedWeights : public VertexWeightModel {
  protected:
  std::size_t evaluateNumberOfConstraints() final;
  void setVertexWeights() final;
  void setAllowedImbalances() final;
};
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_WEIGHTSMODELS_H_
