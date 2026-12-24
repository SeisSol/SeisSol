// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RankLeveling.h"

#include <algorithm>
#include <cstddef>
#include <map>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

namespace seissol::initializer::placement {

namespace {

/// Two ranks with layers between them, `lower` < `upper`.
struct Border {
  int lower{0};
  int upper{0};
  /// of the layers in both directions
  double weight{0};
  /// what is to go from the lower to the upper one
  double flow{0};
};

/// What each rank has more than its share of the costs of all ranks that borders connect it with.
std::vector<double> excess(const std::vector<double>& costs,
                           const std::vector<double>& shares,
                           const std::vector<Border>& borders) {
  std::vector<std::size_t> parents(costs.size());
  std::iota(parents.begin(), parents.end(), 0);
  const auto rootOf = [&](std::size_t rank) {
    while (parents[rank] != rank) {
      parents[rank] = parents[parents[rank]];
      rank = parents[rank];
    }
    return rank;
  };
  for (const auto& border : borders) {
    parents[rootOf(border.upper)] = rootOf(border.lower);
  }
  std::vector<double> allCosts(costs.size(), 0);
  std::vector<double> allShares(costs.size(), 0);
  for (std::size_t rank = 0; rank < costs.size(); ++rank) {
    allCosts[rootOf(rank)] += costs[rank];
    allShares[rootOf(rank)] += shares[rank];
  }
  std::vector<double> result(costs.size());
  for (std::size_t rank = 0; rank < costs.size(); ++rank) {
    result[rank] = costs[rank] - (shares[rank] * allCosts[rootOf(rank)] / allShares[rootOf(rank)]);
  }
  return result;
}

/// Sets the flows that take `excess` away. Those with the smallest sum of squares, relative to the
/// weights of the borders, are the differences of a potential (one per rank) times these weights;
/// the method of conjugate gradients solves for it.
void setFlows(std::vector<Border>& borders, const std::vector<double>& excess) {
  constexpr double Accuracy = 1e-4;
  const auto ranks = excess.size();
  const auto dot = [](const std::vector<double>& a, const std::vector<double>& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
  };
  std::vector<double> diagonal(ranks, 0);
  for (const auto& border : borders) {
    diagonal[border.lower] += border.weight;
    diagonal[border.upper] += border.weight;
  }
  const auto preconditioned = [&](const std::vector<double>& values) {
    std::vector<double> result(ranks, 0);
    for (std::size_t rank = 0; rank < ranks; ++rank) {
      result[rank] = diagonal[rank] > 0 ? values[rank] / diagonal[rank] : 0;
    }
    return result;
  };

  std::vector<double> potential(ranks, 0);
  auto residual = excess;
  auto direction = preconditioned(residual);
  auto error = dot(residual, direction);
  const auto smallEnough = error * Accuracy * Accuracy;
  for (std::size_t iteration = 0; iteration < 2 * ranks && error > smallEnough; ++iteration) {
    std::vector<double> change(ranks, 0);
    for (const auto& border : borders) {
      const auto flow = border.weight * (direction[border.lower] - direction[border.upper]);
      change[border.lower] += flow;
      change[border.upper] -= flow;
    }
    const auto step = error / dot(direction, change);
    for (std::size_t rank = 0; rank < ranks; ++rank) {
      potential[rank] += step * direction[rank];
      residual[rank] -= step * change[rank];
    }
    const auto next = preconditioned(residual);
    const auto nextError = dot(residual, next);
    for (std::size_t rank = 0; rank < ranks; ++rank) {
      direction[rank] = next[rank] + (nextError / error * direction[rank]);
    }
    error = nextError;
  }
  for (auto& border : borders) {
    border.flow = border.weight * (potential[border.lower] - potential[border.upper]);
  }
}

} // namespace

std::vector<std::size_t> levelingLayers(const std::vector<double>& costs,
                                        const std::vector<double>& shares,
                                        const std::vector<Layer>& layers) {
  std::map<std::pair<int, int>, double> weights;
  for (const auto& layer : layers) {
    weights[std::minmax(layer.from, layer.to)] += layer.weight;
  }
  std::vector<Border> borders;
  borders.reserve(weights.size());
  for (const auto& [ranks, weight] : weights) {
    if (weight > 0) {
      borders.push_back({.lower = ranks.first, .upper = ranks.second, .weight = weight});
    }
  }
  setFlows(borders, excess(costs, shares, borders));

  // from the first to the second rank
  std::map<std::pair<int, int>, double> flows;
  for (const auto& border : borders) {
    flows[{border.lower, border.upper}] = border.flow;
    flows[{border.upper, border.lower}] = -border.flow;
  }
  const auto flowOf = [&](std::size_t index) {
    const auto flow = flows.find({layers[index].from, layers[index].to});
    return flow == flows.end() ? 0.0 : flow->second;
  };
  std::vector<std::size_t> moving(layers.size());
  std::iota(moving.begin(), moving.end(), 0);
  std::erase_if(moving, [&](auto index) { return flowOf(index) <= 0; });
  std::ranges::stable_sort(moving, {}, [&](auto index) {
    const auto& layer = layers[index];
    return std::tuple(-flowOf(index), layer.from, layer.to, -layer.weight, layer.kind);
  });
  std::erase_if(moving, [&](auto index) {
    auto& left = flows[{layers[index].from, layers[index].to}];
    if (layers[index].weight >= 2 * left) {
      return true;
    }
    left -= layers[index].weight;
    return false;
  });
  return moving;
}

} // namespace seissol::initializer::placement
