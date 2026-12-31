// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MeasuredWeights.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Reader/Distribution.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/File/SharedHdf5File.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredCellCosts.h"
#include "Core/TimeStepping/Clustering/VertexWeights/WeightsModels.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <string>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/**
 * Where the cells of this rank start in a sequence of the cells of all ranks, one after the other;
 * and how many there are in all. Collective.
 */
std::pair<std::uint64_t, std::uint64_t> runOf(std::uint64_t count, MPI_Comm comm) {
  return {Mpi::mpi.scan(count, MPI_SUM, false, comm), Mpi::mpi.allreduce(count, MPI_SUM, comm)};
}

} // namespace

std::optional<MeasuredCellCosts> measureCellCosts(const LoopStatistics& statistics,
                                                  const LTS::Storage& ltsStorage,
                                                  const LTS::Backmap& backmap,
                                                  const initializer::StorageBackmap<1>& drBackmap,
                                                  const geometry::MeshReader& meshReader,
                                                  double simulatedTime,
                                                  MPI_Comm comm) {
  const auto cellRegions = std::array{statistics.getRegion("computeLocalIntegration"),
                                      statistics.getRegion("computeNeighboringIntegration"),
                                      statistics.getRegion("computePointSources")};
  const auto faceRegion = statistics.getRegion("computeDynamicRupture");

  const auto& colorMap = ltsStorage.getColorMap();
  const auto colors = colorMap.size();

  // The time of the cells goes by group: a time cluster in a configuration, its interior and copy
  // layer together. Per layer, the cells at the boundary of the partition would cost more than
  // the others (the copy layers are the smaller ones, so their fixed costs per loop count for
  // fewer cells; and some copy cells get computed more than once), which says nothing about where
  // the boundary of the next partition should go. The layers of faces are laid out along the same
  // colors as those of the cells.
  const auto groupOf = [&](std::size_t color) {
    auto identifier = ltsStorage.layer(color).getIdentifier();
    identifier.halo = HaloType::Interior;
    return colorMap.colorId(identifier);
  };
  std::vector<double> cellTime(colors, 0.0);
  std::vector<double> faceTime(colors, 0.0);
  double measured = 0;
  for (std::size_t color = 0; color < colors; ++color) {
    if (ltsStorage.layer(color).getIdentifier().halo == HaloType::Ghost) {
      continue;
    }
    double time = 0;
    for (const auto region : cellRegions) {
      time += statistics.layerTime(region, color);
    }
    const auto face = statistics.layerTime(faceRegion, color);
    cellTime[groupOf(color)] += time;
    faceTime[groupOf(color)] += face;
    measured += time + face;
  }

  const int timed = Mpi::mpi.allreduce(measured > 0 ? 1 : 0, MPI_MIN, comm);
  if (timed == 0) {
    return {};
  }

  const auto& elements = meshReader.getElements();
  const auto& faults = meshReader.getFault();

  // the cells and faces of each group, each once: the copies of a cell or face lie in the layer of
  // the first one, and what they take counts for the cell or face of the mesh
  std::vector<std::size_t> cellGroup(elements.size());
  std::vector<double> cells(colors, 0.0);
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    cellGroup[cell] = groupOf(backmap.get(cell, 0).color);
    ++cells[cellGroup[cell]];
  }
  std::vector<double> faces(colors, 0.0);
  for (std::size_t face = 0; face < faults.size(); ++face) {
    const auto position = drBackmap.getDup(face, 0, 0);
    if (position.has_value()) {
      ++faces[groupOf(position->color)];
    }
  }

  MeasuredCellCosts costs;
  costs.ids.resize(elements.size());
  costs.costs.resize(elements.size());
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    costs.ids[cell] = elements[cell].globalId;
    costs.costs[cell] = cellTime[cellGroup[cell]] / cells[cellGroup[cell]];
  }

  // a face goes to the cells at it that are on this rank; a face between two ranks is computed on
  // both
  for (std::size_t face = 0; face < faults.size(); ++face) {
    const auto position = drBackmap.getDup(face, 0, 0);
    if (!position.has_value()) {
      continue;
    }
    const auto group = groupOf(position->color);
    const auto& fault = faults[face];
    const bool plus = fault.element.hasValue();
    const bool minus = fault.neighborElement.hasValue();
    const double share = plus && minus ? 0.5 : 1.0;
    const double time = share * faceTime[group] / faces[group];
    if (plus) {
      costs.costs[fault.element.value()] += time;
    }
    if (minus) {
      costs.costs[fault.neighborElement.value()] += time;
    }
  }

  if (simulatedTime > 0) {
    for (auto& cost : costs.costs) {
      cost /= simulatedTime;
    }
  }
  return costs;
}

void writeCellCosts(const std::string& file,
                    const MeasuredCellCosts& costs,
                    double simulatedTime,
                    MPI_Comm comm) {
  io::writer::file::SharedHdf5File written(file, "the measured cell costs", comm);
  written.writeRows("ids", costs.ids);
  written.writeRows("costs", costs.costs);
  // the simulated time the costs were measured over, for whoever looks at them
  written.writeAttribute("simulatedTime", simulatedTime);
}

std::vector<double> distributeCellCosts(const MeasuredCellCosts& costs,
                                        std::size_t firstCell,
                                        std::size_t count,
                                        MPI_Comm comm) {
  const auto [measuredFirst, measuredTotal] = runOf(costs.ids.size(), comm);
  const auto [first, total] = runOf(count, comm);
  if (measuredTotal != total) {
    logError() << "The measured costs are those of" << measuredTotal << "cells, but the mesh has"
               << total << "cells.";
  }

  std::vector<std::size_t> cells(count);
  std::iota(cells.begin(), cells.end(), firstCell);
  io::reader::Distributor distributor(comm);
  distributor.setup(costs.ids, cells);
  std::vector<double> result(count);
  distributor.distribute(result.data(), costs.costs.data()).complete();
  return result;
}

std::vector<double> readCellCosts(const std::string& file,
                                  std::size_t firstCell,
                                  std::size_t count,
                                  MPI_Comm comm) {
  MeasuredCellCosts costs;
  io::reader::file::Hdf5Reader reader(comm);
  reader.openFile(file);
  costs.ids = reader.readData<std::size_t>("ids");
  costs.costs = reader.readData<double>("costs");
  reader.closeFile();
  if (costs.ids.size() != costs.costs.size()) {
    logError() << "The file" << file << "holds" << costs.ids.size() << "cell ids, but"
               << costs.costs.size() << "costs.";
  }
  return distributeCellCosts(costs, firstCell, count, comm);
}

std::vector<std::size_t> constraintGroups(const std::vector<double>& shares, double minShare) {
  std::vector<std::size_t> groups(shares.size(), 0);
  std::size_t group = 0;
  double share = 0;
  for (std::size_t cluster = 0; cluster < shares.size(); ++cluster) {
    groups[cluster] = group;
    share += shares[cluster];
    if (share >= minShare && cluster + 1 < shares.size()) {
      ++group;
      share = 0;
    }
  }
  if (group > 0 && share < minShare) {
    // the last group is too small on its own
    for (auto& cluster : groups) {
      cluster = std::min(cluster, group - 1);
    }
  }
  return groups;
}

MeasuredWeights::MeasuredWeights(std::string file) : file_(std::move(file)) { readSettings(); }

MeasuredWeights::MeasuredWeights(const MeasuredCellCosts& costs) : costs_(&costs) {
  readSettings();
}

void MeasuredWeights::readSettings() {
  utils::Env env("SEISSOL_");
  // concurrent clusters wait for those of the neighbors in every step: groups by default there
  constexpr double ConcurrentClusterShare{0.1};
  // ParMETIS bounds only the ranks that cost the most in a group; with 1.05, other ranks got so
  // much less that their devices computed only 65 to 73 % of the time in the Turkey case
  constexpr double GroupImbalance{1.02};
  const bool concurrent = isDeviceOn() && useConcurrentClusters(env);
  minShare_ = env.get<double>("MEASURED_CLUSTER_SHARE", concurrent ? ConcurrentClusterShare : 0.0);
  groupImbalance_ = env.get("MEASURED_CLUSTER_IMBALANCE", GroupImbalance);
}

std::size_t MeasuredWeights::evaluateNumberOfConstraints() {
  const auto& clustering = this->clustering();
  MPI_Comm comm = seissol::Mpi::mpi.comm();
  const std::size_t count = clustering.clusterIds.size();

  // the cells of this rank are a run of those of the file
  const auto first = runOf(count, comm).first;
  if (costs_ != nullptr) {
    logInfo() << "Partition by the costs of the cells measured in the run before.";
  } else {
    logInfo() << "Partition by the costs of the cells measured in" << file_;
  }
  cellCosts_ = costs_ != nullptr ? distributeCellCosts(*costs_, first, count, comm)
                                 : readCellCosts(file_, first, count, comm);

  const auto clusters = clustering.clusterCount();
  if (!(minShare_ > 0)) {
    groups_.assign(clusters, 0);
    return 1;
  }
  // what each cluster costs, as a share of all costs
  std::vector<double> shares(clusters, 0);
  for (std::size_t cell = 0; cell < count; ++cell) {
    shares[clustering.clusterIds[cell]] += cellCosts_[cell];
  }
  Mpi::mpi.allreduceContainer(shares, MPI_SUM, comm);
  const auto sum = std::accumulate(shares.begin(), shares.end(), 0.0);
  for (auto& share : shares) {
    share = sum > 0 ? share / sum : 0;
  }
  groups_ = constraintGroups(shares, minShare_);
  const auto groupCount = groups_.back() + 1;
  logInfo() << "The partition balances each of" << groupCount
            << "groups of time clusters (SEISSOL_MEASURED_CLUSTER_SHARE =" << minShare_
            << "), to an imbalance of" << groupImbalance_ << ":";
  for (std::size_t group = 0; group < groupCount; ++group) {
    double groupShare = 0;
    std::string members;
    for (std::size_t cluster = 0; cluster < clusters; ++cluster) {
      if (groups_[cluster] == group) {
        groupShare += shares[cluster];
        members += (members.empty() ? "" : ", ") + std::to_string(cluster);
      }
    }
    logInfo() << "Group" << group << ": the clusters" << members.c_str() << "with"
              << 100 * groupShare << "% of the measured costs.";
  }
  return groupCount;
}

void MeasuredWeights::setVertexWeights() {
  const auto& clustering = this->clustering();
  MPI_Comm comm = seissol::Mpi::mpi.comm();
  const std::size_t count = clustering.clusterIds.size();
  const auto total = runOf(count, comm).second;
  const auto& costs = cellCosts_;

  // the weights sum to what those of the default model would, which ParMETIS has been taking
  ExponentialWeights reference;
  reference.build(clustering);
  std::array<double, 2> sums{0, 0};
  for (std::size_t cell = 0; cell < count; ++cell) {
    sums[0] += static_cast<double>(reference.vertexWeights()[cell]);
    sums[1] += costs[cell];
  }
  Mpi::mpi.allreduceContainer(sums, MPI_SUM, comm);
  if (!(sums[1] > 0)) {
    logError() << "The measured costs of the cells sum to" << sums[1];
  }
  const double scale = sums[0] / sums[1];

  std::array<double, 2> range{std::numeric_limits<double>::max(), 0};
  for (std::size_t cell = 0; cell < count; ++cell) {
    const auto weight = std::max(1.0, std::round(costs[cell] * scale));
    // (in the constraint of its group of clusters; zero in the others)
    vertexWeights_[ncon_ * cell + groups_[clustering.clusterIds[cell]]] =
        static_cast<std::uint64_t>(weight);
    range[0] = std::min(range[0], weight);
    range[1] = std::max(range[1], weight);
  }
  range[0] = -range[0];
  Mpi::mpi.allreduceContainer(range, MPI_MAX, comm);
  const double mean = sums[0] / static_cast<double>(total);
  logInfo() << "The weights of the cells range from" << -range[0] / mean << "to" << range[1] / mean
            << "times their mean.";
}

void MeasuredWeights::setAllowedImbalances() {
  // one constraint as for ExponentialWeights; several are harder to meet together
  constexpr double TinyLtsWeightImbalance{1.01};
  imbalances_.assign(ncon_, ncon_ == 1 ? TinyLtsWeightImbalance : groupImbalance_);
}

} // namespace seissol::initializer
