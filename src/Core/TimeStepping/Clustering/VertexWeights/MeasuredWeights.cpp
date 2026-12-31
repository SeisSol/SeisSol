// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MeasuredWeights.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Reader/Distribution.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/VertexWeights/LoopCosts.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredCellCosts.h"
#include "Core/TimeStepping/Clustering/VertexWeights/WeightsModels.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <hdf5.h>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

static_assert(sizeof(std::size_t) == sizeof(std::uint64_t), "the cell ids go to the file as such");

//! stops with a message, if an HDF5 call failed
template <typename T>
T checked(T status, const char* what, const std::string& file) {
  if (status < 0) {
    logError() << "Writing the measured cell costs to" << file << "failed in" << what;
  }
  return status;
}

/**
 * Where the cells of this rank start in a sequence of the cells of all ranks, one after the other;
 * and how many there are in all. Collective.
 */
std::pair<std::uint64_t, std::uint64_t> runOf(std::uint64_t count, MPI_Comm comm) {
  return {Mpi::mpi.scan(count, MPI_SUM, false, comm), Mpi::mpi.allreduce(count, MPI_SUM, comm)};
}

//! writes `data` of every rank to the dataset `name`, one rank after the other
void writeRun(hid_t file,
              const char* name,
              hid_t type,
              const void* data,
              std::uint64_t first,
              std::uint64_t count,
              std::uint64_t total,
              const std::string& fileName) {
  const hsize_t globalSize = total;
  const hid_t fileSpace = checked(H5Screate_simple(1, &globalSize, nullptr), name, fileName);
  const hsize_t localSize = count;
  const hid_t memorySpace = checked(H5Screate_simple(1, &localSize, nullptr), name, fileName);
  if (count > 0) {
    const hsize_t start = first;
    checked(H5Sselect_hyperslab(fileSpace, H5S_SELECT_SET, &start, nullptr, &localSize, nullptr),
            name,
            fileName);
  } else {
    checked(H5Sselect_none(fileSpace), name, fileName);
    checked(H5Sselect_none(memorySpace), name, fileName);
  }
  const hid_t dataset =
      checked(H5Dcreate(file, name, type, fileSpace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
              name,
              fileName);
  const hid_t transfer = checked(H5Pcreate(H5P_DATASET_XFER), name, fileName);
  checked(H5Pset_dxpl_mpio(transfer, H5FD_MPIO_COLLECTIVE), name, fileName);
  checked(H5Dwrite(dataset, type, memorySpace, fileSpace, transfer, data), name, fileName);
  checked(H5Pclose(transfer), name, fileName);
  checked(H5Dclose(dataset), name, fileName);
  checked(H5Sclose(memorySpace), name, fileName);
  checked(H5Sclose(fileSpace), name, fileName);
}

//! the loops that count: those over the cells, over the point sources in them, and over the faces
constexpr std::array Regions{"computeLocalIntegration",
                             "computeNeighboringIntegration",
                             "computePointSources",
                             "computeDynamicRupture"};
constexpr std::size_t SourceRegion = 2;
constexpr std::size_t FaceRegion = 3;

/// What the loops take by the fits to the times of all ranks, for each of the Regions in each
/// configuration. Collective.
std::vector<LoopCost> costsOfAllRanks(const std::vector<LoopCostFit>& fits, MPI_Comm comm) {
  std::vector<double> sums;
  for (const auto& fit : fits) {
    sums.insert(sums.end(), fit.sums().begin(), fit.sums().end());
  }
  Mpi::mpi.allreduceContainer(sums, MPI_SUM, comm);

  std::vector<LoopCost> costs(fits.size());
  LoopCostFit::Sums ofFit{};
  for (std::size_t i = 0; i < fits.size(); ++i) {
    std::copy_n(
        sums.begin() + static_cast<std::ptrdiff_t>(i * ofFit.size()), ofFit.size(), ofFit.begin());
    // Often, all sources of a run are in one layer, and so are the faces of a small fault. Such a
    // loop has a fixed part all the same: about that of the local integration.
    const auto localRegion = i - i % Regions.size();
    costs[i] = LoopCostFit(ofFit).cost(costs[localRegion].fixed);
  }
  return costs;
}

/// `costs`: those of costsOfAllRanks()
void logLoopCosts(const std::vector<LoopCost>& costs) {
  constexpr double Nanoseconds = 1e9;
  constexpr double Microseconds = 1e6;
  for (std::size_t config = 0; config * Regions.size() < costs.size(); ++config) {
    const auto name = configName(configValue(config));
    const auto report = [&](const char* element, const LoopCost& cost) {
      if (cost.fixed + cost.perElement > 0) {
        logInfo() << "A step of a" << element << "of" << name << "takes"
                  << Nanoseconds * cost.perElement << "ns, and one of a layer of them"
                  << Microseconds * cost.fixed << "us more.";
      }
    };
    const auto* ofConfig = &costs[config * Regions.size()];
    LoopCost cells;
    std::for_each_n(ofConfig, SourceRegion, [&](const LoopCost& cost) {
      cells.fixed += cost.fixed;
      cells.perElement += cost.perElement;
    });
    report("cell", cells);
    report("point source", ofConfig[SourceRegion]);
    report("fault face", ofConfig[FaceRegion]);
  }
}

} // namespace

std::optional<MeasuredCellCosts> measureCellCosts(const LoopStatistics& statistics,
                                                  const LTS::Storage& ltsStorage,
                                                  const LTS::Backmap& backmap,
                                                  const initializer::StorageBackmap<1>& drBackmap,
                                                  const geometry::MeshReader& meshReader,
                                                  double simulatedTime,
                                                  MPI_Comm comm) {
  std::array<unsigned, Regions.size()> regions{};
  std::ranges::transform(
      Regions, regions.begin(), [&](const char* name) { return statistics.getRegion(name); });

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
  const auto forLoops = [&](const auto& function) {
    for (std::size_t color = 0; color < colors; ++color) {
      const auto identifier = ltsStorage.layer(color).getIdentifier();
      if (identifier.halo != HaloType::Ghost) {
        for (std::size_t region = 0; region < regions.size(); ++region) {
          const auto kind = regions.size() * identifier.config + region;
          function(color, region, kind, statistics.layerLoops(regions[region], color));
        }
      }
    }
  };

  // what the loops of a region over the layers of a configuration take in general, on all ranks
  std::vector<LoopCostFit> fits(regions.size() * builtConfigCount());
  double measured = 0;
  forLoops([&](std::size_t /*color*/, std::size_t /*region*/, std::size_t kind, const auto& loops) {
    fits[kind].add(static_cast<double>(loops.iterations), loops.time);
    measured += loops.time;
  });
  const int timed = Mpi::mpi.allreduce(measured > 0 ? 1 : 0, MPI_MIN, comm);
  if (timed == 0) {
    return {};
  }
  const auto loopCosts = costsOfAllRanks(fits, comm);
  logLoopCosts(loopCosts);

  std::vector<LoopTime> cellLoops(colors);
  std::vector<LoopTime> faceLoops(colors);
  forLoops([&](std::size_t color, std::size_t region, std::size_t kind, const auto& loops) {
    auto& group = region == FaceRegion ? faceLoops[groupOf(color)] : cellLoops[groupOf(color)];
    group.add(static_cast<double>(loops.loops),
              loops.time,
              static_cast<double>(loops.iterations),
              loopCosts[kind]);
  });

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

  // per element of each group: the time, and the fixed part of it
  const auto perElement = [&](const std::vector<LoopTime>& loops,
                              const std::vector<double>& counts) {
    std::vector<std::pair<double, double>> times(colors);
    for (std::size_t group = 0; group < colors; ++group) {
      if (counts[group] > 0) {
        const auto& time = loops[group];
        times[group] = {time.total() / counts[group],
                        (time.total() - time.ofElements()) / counts[group]};
      }
    }
    return times;
  };
  const auto cellTimes = perElement(cellLoops, cells);
  const auto faceTimes = perElement(faceLoops, faces);

  MeasuredCellCosts costs;
  costs.ids.resize(elements.size());
  costs.costs.resize(elements.size());
  costs.fixedCosts.resize(elements.size());
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    costs.ids[cell] = elements[cell].globalId;
    std::tie(costs.costs[cell], costs.fixedCosts[cell]) = cellTimes[cellGroup[cell]];
  }

  // a face goes to the cells at it that are on this rank; a face between two ranks is computed on
  // both
  for (std::size_t face = 0; face < faults.size(); ++face) {
    const auto position = drBackmap.getDup(face, 0, 0);
    if (!position.has_value()) {
      continue;
    }
    const auto& [time, fixedTime] = faceTimes[groupOf(position->color)];
    const auto& fault = faults[face];
    const bool plus = fault.element.hasValue();
    const bool minus = fault.neighborElement.hasValue();
    const double share = plus && minus ? 0.5 : 1.0;
    for (const auto& side : {fault.element, fault.neighborElement}) {
      if (side.hasValue()) {
        costs.costs[side.value()] += share * time;
        costs.fixedCosts[side.value()] += share * fixedTime;
      }
    }
  }

  if (simulatedTime > 0) {
    for (std::size_t cell = 0; cell < elements.size(); ++cell) {
      costs.costs[cell] /= simulatedTime;
      costs.fixedCosts[cell] /= simulatedTime;
    }
  }
  return costs;
}

void writeCellCosts(const std::string& file,
                    const MeasuredCellCosts& costs,
                    double simulatedTime,
                    MPI_Comm comm) {
  const auto [first, total] = runOf(costs.ids.size(), comm);

  const hid_t access = checked(H5Pcreate(H5P_FILE_ACCESS), "H5Pcreate", file);
  checked(H5Pset_fapl_mpio(access, comm, MPI_INFO_NULL), "H5Pset_fapl_mpio", file);
  const hid_t h5file =
      checked(H5Fcreate(file.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access), "H5Fcreate", file);
  checked(H5Pclose(access), "H5Pclose", file);

  writeRun(
      h5file, "ids", H5T_NATIVE_UINT64, costs.ids.data(), first, costs.ids.size(), total, file);
  writeRun(h5file,
           "costs",
           H5T_NATIVE_DOUBLE,
           costs.costs.data(),
           first,
           costs.costs.size(),
           total,
           file);
  writeRun(h5file,
           "fixedcosts",
           H5T_NATIVE_DOUBLE,
           costs.fixedCosts.data(),
           first,
           costs.fixedCosts.size(),
           total,
           file);

  // the simulated time the costs were measured over, for whoever looks at them
  const hid_t scalar = checked(H5Screate(H5S_SCALAR), "H5Screate", file);
  const hid_t attribute = checked(
      H5Acreate(h5file, "simulatedTime", H5T_NATIVE_DOUBLE, scalar, H5P_DEFAULT, H5P_DEFAULT),
      "H5Acreate",
      file);
  checked(H5Awrite(attribute, H5T_NATIVE_DOUBLE, &simulatedTime), "H5Awrite", file);
  checked(H5Aclose(attribute), "H5Aclose", file);
  checked(H5Sclose(scalar), "H5Sclose", file);
  checked(H5Fclose(h5file), "H5Fclose", file);
}

std::vector<double> distributeCellCosts(const MeasuredCellCosts& costs,
                                        std::size_t firstCell,
                                        std::size_t count,
                                        bool withFixedCosts,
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
  auto wanted = costs.costs;
  if (!withFixedCosts) {
    std::ranges::transform(wanted, costs.fixedCosts, wanted.begin(), std::minus<>());
  }
  std::vector<double> result(count);
  distributor.distribute(result.data(), wanted.data()).complete();
  return result;
}

std::vector<double> readCellCosts(const std::string& file,
                                  std::size_t firstCell,
                                  std::size_t count,
                                  bool withFixedCosts,
                                  MPI_Comm comm) {
  MeasuredCellCosts costs;
  io::reader::file::Hdf5Reader reader(comm);
  reader.openFile(file);
  costs.ids = reader.readData<std::size_t>("ids");
  costs.costs = reader.readData<double>("costs");
  costs.fixedCosts.resize(costs.costs.size());
  if (!withFixedCosts) {
    if (reader.hasEntry("fixedcosts")) {
      costs.fixedCosts = reader.readData<double>("fixedcosts");
    } else {
      logWarning()
          << "The file" << file
          << "does not say which part of a cost is a share of the fixed costs of the loops, "
             "as an older version wrote it. So the cells count with all of their costs.";
    }
  }
  reader.closeFile();
  if (costs.ids.size() != costs.costs.size() || costs.ids.size() != costs.fixedCosts.size()) {
    logError() << "The file" << file << "holds" << costs.ids.size() << "cell ids, but"
               << costs.costs.size() << "costs and" << costs.fixedCosts.size() << "fixed ones.";
  }
  return distributeCellCosts(costs, firstCell, count, withFixedCosts, comm);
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
  // while the loops over a few cells take their fixed time there, the device computes others
  withFixedCosts_ = !concurrent;
  minShare_ = env.get<double>("MEASURED_CLUSTER_SHARE", concurrent ? ConcurrentClusterShare : 0.0);
  groupImbalance_ = env.get("MEASURED_CLUSTER_IMBALANCE", GroupImbalance);
}

std::size_t MeasuredWeights::evaluateNumberOfConstraints() {
  const auto& clustering = this->clustering();
  MPI_Comm comm = seissol::Mpi::mpi.comm();
  const std::size_t count = clustering.clusterIds.size();

  // the cells of this rank are a run of those of the file
  const auto first = runOf(count, comm).first;
  const std::string which = withFixedCosts_ ? "." : "(without the fixed costs of the loops).";
  if (costs_ != nullptr) {
    logInfo() << "Partition by the costs of the cells measured in the run before" << which.c_str();
  } else {
    logInfo() << "Partition by the costs of the cells measured in" << file_ << which.c_str();
  }
  cellCosts_ = costs_ != nullptr ? distributeCellCosts(*costs_, first, count, withFixedCosts_, comm)
                                 : readCellCosts(file_, first, count, withFixedCosts_, comm);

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
