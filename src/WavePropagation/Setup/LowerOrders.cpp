// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LowerOrders.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/Resolution.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <mpi.h>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

Eigen::Vector3d centerOf(const CellToVertexArray& cells, std::size_t cell) {
  const auto vertices = cells.elementCoordinates(cell);
  return (vertices[0] + vertices[1] + vertices[2] + vertices[3]) / 4;
}

/// The speed of the slowest waves at the center of each cell, over the materials of all `files`.
template <typename MaterialT>
std::vector<double> slowestWaves(const CellToVertexArray& cells,
                                 const std::vector<std::string>& files,
                                 const data::ModelLoader& models) {
  std::vector<double> speeds(cells.size, std::numeric_limits<double>::infinity());
  const ElementBarycenterGenerator centers(cells);
  for (const auto& file : files) {
    std::vector<MaterialT> materials(cells.size);
    MaterialParameterDB<MaterialT> database;
    database.setMaterialVector(&materials);
    database.evaluate(*models(file, {"x", "y", "z"}), centers);
    for (std::size_t cell = 0; cell < cells.size; ++cell) {
      speeds[cell] = std::min(speeds[cell], slowestWaveSpeed(materials[cell]));
    }
  }
  return speeds;
}

/// Whether each cell is at a fault, or its center closer than its entry of `distances` to the
/// center of a cell of any rank that is. The latter count to a twentieth of the largest distance:
/// the ranks exchange which boxes of that width have one in them.
std::vector<std::uint8_t> closeToFault(const CellToVertexArray& cells,
                                       const std::vector<double>& distances) {
  std::vector<std::uint8_t> close(cells.size, 0);
  const auto& mpi = Mpi::mpi;
  const double largest =
      mpi.allreduce(distances.empty() ? 0.0 : *std::ranges::max_element(distances), MPI_MAX);
  const double width = largest / 20;

  using Box = std::array<std::int64_t, Cell::Dim>;
  const auto boxOf = [](const Eigen::Vector3d& point, double boxWidth) {
    Box box{};
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      box[d] = static_cast<std::int64_t>(std::floor(point(d) / boxWidth));
    }
    return box;
  };

  std::set<Box> atFault;
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    if (cells.atFault && cells.atFault(cell)) {
      close[cell] = 1;
      if (largest > 0) {
        atFault.insert(boxOf(centerOf(cells, cell), width));
      }
    }
  }

  std::vector<std::int64_t> own;
  for (const auto& box : atFault) {
    own.insert(own.end(), box.begin(), box.end());
  }
  const int count = static_cast<int>(own.size());
  const std::vector<int> counts = mpi.allgather(count);
  std::vector<int> offsets(mpi.size());
  std::exclusive_scan(counts.begin(), counts.end(), offsets.begin(), 0);
  std::vector<std::int64_t> all(offsets.back() + counts.back());
  MPI_Allgatherv(own.data(),
                 count,
                 MPI_INT64_T,
                 all.data(),
                 counts.data(),
                 offsets.data(),
                 MPI_INT64_T,
                 mpi.comm());

  // sorted into boxes as wide as the largest distance, so that a cell only looks at those next to
  // its own
  std::map<Box, std::vector<Eigen::Vector3d>> points;
  for (std::size_t i = 0; i < all.size(); i += Cell::Dim) {
    Eigen::Vector3d point;
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      point(d) = (static_cast<double>(all[i + d]) + 0.5) * width;
    }
    points[boxOf(point, largest)].push_back(point);
  }
  if (points.empty()) {
    return close;
  }
#pragma omp parallel for schedule(dynamic, 1024)
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    const Eigen::Vector3d center = centerOf(cells, cell);
    const auto box = boxOf(center, largest);
    const double squared = distances[cell] * distances[cell];
    for (int i = 0; i < 27 && close[cell] == 0; ++i) {
      const auto found =
          points.find(Box{box[0] + i % 3 - 1, box[1] + i / 3 % 3 - 1, box[2] + i / 9 - 1});
      if (found != points.end() && std::ranges::any_of(found->second, [&](const auto& point) {
            return (center - point).squaredNorm() < squared;
          })) {
        close[cell] = 1;
      }
    }
  }
  return close;
}

} // namespace

std::vector<std::uint8_t> chooseLowerOrders(const CellToVertexArray& cells,
                                            const parameters::RunConfigs& runConfigs,
                                            const std::vector<std::string>& materialFileNames,
                                            const data::ModelLoader& models) {
  const auto& rule = runConfigs.lowerOrders;
  const parameters::SimulationFiles materialFiles(materialFileNames);

  // the cells of each configuration that has lower ones, and their slowest waves
  const auto configs = runConfigs.configs();
  std::vector<std::vector<std::size_t>> cellsOfConfig(builtConfigCount());
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    cellsOfConfig[runConfigs.configOfGroup(cells.elementGroups(cell))].push_back(cell);
  }
  std::vector<double> speeds(cells.size, 0.0);
  for (const auto config : configs) {
    const auto& ofConfig = cellsOfConfig[config];
    // a rank without such cells asks for no point, but it opens the models as the others do: ASAGI
    // opens a file on all ranks together where it shares the data among them
    if (runConfigs.lowerConfigs(config).empty() ||
        !Mpi::mpi.allreduce(!ofConfig.empty(), MPI_LOR)) {
      continue;
    }
    dispatchConfig(config, [&](auto cfg) {
      const auto slowest = slowestWaves<model::MaterialOf<decltype(cfg)>>(
          CellToVertexArray::subset(cells, ofConfig), materialFiles.files, models);
      for (std::size_t i = 0; i < ofConfig.size(); ++i) {
        speeds[ofConfig[i]] = slowest[i];
      }
    });
  }

  std::vector<double> edges(cells.size, 0.0);
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    edges[cell] = longestEdge(cells, cell);
  }
  if (cells.averageOverNeighbors) {
    cells.averageOverNeighbors(edges);
  }

  std::vector<double> distances(cells.size);
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    distances[cell] = rule.faultWavelengths * speeds[cell] / rule.frequency;
  }
  const auto close = closeToFault(cells, distances);

  std::vector<std::uint8_t> chosen(cells.size, 0);
  logInfo() << "The cells compute in the lowest order that resolves waves of" << rule.frequency
            << "Hz, but for those closer to a fault than" << rule.faultWavelengths
            << "of their wavelengths.";
  for (const auto config : configs) {
    const auto lower = runConfigs.lowerConfigs(config);
    for (const auto cell : cellsOfConfig[config]) {
      const auto enough = std::ranges::find_if(lower, [&](ConfigId id) {
        return rule.frequency <=
               resolvedFrequency(configValue(id).convergenceOrder, speeds[cell], edges[cell]);
      });
      if (close[cell] == 0 && enough != lower.end()) {
        chosen[cell] = static_cast<std::uint8_t>(configValue(*enough).convergenceOrder);
      }
    }
  }
  return chosen;
}

std::vector<std::size_t>
    lowerOrdersForTimestep(const CellToVertexArray& cells,
                           const parameters::RunConfigs& runConfigs,
                           const parameters::TimeSteppingParameters& timeStepping,
                           const std::vector<double>& timesteps,
                           std::vector<std::uint8_t>& lowerOrders) {
  // no time step is longer than the largest one that the parameters allow
  const auto bound = std::min(runConfigs.lowerOrders.timestep, timeStepping.maxTimestepWidth);

  // by the mesh group and the order so far of a cell: the lower orders it may take, the lowest one
  // first, and how much longer its time step is in each. The order in which it computes changes
  // the time step of every cell by the same factor.
  struct Choice {
    std::size_t order;
    double factor;
  };
  std::map<std::pair<int, std::uint8_t>, std::vector<Choice>> choices;
  const auto timestepIn = [&](std::size_t order) {
    const std::array<Eigen::Vector3d, Cell::NumVertices> reference{Eigen::Vector3d::Zero(),
                                                                   Eigen::Vector3d::UnitX(),
                                                                   Eigen::Vector3d::UnitY(),
                                                                   Eigen::Vector3d::UnitZ()};
    return computeCellTimestep(
        reference, 1.0, timeStepping.cfl, std::numeric_limits<double>::max(), order);
  };
  const auto orderOf = [&](int group, std::uint8_t lowerOrder) -> std::size_t {
    return lowerOrder == 0 ? configValue(runConfigs.configOfGroup(group)).convergenceOrder
                           : lowerOrder;
  };
  const auto choicesOf = [&](std::size_t cell) -> const std::vector<Choice>& {
    const auto group = cells.elementGroups(cell);
    const auto [found, added] = choices.try_emplace({group, lowerOrders[cell]});
    if (added) {
      const auto current = orderOf(group, lowerOrders[cell]);
      for (const auto lower : runConfigs.lowerConfigs(runConfigs.configOfGroup(group))) {
        const auto order = configValue(lower).convergenceOrder;
        if (order < current) {
          found->second.push_back(
              Choice{.order = order, .factor = timestepIn(order) / timestepIn(current)});
        }
      }
    }
    return found->second;
  };

  // the order for each cell that has to lower it, and else more than any
  constexpr std::size_t Keep = std::numeric_limits<std::uint8_t>::max();
  std::vector<std::size_t> wanted(cells.size, Keep);
  std::size_t below = 0;
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    if (timesteps[cell] < bound) {
      ++below;
      const auto& possible = choicesOf(cell);
      const auto highest =
          std::ranges::find_if(possible.rbegin(), possible.rend(), [&](const Choice& choice) {
            return timesteps[cell] * choice.factor >= bound;
          });
      if (!possible.empty()) {
        wanted[cell] = highest == possible.rend() ? possible.front().order : highest->order;
      }
    }
  }
  if (cells.smallestAcrossFaults) {
    cells.smallestAcrossFaults(wanted);
  }

  std::vector<std::size_t> changed;
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    // the cell on the other side of a fault may have an order that this one cannot take
    if (wanted[cell] != Keep && std::ranges::any_of(choicesOf(cell), [&](const Choice& choice) {
          return choice.order == wanted[cell];
        })) {
      lowerOrders[cell] = static_cast<std::uint8_t>(wanted[cell]);
      changed.push_back(cell);
    }
  }
  logInfo() << "The time step of" << Mpi::mpi.allreduce(below, MPI_SUM) << "cells is shorter than"
            << runConfigs.lowerOrders.timestep
            << "s in their orders:" << Mpi::mpi.allreduce(changed.size(), MPI_SUM)
            << "cells take a lower one, with those across a fault from them.";
  return changed;
}

void reportLowerOrders(const CellToVertexArray& cells,
                       const parameters::RunConfigs& runConfigs,
                       const std::vector<std::uint8_t>& lowerOrders) {
  for (const auto config : runConfigs.configs()) {
    const auto lower = runConfigs.lowerConfigs(config);
    if (lower.empty()) {
      continue;
    }
    // how many cells take each lower order, and how many cells there are
    std::vector<std::size_t> counts(lower.size() + 1, 0);
    for (std::size_t cell = 0; cell < cells.size; ++cell) {
      if (runConfigs.configOfGroup(cells.elementGroups(cell)) == config) {
        ++counts.back();
        for (std::size_t i = 0; i < lower.size(); ++i) {
          counts[i] += configValue(lower[i]).convergenceOrder == lowerOrders[cell] ? 1 : 0;
        }
      }
    }
    Mpi::mpi.allreduceContainer(counts, MPI_SUM);
    if (counts.back() == 0) {
      continue;
    }
    std::string text;
    for (std::size_t i = 0; i < lower.size(); ++i) {
      text += (i == 0 ? " " : ", ") + std::to_string(counts[i]) + " in order " +
              std::to_string(configValue(lower[i]).convergenceOrder);
    }
    logInfo() << "Of the" << counts.back() << "cells of" << configName(configValue(config)).c_str()
              << "compute" << text.c_str();
  }
}

} // namespace seissol::initializer
