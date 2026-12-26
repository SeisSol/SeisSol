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
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"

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
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

Eigen::Vector3d centerOf(const CellToVertexArray& cells, std::size_t cell) {
  const auto vertices = cells.elementCoordinates(cell);
  return (vertices[0] + vertices[1] + vertices[2] + vertices[3]) / 4;
}

/// The speed of the slowest waves at the center of each cell, over the materials of all `files`:
/// of the S waves, or of the P waves of a material without those.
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
      const double shear = materials[cell].getSWaveSpeed();
      speeds[cell] = std::min(speeds[cell], shear > 0 ? shear : materials[cell].getMaxWaveSpeed());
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
  std::vector<int> counts(mpi.size());
  const int count = static_cast<int>(own.size());
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, mpi.comm());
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

double largestWaveNumber(std::size_t order) {
  // in cells of the length h with the degree p, a wave of the wave number k decays along x as
  // exp(-k x (p! / (2p + 1)!)^2 (k h)^(2p + 1) / 2)
  const auto degree = static_cast<double>(order) - 1;
  constexpr double Loss = 0.05;
  constexpr double Wavelengths = 50;
  constexpr double EdgeToLength = 1.37;
  const double factorials = std::lgamma(2 * degree + 2) - std::lgamma(degree + 1);
  return EdgeToLength *
         std::exp((std::log(Loss / (Wavelengths * M_PI)) + 2 * factorials) / (2 * degree + 1));
}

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
    if (ofConfig.empty() || runConfigs.lowerConfigs(config).empty()) {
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
    const auto vertices = cells.elementCoordinates(cell);
    for (std::size_t i = 0; i < vertices.size(); ++i) {
      for (std::size_t j = 0; j < i; ++j) {
        edges[cell] = std::max(edges[cell], (vertices[i] - vertices[j]).norm());
      }
    }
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
            << "of their wavelengths:";
  for (const auto config : configs) {
    // how many cells keep the order, and how many take each lower one
    const auto lower = runConfigs.lowerConfigs(config);
    std::vector<std::size_t> counts(lower.size() + 1, 0);
    for (const auto cell : cellsOfConfig[config]) {
      const double waveNumber = 2 * M_PI * rule.frequency / speeds[cell];
      const auto enough = std::ranges::find_if(lower, [&](ConfigId id) {
        return waveNumber * edges[cell] <= largestWaveNumber(configValue(id).convergenceOrder);
      });
      if (close[cell] == 0 && enough != lower.end()) {
        chosen[cell] = static_cast<std::uint8_t>(configValue(*enough).convergenceOrder);
        ++counts[enough - lower.begin()];
      } else {
        ++counts.back();
      }
    }
    Mpi::mpi.allreduceContainer(counts, MPI_SUM);
    const auto all = std::accumulate(counts.begin(), counts.end(), std::size_t{0});
    if (lower.empty() || all == 0) {
      continue;
    }
    std::string text;
    for (std::size_t i = 0; i < lower.size(); ++i) {
      text += (i == 0 ? " " : ", ") + std::to_string(counts[i]) + " in order " +
              std::to_string(configValue(lower[i]).convergenceOrder);
    }
    logInfo() << "Of the" << all << "cells of" << configName(configValue(config)).c_str()
              << "compute" << text.c_str();
  }
  return chosen;
}

} // namespace seissol::initializer
