// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StateCheck.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/Bounded.h"
#include "Core/Parallel/MPI.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::writer {

namespace {

/**
 * The bound of the numbers of type `T` that count as finite. In double precision, it is below the
 * largest one: nothing physical gets there, and the energies, which take the squares of the values,
 * would cease to be finite before the values do.
 */
template <typename T>
constexpr T bound() {
  constexpr int Exponent = 100;
  if constexpr (std::numeric_limits<T>::max_exponent10 > Exponent) {
    return static_cast<T>(1e100);
  } else {
    return std::numeric_limits<T>::infinity();
  }
}

/// Whether all unknowns of a cell that computes in `Cfg` are finite, up to bound().
template <typename Cfg>
bool cellFinite(const Real<Cfg>* dofs) {
  return numerical::allBounded(dofs, tensor::Q<Cfg>::size(), bound<Real<Cfg>>());
}

/// Whether all unknowns of the cells of `layer`, which compute in `Cfg`, are finite.
template <typename Cfg>
bool layerFinite(const LTS::Layer& layer) {
  const auto* dofs = layer.var<LTS::Dofs>(Cfg());
  std::size_t broken = 0;
#if !NVHPC_AVOID_OMP
#pragma omp parallel for schedule(static) reduction(+ : broken)
#endif
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    broken += cellFinite<Cfg>(dofs[cell]) ? 0 : 1;
  }
  return broken == 0;
}

/// Marks the cells of `layer`, which compute in `Cfg`, and the simulations of the run in which any
/// of their unknowns is not finite.
template <typename Cfg>
void markBroken(const LTS::Layer& layer,
                std::vector<std::uint8_t>& cells,
                std::vector<int>& simulations) {
  const auto* dofs = layer.var<LTS::Dofs>(Cfg());
  const auto* information = layer.var<LTS::SecondaryInformation>();
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (cellFinite<Cfg>(dofs[cell])) {
      continue;
    }
    // Not all numbers count: some only fill up the vectors, and the last copy of a cell can hold
    // more simulations than the run has.
    init::Q<Cfg>::view::create(dofs[cell]).forall([&](const auto* entry, auto value) {
      const auto simulation =
          information[cell].copyId * Cfg::NumSimulations + (Cfg::NumSimulations > 1 ? entry[0] : 0);
      if (simulation < simulations.size() &&
          !numerical::allBounded(&value, 1, bound<Real<Cfg>>())) {
        simulations[simulation] = 1;
        cells[information[cell].meshId] = 1;
      }
    });
  }
}

CoordinateT centerOf(const geometry::MeshReader& mesh, std::size_t cell) {
  CoordinateT center{};
  MeshTools::center(mesh.getElements()[cell], mesh.getVertices(), center);
  return center;
}

/// A point as text, e.g. [0,1,2].
std::string print(const std::vector<double>& point) {
  std::ostringstream text;
  text << "[" << point[0] << "," << point[1] << "," << point[2] << "]";
  return text.str();
}

} // namespace

StateCheck::StateCheck(const LTS::Storage& cells,
                       const geometry::MeshReader& mesh,
                       std::size_t simulationCount)
    : cells_(&cells), mesh_(&mesh), simulationCount_(simulationCount) {}

std::optional<std::string> StateCheck::check(double time, bool onHost) {
  // whether this rank has any infinite values or NaNs, and whether it does not know
  std::vector<int> state{onHost && !finite() ? 1 : 0, onHost ? 0 : 1};
  Mpi::mpi.allreduceContainer(state, MPI_MAX);
  if (state[0] != 0) {
    const auto broken =
        onHost ? findBroken()
               : Broken{.cells = {}, .simulations = std::vector<int>(simulationCount_)};
    auto description = describe(time, broken);
    if (!description.empty()) {
      return description;
    }
  }
  if (state[1] == 0) {
    lastFinite_ = time;
  }
  return {};
}

bool StateCheck::finite() const {
  bool finite = true;
  for (const auto& layer : cells_->leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { finite = layerFinite<decltype(cfg)>(layer) && finite; });
  }
  return finite;
}

StateCheck::Broken StateCheck::findBroken() const {
  std::vector<std::uint8_t> marked(mesh_->getElements().size());
  Broken broken{.cells = {}, .simulations = std::vector<int>(simulationCount_)};
  for (const auto& layer : cells_->leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { markBroken<decltype(cfg)>(layer, marked, broken.simulations); });
  }
  for (std::size_t cell = 0; cell < marked.size(); ++cell) {
    if (marked[cell] != 0) {
      broken.cells.push_back(cell);
    }
  }
  return broken;
}

std::string StateCheck::describe(double time, const Broken& broken) const {
  const auto& elements = mesh_->getElements();

  std::vector<std::uint64_t> counts{broken.cells.size(), elements.size(), 0};
  std::vector<double> middle(Cell::Dim);
  std::vector<double> low(Cell::Dim, std::numeric_limits<double>::infinity());
  std::vector<double> high(Cell::Dim, -std::numeric_limits<double>::infinity());
  for (const auto cell : broken.cells) {
    counts[2] +=
        std::ranges::count(elements[cell].boundaries, FaceType::DynamicRupture) > 0 ? 1 : 0;
    const auto center = centerOf(*mesh_, cell);
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      middle[i] += center[i];
      low[i] = std::min(low[i], center[i]);
      high[i] = std::max(high[i], center[i]);
    }
  }
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  if (counts[0] == 0) {
    return {};
  }
  Mpi::mpi.allreduceContainer(middle, MPI_SUM);
  Mpi::mpi.allreduceContainer(low, MPI_MIN);
  Mpi::mpi.allreduceContainer(high, MPI_MAX);
  for (auto& coordinate : middle) {
    coordinate /= static_cast<double>(counts[0]);
  }

  // The cell in the middle of them. It is close to the one in which it began, from which they have
  // spread by one cell in each time step.
  double least = std::numeric_limits<double>::infinity();
  std::size_t nearest = 0;
  for (const auto cell : broken.cells) {
    const auto center = centerOf(*mesh_, cell);
    const auto distance =
        std::hypot(center[0] - middle[0], center[1] - middle[1], center[2] - middle[2]);
    if (distance < least) {
      least = distance;
      nearest = cell;
    }
  }
  const auto leastOfAll = Mpi::mpi.allreduce(least, MPI_MIN);
  const bool holds = !broken.cells.empty() && least == leastOfAll;
  const auto owner = Mpi::mpi.allreduce(holds ? Mpi::mpi.rank() : Mpi::mpi.size(), MPI_MIN);
  std::vector<std::uint64_t> cell(1);
  std::vector<double> place(Cell::Dim + 1);
  std::vector<int> group(1);
  if (Mpi::mpi.rank() == owner) {
    const auto center = centerOf(*mesh_, nearest);
    std::ranges::copy(center, place.begin());
    place[Cell::Dim] = elements[nearest].timestep;
    cell[0] = elements[nearest].globalId;
    group[0] = elements[nearest].group;
  }
  Mpi::mpi.broadcastContainer(cell, owner);
  Mpi::mpi.broadcastContainer(place, owner);
  Mpi::mpi.broadcastContainer(group, owner);

  std::ostringstream text;
  text << "Detected Inf/NaN (or values beyond 1e100) in the wave field at time " << time
       << " s: in " << counts[0] << " of " << counts[1] << " cells";
  if (counts[2] > 0) {
    text << ", " << counts[2] << " of them at a fault";
  }
  if (simulationCount_ > 1) {
    auto simulations = broken.simulations;
    Mpi::mpi.allreduceContainer(simulations, MPI_MAX);
    text << ", in the simulations";
    for (std::size_t i = 0; i < simulations.size(); ++i) {
      if (simulations[i] != 0) {
        text << " " << i;
      }
    }
  }
  text << ". Their centers lie between " << print(low) << " and " << print(high)
       << " (in m), and in their middle, around " << print(place) << ", lies the cell " << cell[0]
       << " of the mesh (group " << group[0] << ", largest stable time step " << place[Cell::Dim]
       << " s).";
  if (lastFinite_.has_value()) {
    text << " At time " << lastFinite_.value() << " s, all values were finite.";
  }
  return text.str();
}

} // namespace seissol::writer
