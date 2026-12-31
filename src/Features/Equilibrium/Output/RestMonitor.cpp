// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RestMonitor.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "Features/Equilibrium/Solver/Damping.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/CellStresses.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::equilibrium {

using initializer::CellStresses;

namespace {

constexpr double Mega = 1e6;

/// The means over a cell of its basis functions of the order `order`.
std::vector<double> basisMeans(std::size_t order) {
  const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(order);
  const double volume = std::accumulate(weights.begin(), weights.end(), 0.0);
  std::vector<double> means(basis_function::basisFunctionsForOrder(order));
  for (std::size_t i = 0; i < points.size(); ++i) {
    const basis_function::SampledBasisFunctions<double> basis(
        static_cast<std::uint32_t>(order), points[i][0], points[i][1], points[i][2]);
    for (std::size_t function = 0; function < means.size(); ++function) {
      means[function] += weights[i] / volume * basis.data()[function];
    }
  }
  return means;
}

/// What a look at the cells found, each the largest among them.
struct Look {
  /// how far a component of the mean stress of a cell of rock went since the last look [Pa]
  double rockChange{0};
  /// the same for the pressure of a fluid [Pa]
  double fluidChange{0};
  /// the mean velocity of a cell of rock times its density [kg / (m^2 s)]
  double rockMotion{0};
};

/// Looks at the cells of `layer`, whose mean stresses were `means` at the last look (six for each
/// cell of the mesh), and updates these.
template <typename Cfg>
Look lookAt(const LTS::Layer& layer, std::vector<double>& means) {
  using Material = model::MaterialOf<Cfg>;
  static_assert(Material::VelocityOffset <= CellStresses::Components);
  const auto basis = basisMeans(Cfg::ConvergenceOrder);
  const auto* dofs = layer.var<LTS::Dofs>(Cfg());
  const auto* materials = layer.var<LTS::Material>();
  const auto* information = layer.var<LTS::SecondaryInformation>();
  double rockChange = 0;
  double fluidChange = 0;
  double rockMotion = 0;
#pragma omp parallel for schedule(static) reduction(max : rockChange, fluidChange, rockMotion)
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (information[cell].copyId != 0) {
      continue;
    }
    auto view = init::Q<Cfg>::view::create(dofs[cell]);
    auto unknowns = multisim::simtensor<Cfg>(view, 0);
    const auto mean = [&](std::size_t quantity) {
      double sum = 0;
      for (std::size_t function = 0; function < basis.size(); ++function) {
        sum += basis[function] * static_cast<double>(unknowns(function, quantity));
      }
      return sum;
    };
    double change = 0;
    for (std::size_t i = 0; i < Material::VelocityOffset; ++i) {
      auto& last = means[information[cell].meshId * CellStresses::Components + i];
      const double now = mean(i);
      change = std::max(change, std::abs(now - last));
      last = now;
    }
    const auto& material = *materials[cell].local;
    if (material.getMuBar() > 0) {
      rockChange = std::max(rockChange, change);
      const double velocity = std::hypot(mean(Material::VelocityOffset),
                                         mean(Material::VelocityOffset + 1),
                                         mean(Material::VelocityOffset + 2));
      rockMotion = std::max(rockMotion, material.getDensity() * velocity);
    } else {
      fluidChange = std::max(fluidChange, change);
    }
  }
  return {.rockChange = rockChange, .fluidChange = fluidChange, .rockMotion = rockMotion};
}

/// Copies the stresses of the cells of `layer` to their places in the mesh in `stresses`.
template <typename Cfg>
void copyStresses(const LTS::Layer& layer, CellStresses& stresses) {
  using Material = model::MaterialOf<Cfg>;
  const auto functions = basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder);
  const auto rowSize = stresses.functions();
  const auto* dofs = layer.var<LTS::Dofs>(Cfg());
  const auto* information = layer.var<LTS::SecondaryInformation>();
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (information[cell].copyId != 0) {
      continue;
    }
    auto view = init::Q<Cfg>::view::create(dofs[cell]);
    auto unknowns = multisim::simtensor<Cfg>(view, 0);
    const auto first = information[cell].meshId * CellStresses::Components;
    for (std::size_t i = 0; i < CellStresses::Components; ++i) {
      // a fluid has the same stress in all directions, and no shear stress
      const bool scalar = Material::VelocityOffset < CellStresses::Components;
      if (scalar && i >= Cell::Dim) {
        continue;
      }
      for (std::size_t function = 0; function < functions; ++function) {
        stresses.coefficients[(first + i) * rowSize + function] =
            static_cast<double>(unknowns(function, scalar ? 0 : i));
      }
    }
  }
}

} // namespace

void Fading::add(double change) {
  std::ranges::rotate(changes_, changes_.end() - 1);
  changes_[0] = change;
  ++intervals_;
}

std::optional<double> Fading::steadyFactor() const {
  constexpr double Tolerance = 0.04;
  if (intervals_ < Needed || changes_[1] == 0 || changes_[2] == 0) {
    return {};
  }
  const double factor = changes_[0] / changes_[1];
  if (std::abs(factor - changes_[1] / changes_[2]) > Tolerance) {
    return {};
  }
  return factor;
}

RestMonitor::RestMonitor(Settings settings,
                         const LTS::Storage& cells,
                         const geometry::MeshReader& mesh)
    : settings_(std::move(settings)), cells_(cells), mesh_(mesh),
      means_(mesh.getElements().size() * CellStresses::Components) {
  setSyncInterval(settings_.interval);
}

initializer::HostData RestMonitor::hostData() const {
  initializer::HostData data;
  data.add<LTS::Dofs>(cells_);
  return data;
}

void RestMonitor::simulationStart(std::optional<double> /*checkpointTime*/) {
  for (const auto& layer : cells_.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { lookAt<decltype(cfg)>(layer, means_); });
  }
}

void RestMonitor::syncPoint(double currentTime) {
  // the end of the run calls every module once more
  constexpr double Whole = 0.99;
  if (currentTime - lastTime_ < Whole * settings_.interval) {
    return;
  }
  lastTime_ = currentTime;

  std::array<double, 3> largest{};
  for (const auto& layer : cells_.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      const auto look = lookAt<decltype(cfg)>(layer, means_);
      largest = {std::max(largest[0], look.rockChange),
                 std::max(largest[1], look.fluidChange),
                 std::max(largest[2], look.rockMotion)};
    });
  }
  Mpi::mpi.allreduceContainer(largest, MPI_MAX);
  const auto [rockChange, fluidChange, rockMotion] = largest;

  // What the stress of the rock does not carry of its weight, the damping does. (The change of the
  // stress would be no measure: where the cells do not hold a stress in balance exactly, the jumps
  // at their faces let it go on to change a little, from one that is in balance to the next. In a
  // fluid, it is one, as it goes to the hydrostatic pressure only; and where its density differs
  // sideways, it turns over all the time, under a pressure that does not change any more.)
  const double carried = settings_.damping * rockMotion * settings_.reach;
  fading_.add(rockChange);
  state_.time = currentTime;
  state_.remaining = std::max(carried, fluidChange);
  // twice in a row: an oscillation that turns around does not move either
  const bool calm = state_.remaining <= settings_.tolerance;
  state_.atRest = calm && calm_;
  calm_ = calm;
  logInfo() << "The stress lacks up to" << state_.remaining / Mega
            << "MPa of what carries the weight (tolerance:" << settings_.tolerance / Mega
            << "MPa); it changed by up to" << std::max(rockChange, fluidChange) / Mega
            << "MPa in the last" << settings_.interval << "s.";
  if (state_.atRest) {
    logInfo() << "The stress is at rest.";
    settings_.stop();
  } else if (settings_.setDamping) {
    adaptDamping(rockChange, carried);
  }
}

void RestMonitor::adaptDamping(double change, double carried) {
  const auto factor = fading_.steadyFactor();
  if (!factor.has_value()) {
    return;
  }
  const auto frequency = frequencyOfCreep(factor.value(), settings_.interval, settings_.damping);
  if (!frequency.has_value()) {
    return;
  }
  // An oscillation of this frequency changes the stress, from one look to the next, by the share
  // frequency / damping of what the damping carries. By far more, it is no motion that changes it
  // (see syncPoint()).
  constexpr double Margin = 3;
  if (change > Margin * frequency.value() / settings_.damping * carried) {
    return;
  }
  // (a small change would not make up for the looks it takes until the stress fades steadily again)
  constexpr double Worthwhile = 0.8;
  const double damping = criticalDamping(frequency.value());
  if (damping < Worthwhile * settings_.damping) {
    logInfo() << "The stress creeps towards its rest, so that the motion fades at" << damping
              << "1/s from now on.";
    settings_.damping = damping;
    settings_.setDamping(damping);
    fading_.restart();
  }
}

CellStresses RestMonitor::stresses() const {
  const auto& elements = mesh_.getElements();
  const auto& vertices = mesh_.getVertices();
  CellStresses stresses;
  for (const auto config : cells_.configs()) {
    stresses.order = std::max(stresses.order, dispatchConfig(config, [](auto cfg) -> std::size_t {
                                return decltype(cfg)::ConvergenceOrder;
                              }));
  }
  stresses.effective = settings_.pressure.given();
  stresses.ids.reserve(elements.size());
  stresses.corners.reserve(elements.size() * Cell::NumVertices * Cell::Dim);
  for (const auto& element : elements) {
    stresses.ids.push_back(element.globalId);
    for (const auto vertex : element.vertices) {
      const auto& corner = vertices[vertex].coords;
      stresses.corners.insert(stresses.corners.end(), corner.begin(), corner.end());
    }
  }
  const auto functions = stresses.functions();
  stresses.coefficients.resize(elements.size() * CellStresses::Components * functions);
  for (const auto& layer : cells_.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { copyStresses<decltype(cfg)>(layer, stresses); });
  }
  if (stresses.effective) {
    // what the pressure in the pores takes of the whole stress is not the stress of the rock
    const auto pressureFunctions = settings_.pressure.functions;
    stresses.pressure.resize(elements.size() * functions);
    for (std::size_t cell = 0; cell < elements.size(); ++cell) {
      const auto* pressure = settings_.pressure.of(cell);
      std::copy_n(pressure, pressureFunctions, &stresses.pressure[cell * functions]);
      for (std::size_t i = 0; i < Cell::Dim; ++i) {
        for (std::size_t function = 0; function < pressureFunctions; ++function) {
          stresses.coefficients[(cell * CellStresses::Components + i) * functions + function] +=
              pressure[function];
        }
      }
    }
  }
  return stresses;
}

void RestMonitor::simulationEnd() {
  const auto found = stresses();
  const bool finite = std::ranges::all_of(
      found.coefficients, [](double coefficient) { return std::isfinite(coefficient); });
  if (Mpi::mpi.allreduce(finite ? 1 : 0, MPI_MIN) == 0) {
    // the waves blew up; the check of the state, which ends the run for that, says so
    return;
  }
  bool single = true;
  for (const auto config : cells_.configs()) {
    single = single && dispatchConfig(config, [](auto cfg) {
               return std::is_same_v<Real<decltype(cfg)>, float>;
             });
  }
  initializer::writeCellStresses(settings_.file, found, state_, single, Mpi::mpi.comm());
  if (state_.atRest) {
    logInfo() << "The stress in equilibrium went to" << settings_.file;
    return;
  }
  Mpi::mpi.leaveErrorToFirstRank();
  logError()
      << "The stress was not at rest at the end of the pre-run: it may lack up to"
      << state_.remaining / Mega
      << "MPa of what carries the weight (tolerance:" << settings_.tolerance / Mega
      << "MPa). Give the pre-run more time (equilibrium.maximumtime). The stress so far is in"
      << settings_.file << ", which a run does not take.";
}

} // namespace seissol::equilibrium
