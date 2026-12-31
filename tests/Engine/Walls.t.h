// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_ENGINE_WALLS_T_H_
#define SEISSOL_TESTS_ENGINE_WALLS_T_H_

// The walls that can close a simulation: what they hold while nothing changes, and the waves
// between two of them, which are known exactly.

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Numerical/Transformation.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Engine.t.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/BoxSimulation.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mpi.h>
#include <type_traits>
#include <utils/env.h>
#include <vector>

namespace seissol::unit_test {

namespace walltest {

/// The state of the medium at a point.
struct State {
  Eigen::Matrix3d stress{Eigen::Matrix3d::Zero()};
  Eigen::Vector3d velocity{Eigen::Vector3d::Zero()};
};

/// The first quantities of the material `MaterialT` in the state `state`, of which a fluid only
/// has the first stress.
template <typename MaterialT>
std::vector<double> quantitiesOf(const State& state) {
  const auto& stress = state.stress;
  const std::array<double, 6> stresses{
      stress(0, 0), stress(1, 1), stress(2, 2), stress(0, 1), stress(1, 2), stress(0, 2)};
  std::vector<double> quantities(stresses.begin(), stresses.begin() + MaterialT::VelocityOffset);
  quantities.insert(quantities.end(), state.velocity.begin(), state.velocity.end());
  return quantities;
}

/// How far the simulation in the configuration `Cfg` between the ends `ends` gets away from the
/// state `state` at most, over two time steps of its largest time cluster.
template <typename Cfg>
double deviationFrom(const State& state, const std::array<FaceType, Cell::Dim>& ends) {
  RunContext run(utils::Env("SEISSOL_"));
  solver::BoxSimulation simulation(run,
                                   configIdOf<Cfg>(),
                                   solver::BoxSimulationSpec{.cubes = {3, 4, 3},
                                                             .ends = ends,
                                                             .waveSpeeds = enginetest::WaveSpeeds,
                                                             .rate = 2,
                                                             .cfl = 0.5});
  const auto quantities = quantitiesOf<model::MaterialOf<Cfg>>(state);
  simulation.setConstantState(quantities);
  const auto& layout = simulation.engine().clusterLayout();
  simulation.advanceTo(2 * layout.timestepRate(layout.globalClusterCount - 1));
  return Mpi::mpi.allreduce(simulation.maxDeviationFrom(quantities), MPI_MAX);
}

/// A standing wave at a point: its velocity in the moment in which it is the largest, everywhere at
/// once, and the derivative of the component i by the coordinate j as (i, j).
struct Mode {
  Eigen::Vector3d velocity{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d gradient{Eigen::Matrix3d::Zero()};
};

/// The wave of the wave numbers `numbers` along x, y and z and the direction `direction` at the
/// point `point`. The velocity across a plane of symmetry changes its sign there, and the one along
/// it does not, so that the wave fits between walls on rollers, a multiple of half of its lengths
/// apart.
inline Mode betweenRollers(const Eigen::Vector3d& numbers,
                           const Eigen::Vector3d& direction,
                           const Eigen::Vector3d& point) {
  const Eigen::Array3d phase = numbers.cwiseProduct(point).array();
  Mode mode;
  for (Eigen::Index i = 0; i < 3; ++i) {
    // the component i is a sine along its own axis, and a cosine along the others
    Eigen::Array3d factors = phase.cos();
    factors(i) = std::sin(phase(i));
    mode.velocity(i) = direction(i) * factors.prod();
    for (Eigen::Index j = 0; j < 3; ++j) {
      Eigen::Array3d derived = factors;
      derived(j) = numbers(j) * (i == j ? std::cos(phase(j)) : -std::sin(phase(j)));
      mode.gradient(i, j) = direction(i) * derived.prod();
    }
  }
  return mode;
}

/// The wave of the wave number `numbers(0)` along x and the direction `direction` at the point
/// `point`, which rests where the rigid walls are, a multiple of half of its lengths apart.
inline Mode betweenFixedWalls(const Eigen::Vector3d& numbers,
                              const Eigen::Vector3d& direction,
                              const Eigen::Vector3d& point) {
  const double phase = numbers(0) * point(0);
  Mode mode;
  mode.velocity = direction * std::sin(phase);
  mode.gradient.col(0) = direction * numbers(0) * std::cos(phase);
  return mode;
}

/// Calls `visit(dofs, position)` with the unknowns of each cell of this rank in `cells`, and with
/// the map of the points of the reference cell into it; its copies as well if `copies`.
template <typename Cfg, typename VisitT>
void forEachCell(LTS::Storage& cells,
                 const geometry::MeshReader& mesh,
                 bool copies,
                 const VisitT& visit) {
  const auto& vertices = mesh.getVertices();
  for (auto& layer : cells.leaves(Ghost)) {
    auto* dofs = layer.template var<LTS::Dofs>(Cfg());
    const auto* information = layer.template var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (!copies && information[cell].duplicate != 0) {
        continue;
      }
      const auto& corners = mesh.getElements()[information[cell].meshId].vertices;
      const auto corner = [&](std::size_t i) {
        return Eigen::Vector3d(vertices[corners[i]].coords.data());
      };
      const auto position = [&](const std::array<double, Cell::Dim>& point) {
        return Eigen::Vector3d(corner(0) + point[0] * (corner(1) - corner(0)) +
                               point[1] * (corner(2) - corner(0)) +
                               point[2] * (corner(3) - corner(0)));
      };
      visit(dofs[cell], position);
    }
  }
}

/// How far the simulation in the configuration `Cfg` between the ends `ends` is from the exact
/// solution `exact(point, time)` at the time `endTime`, relative to it, when it starts from it at
/// the time 0; all in the mean square.
template <typename Cfg>
double errorOf(const std::array<FaceType, Cell::Dim>& ends,
               const std::function<State(const Eigen::Vector3d&, double)>& exact,
               double endTime) {
  using MaterialT = model::MaterialOf<Cfg>;
  constexpr std::size_t Order = Cfg::ConvergenceOrder;
  RunContext run(utils::Env("SEISSOL_"));
  solver::BoxSimulation simulation(
      run, configIdOf<Cfg>(), solver::BoxSimulationSpec{.cubes = {3, 3, 3}, .ends = ends});
  auto& engine = simulation.engine();

  // (Clang 18 captures no structured bindings where OpenMP is on)
  const auto rule = quadrature::simplexRule<Cell::Dim>(Order + 2);
  const auto& points = rule.first;
  const auto& weights = rule.second;
  std::vector<std::vector<double>> basis;
  std::vector<double> squares(basis_function::basisFunctionsForOrder(Order));
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& [xi, eta, zeta] = points[i];
    basis.push_back(basis_function::SampledBasisFunctions<double>(
                        static_cast<std::uint32_t>(Order), xi, eta, zeta)
                        .data());
    for (std::size_t function = 0; function < squares.size(); ++function) {
      squares[function] += weights[i] * basis[i][function] * basis[i][function];
    }
  }

  forEachCell<Cfg>(
      engine.ltsStorage(), simulation.mesh(), true, [&](auto& dofs, const auto& position) {
        auto view = init::Q<Cfg>::view::create(dofs);
        view.setZero();
        for (std::size_t i = 0; i < points.size(); ++i) {
          const auto quantities = quantitiesOf<MaterialT>(exact(position(points[i]), 0));
          for (std::size_t function = 0; function < squares.size(); ++function) {
            const double share = weights[i] * basis[i][function] / squares[function];
            for (std::size_t quantity = 0; quantity < quantities.size(); ++quantity) {
              for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
                multisim::multisimWrap<Cfg>(view, sim, function, quantity) +=
                    static_cast<Real<Cfg>>(share * quantities[quantity]);
              }
            }
          }
        }
      });
  engine.synchronizeTo(initializer::AllocationPlace::Device);
  simulation.advanceTo(endTime);
  engine.synchronizeTo(initializer::AllocationPlace::Host);

  // the squares of the difference and of the exact solution
  std::array<double, 2> sums{};
  forEachCell<Cfg>(
      engine.ltsStorage(), simulation.mesh(), false, [&](auto& dofs, const auto& position) {
        auto view = init::Q<Cfg>::view::create(dofs);
        for (std::size_t i = 0; i < points.size(); ++i) {
          const auto quantities = quantitiesOf<MaterialT>(exact(position(points[i]), endTime));
          for (std::size_t quantity = 0; quantity < quantities.size(); ++quantity) {
            for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
              double value = 0;
              for (std::size_t function = 0; function < squares.size(); ++function) {
                value +=
                    basis[i][function] * multisim::multisimWrap<Cfg>(view, sim, function, quantity);
              }
              sums[0] += weights[i] * std::pow(value - quantities[quantity], 2);
              sums[1] += weights[i] * std::pow(quantities[quantity], 2);
            }
          }
        }
      });
  Mpi::mpi.allreduceContainer(sums, MPI_SUM);
  return std::sqrt(sums[0] / sums[1]);
}

} // namespace walltest

TEST_CASE("Walls keep a state that fits to them" * doctest::test_suite("engine")) {
  enginetest::setUpDevice();
  constexpr auto Periodic = FaceType::Regular;
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    const auto config = configIdOf<Cfg>();
    CAPTURE(config);
    const double tolerance = std::is_same_v<Real<Cfg>, float> ? 1e-4 : 1e-10;

    // on rollers at the bottom and at the top, the medium slides, under any stress but the shear
    // tractions there
    walltest::State sliding;
    sliding.stress << 1.0, 0.75, 0.0, 0.75, -0.5, 0.0, 0.0, 0.0, 0.25;
    sliding.velocity << 0.5, -0.25, 0.0;
    CHECK(walltest::deviationFrom<Cfg>(sliding, {Periodic, Periodic, FaceType::Roller}) <
          tolerance);

    // rigid walls take any stress, but a fluid slides along them
    walltest::State resting;
    resting.stress << 1.0, 0.75, -0.3, 0.75, -0.5, 0.6, -0.3, 0.6, 0.25;
    CHECK(walltest::deviationFrom<Cfg>(resting, {FaceType::Fixed, Periodic, FaceType::Fixed}) <
          tolerance);
  });
}

TEST_CASE("Waves between walls" * doctest::test_suite("engine")) {
  enginetest::setUpDevice();
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    using MaterialT = model::MaterialOf<Cfg>;
    // (where the medium attenuates the waves, they are none of those below)
    constexpr bool Fluid = std::is_same_v<MaterialT, model::AcousticMaterial>;
    constexpr bool Solid = std::is_same_v<MaterialT, model::ElasticMaterial> ||
                           std::is_same_v<MaterialT, model::AnisotropicMaterial>;
    if constexpr (Fluid || Solid) {
      const auto config = configIdOf<Cfg>();
      CAPTURE(config);

      // the medium of the box: of unit density and a unit speed of the P waves, a Poisson solid
      const double mu = Fluid ? 0.0 : 1.0 / 3.0;
      const double lambda = 1.0 - 2.0 * mu;
      const double shearSpeed = std::sqrt(mu);

      // the sum of a P and an S wave of the velocities `pressure` and `shear`, all of whose energy
      // is in the motion at the time 0
      const auto waves = [&](auto* mode,
                             const Eigen::Vector3d& numbers,
                             const Eigen::Vector3d& pressure,
                             const Eigen::Vector3d& shear) {
        return [=](const Eigen::Vector3d& point, double time) {
          walltest::State state;
          const auto add = [&](double speed, const Eigen::Vector3d& direction) {
            const double frequency = speed * numbers.norm();
            const auto [velocity, gradient] = mode(numbers, direction, point);
            state.velocity += std::cos(frequency * time) * velocity;
            state.stress += std::sin(frequency * time) / frequency *
                            (lambda * gradient.trace() * Eigen::Matrix3d::Identity() +
                             mu * (gradient + gradient.transpose()));
          };
          add(1.0, pressure);
          if (!Fluid) {
            add(shearSpeed, shear);
          }
          return state;
        };
      };

      // half of a wave along each axis of the box, and later than it takes to cross half of it
      constexpr double EndTime = 2.0;
      const double number = std::acos(-1.0) / 3.0;
      const double rollers =
          walltest::errorOf<Cfg>({FaceType::Roller, FaceType::Roller, FaceType::Roller},
                                 waves(walltest::betweenRollers,
                                       Eigen::Vector3d::Constant(number),
                                       Eigen::Vector3d(1.0, 1.0, 1.0),
                                       Eigen::Vector3d(1.0, -2.0, 1.0)),
                                 EndTime);
      const double fixed =
          walltest::errorOf<Cfg>({FaceType::Fixed, FaceType::Regular, FaceType::Regular},
                                 waves(walltest::betweenFixedWalls,
                                       Eigen::Vector3d(number, 0.0, 0.0),
                                       Eigen::Vector3d(1.0, 0.0, 0.0),
                                       Eigen::Vector3d(0.0, 1.0, -0.5)),
                                 EndTime);

      // the error falls by about the same factor with each order, down to the rounding
      const auto expected = [](double ofOrderTwo, double factor) {
        const double rounding = std::is_same_v<Real<Cfg>, float> ? 1e-5 : 1e-10;
        return rounding +
               ofOrderTwo * std::pow(factor, 2 - static_cast<int>(Cfg::ConvergenceOrder));
      };
      CHECK(rollers < expected(0.19, 6));
      CHECK(fixed < expected(0.053, 11));
    }
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_ENGINE_WALLS_T_H_
