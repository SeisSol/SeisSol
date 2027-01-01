// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_DAMAGESTOP_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_DAMAGESTOP_T_H_

// Where the damage and the breakage of a cell stop growing (DamageStop). A cell under a uniform
// strain past the onset, whose damage differs from node to node, takes steps until all of it has
// stopped. Nothing changes the strain, so that without a breakage, a node grows at a constant rate
// for as long as nothing stops it.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <random>
#include <type_traits>
#include <yateto.h>

namespace seissol::unit_test {

namespace damagestop {

using initializer::parameters::DamageSaturation;
using initializer::parameters::DamageStop;

/// The width of a step, over which the damage grows by as much.
constexpr double Dt = 0.02;

template <typename Cfg>
constexpr double Tolerance = std::is_same_v<Real<Cfg>, double> ? 1e-12 : 2e-6;

/// A solid under a shear strain, whose damage grows by one per second, and its breakage (once the
/// damage is far enough) by `breakage`.
inline model::DamageMaterial shearedMaterial(DamageStop stop, double breakage) {
  constexpr double Strain = 1e-3;
  model::DamageMaterial material{};
  material.rho = 2670.0;
  material.lambda0 = 3.24e10;
  material.mu0 = 3.24e10;
  material.gammaR = 3.7e10;
  material.xi0 = 0.75;
  material.epsInitXY = Strain;
  // (the first strain invariant is zero, the second twice the square of the shear strain)
  material.damageRate = 1.0 / (material.gammaR * 2 * Strain * Strain * material.xi0);
  material.breakageRate = breakage * material.damageRate;
  material.betaAlpha = 0.2;
  material.aB = {material.mu0, 0.0, 0.5 * material.lambda0, 0.0};
  material.saturation = DamageSaturation::Convex;
  material.stop = stop;
  return material;
}

/// A cell of the configuration `Cfg` at rest in a material whose initial strain is all the strain
/// there is, with what its steps read and write.
template <typename Cfg>
class StrainedCell {
  public:
  using real = Real<Cfg>;
  static constexpr std::size_t Nodes = tensor::evalAtNodes<Cfg>::Shape[0];
  static constexpr std::size_t Basis = tensor::evalAtNodes<Cfg>::Shape[1];
  /// The columns of the state that hold the damage and the breakage are its last two.
  static constexpr std::size_t FirstInternal = tensor::Q<Cfg>::Shape[1] - 2;

  /// Between `low` and `high` at the nodes, the damage has the values of a polynomial of the cell
  /// drawn with `rng`.
  StrainedCell(const model::DamageMaterial& material, double low, double high, std::mt19937& rng) {
    using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
    Setup::initializeSpecificLocalData(material, Dt, &local_);
    if constexpr (NodalMaterial<Cfg>) {
      std::array<model::DamageMaterial, MaterialSampleCount<Cfg>> samples{};
      samples.fill(material);
      Setup::initializeNodalParameters(samples, &local_);
    }

    evaluation_ = dense(init::evalAtNodes<Cfg>::view::create(
                            const_cast<real*>(init::evalAtNodes<Cfg>::Values)), // NOLINT
                        Nodes,
                        Basis);
    projection_ = dense(init::projectNodes<Cfg>::view::create(
                            const_cast<real*>(init::projectNodes<Cfg>::Values)), // NOLINT
                        Basis,
                        Nodes);

    std::normal_distribution<double> gauss(0.0, 1.0);
    Eigen::VectorXd modes(Basis);
    for (auto& mode : modes) {
      mode = gauss(rng);
    }
    const Eigen::VectorXd shape = evaluation_ * modes;
    const double scale = (high - low) / (shape.maxCoeff() - shape.minCoeff());
    const Eigen::VectorXd values =
        (low + scale * (shape.array() - shape.minCoeff())).matrix().eval();
    const Eigen::VectorXd damage = projection_ * values;
    auto state = init::Q<Cfg>::view::create(state_.data());
    for (std::size_t mode = 0; mode < Basis; ++mode) {
      state(mode, FirstInternal) = static_cast<real>(damage(mode));
    }
  }

  /// One step, with what it gives added to the state as the corrector does.
  void step() {
    if (local_.stopsAtPoints) {
      predict(kernel::damagePointStep<Cfg>());
    } else {
      predict(kernel::damageStep<Cfg>());
    }

    auto state = init::Q<Cfg>::view::create(state_.data());
    const auto source = init::sourceI<Cfg>::view::create(source_.data());
    for (std::size_t variable = 0; variable < 2; ++variable) {
      for (std::size_t mode = 0; mode < Basis; ++mode) {
        state(mode, FirstInternal + variable) += source(mode, variable);
      }
    }
    for (std::size_t i = 0; i < deviation_.size(); ++i) {
      deviation_[i] += deviationGain_[i];
    }
  }

  /// Gives the nodes values beyond the polynomials, drawn with `rng`.
  void deviate(std::mt19937& rng) {
    std::uniform_real_distribution<double> uniform(-0.05, 0.05);
    for (auto& value : deviation_) {
      value = static_cast<real>(uniform(rng));
    }
  }

  /// The polynomials of the damage (`variable` 0) or of the breakage (1) at the nodes.
  [[nodiscard]] Eigen::VectorXd polynomials(std::size_t variable) {
    const auto state = init::Q<Cfg>::view::create(state_.data());
    Eigen::VectorXd modes(Basis);
    for (std::size_t mode = 0; mode < Basis; ++mode) {
      modes(mode) = state(mode, FirstInternal + variable);
    }
    return evaluation_ * modes;
  }

  /// What the nodes hold beyond the polynomials.
  [[nodiscard]] Eigen::VectorXd deviation(std::size_t variable) {
    const auto view = init::internalDeviation<Cfg>::view::create(deviation_.data());
    Eigen::VectorXd values(Nodes);
    for (std::size_t node = 0; node < Nodes; ++node) {
      values(node) = view(node, variable);
    }
    return values;
  }

  /// The mean over the cell of the polynomial that the values `values` at the nodes project onto.
  [[nodiscard]] double mean(const Eigen::VectorXd& values) const {
    const Eigen::VectorXd modes = projection_ * values;
    const auto weights =
        init::cellMean<Cfg>::view::create(const_cast<real*>(init::cellMean<Cfg>::Values)); // NOLINT
    double sum = 0.0;
    for (std::size_t mode = 0; mode < Basis; ++mode) {
      if (weights.isInRange(mode)) {
        sum += weights(mode) * modes(mode);
      }
    }
    return sum;
  }

  private:
  /// Runs the step kernel `krnl` from the state of the cell, into what the corrector adds.
  template <typename StepT>
  void predict(StepT krnl) {
    const auto coefficients = kernels::timeBasis<Cfg>().step(Dt);
    const auto& quadrature = coefficients.quadrature;
    krnl.bindGlobals(Pool<Cfg>::host());
    krnl.dQ(0) = state_.data();
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      krnl.dQ(i) = still_.data();
    }
    for (std::size_t q = 0; q < quadrature.nodes.size(); ++q) {
      for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
        krnl.evaluate(q, i) = quadrature.coefficients[q].state[i];
      }
      krnl.weight(q) = quadrature.weights[q];
    }
    krnl.stepWidth = Dt;
    krnl.I = integrated_.data();
    krnl.sourceI = source_.data();
    if constexpr (requires { krnl.internalDeviation; }) {
      krnl.internalDeviation = deviation_.data();
      krnl.deviationI = deviationGain_.data();
    }
    if constexpr (requires { krnl.epsInit; }) {
      krnl.epsInit = local_.epsInit;
    }
    if constexpr (requires { krnl.materialParametersNodal; }) {
      krnl.materialParametersNodal = local_.parametersNodal;
      krnl.epsInitNodal = local_.epsInitNodal;
    }
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
      krnl.transportDer(i) =
          derivatives_.data() + yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
    }
    krnl.materialParameters = local_.parameters;
    krnl.invariantFloor =
        std::numeric_limits<real>::epsilon() * std::numeric_limits<real>::epsilon();
    krnl.execute();
  }

  template <typename ViewT>
  static Eigen::MatrixXd dense(const ViewT& view, std::size_t rows, std::size_t columns) {
    Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(rows, columns);
    for (std::size_t row = 0; row < rows; ++row) {
      for (std::size_t column = 0; column < columns; ++column) {
        if (view.isInRange(row, column)) {
          matrix(row, column) = view(row, column);
        }
      }
    }
    return matrix;
  }

  Eigen::MatrixXd evaluation_;
  Eigen::MatrixXd projection_;
  alignas(Alignment) kernels::solver::nonlinearck::NonLinearLocalData<Cfg> local_{};
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> state_{};
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> still_{};
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> integrated_{};
  alignas(Alignment) std::array<real, tensor::sourceI<Cfg>::size()> source_{};
  alignas(Alignment) std::array<real, tensor::internalDeviation<Cfg>::size()> deviation_{};
  alignas(Alignment) std::array<real, tensor::deviationI<Cfg>::size()> deviationGain_{};
  alignas(Alignment)
      std::array<real, yateto::computeFamilySize<tensor::transportDer<Cfg>>()> derivatives_{};
};

} // namespace damagestop

TEST_CASE_TEMPLATE_DEFINE("The damage of a cell grows up to its bound" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          DamageGrowsToBound) {
  using namespace damagestop;
  constexpr double Eps = Tolerance<Cfg>;

  auto stop = DamageStop::Cell;
  SUBCASE("where the cell stops as a whole") {}
  SUBCASE("where every node stops on its own") { stop = DamageStop::Point; }
  SUBCASE("where every node stops on its own, and the cell keeps polynomials alone") {
    stop = DamageStop::Limiter;
  }
  const auto material = shearedMaterial(stop, 0.0);
  const double bound = material.leastCriticalDamage();
  REQUIRE(bound > 0.5);
  REQUIRE(bound < 0.6);

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261226);
  const auto cell = std::make_unique<StrainedCell<Cfg>>(material, 0.1, 0.4, rng);
  const Eigen::VectorXd start = cell->polynomials(0);
  CHECK(start.minCoeff() == doctest::Approx(0.1).epsilon(1e-5));
  CHECK(start.maxCoeff() == doctest::Approx(0.4).epsilon(1e-5));

  // the last node arrives at the bound after 23 steps, and the gap that is left then shrinks by a
  // factor from step to step
  constexpr std::size_t Steps = 80;
  Eigen::VectorXd before = start;
  for (std::size_t step = 1; step <= Steps; ++step) {
    CAPTURE(step);
    cell->step();
    const double time = static_cast<double>(step) * Dt;
    const Eigen::VectorXd polynomials = cell->polynomials(0);
    const Eigen::VectorXd values = polynomials + cell->deviation(0);

    if (stop == DamageStop::Cell) {
      if (start.maxCoeff() + time <= bound) {
        // all nodes grow until the first of them is at the bound
        CHECK((polynomials - start).minCoeff() == doctest::Approx(time).epsilon(10 * Eps));
        CHECK((polynomials - start).maxCoeff() == doctest::Approx(time).epsilon(10 * Eps));
      } else {
        // and none does after that, with a step past the bound at most
        CHECK(polynomials.maxCoeff() > bound - Eps);
        CHECK(polynomials.maxCoeff() < bound + Dt);
        CHECK((polynomials - start).maxCoeff() - (polynomials - start).minCoeff() < 10 * Eps);
        if (start.maxCoeff() + time > bound + Dt) {
          CHECK((polynomials - before).cwiseAbs().maxCoeff() == 0.0);
        }
      }
    } else {
      // no node passes the bound, nor does the polynomial there, or falls below zero
      CHECK(values.maxCoeff() < bound + Eps);
      CHECK(polynomials.maxCoeff() < bound + Eps);
      CHECK(polynomials.minCoeff() > -Eps);
    }

    if (stop == DamageStop::Point) {
      // every node has grown by itself, as if there were no other
      double difference = 0.0;
      for (Eigen::Index node = 0; node < start.size(); ++node) {
        const double free = start(node) + time;
        if (free + Dt <= bound) {
          difference = std::max(difference, std::abs(values(node) - free));
        } else {
          // (a node without the room for a whole step comes closer to the bound step by step)
          CHECK(values(node) > std::min(free, bound) - Dt);
          CHECK(values(node) > before(node) - Eps);
        }
      }
      CHECK(difference < 10 * Eps);
      // the polynomials have the mean of the nodes
      CHECK(std::abs(cell->mean(polynomials) - cell->mean(values)) < Eps);
    } else {
      // nothing is kept beside the polynomials
      CHECK(cell->deviation(0).cwiseAbs().maxCoeff() == 0.0);
    }

    if (stop == DamageStop::Limiter) {
      // the mean grows by what the nodes grow by: a step where there is room, no more elsewhere
      Eigen::VectorXd least = Eigen::VectorXd::Zero(start.size());
      for (Eigen::Index node = 0; node < start.size(); ++node) {
        least(node) = before(node) + 2 * Dt <= bound ? Dt : 0.0;
      }
      const double growth = cell->mean(polynomials) - cell->mean(before);
      CHECK(growth > cell->mean(least) - Eps);
      CHECK(growth < Dt + Eps);
    }
    before = stop == DamageStop::Point ? values : polynomials;
  }

  if (stop != DamageStop::Cell) {
    // in the end, the whole cell is at the bound, and its polynomials are constant
    CHECK((cell->polynomials(0).array() - bound).abs().maxCoeff() < 10 * Eps);
    CHECK(cell->deviation(0).cwiseAbs().maxCoeff() < 10 * Eps);
  }
}

TEST_CASE_TEMPLATE_APPLY(DamageGrowsToBound, ConfigsOfSolver<SolverType::NonLinearCK>);

TEST_CASE_TEMPLATE_DEFINE("The limiter alone keeps nothing at the nodes" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          LimiterKeepsPolynomials) {
  using namespace damagestop;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261226);
  const auto cell =
      std::make_unique<StrainedCell<Cfg>>(shearedMaterial(DamageStop::Limiter, 0.5), 0.1, 0.4, rng);
  // e.g. from the checkpoint of a run in which every node kept its own damage
  cell->deviate(rng);
  cell->step();
  for (std::size_t variable = 0; variable < 2; ++variable) {
    CHECK(cell->deviation(variable).cwiseAbs().maxCoeff() == 0.0);
  }
}

TEST_CASE_TEMPLATE_APPLY(LimiterKeepsPolynomials, ConfigsOfSolver<SolverType::NonLinearCK>);

TEST_CASE_TEMPLATE_DEFINE("The breakage of a node stops with its damage" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          BreakageStopsWithDamage) {
  using namespace damagestop;
  constexpr double Eps = Tolerance<Cfg>;

  auto stop = DamageStop::Point;
  SUBCASE("where every node stops on its own") {}
  SUBCASE("where every node stops on its own, and the cell keeps polynomials alone") {
    stop = DamageStop::Limiter;
  }
  // a breakage that is quick against the damage, and grows out of a damage that begins at zero in a
  // part of the cell
  const auto material = shearedMaterial(stop, 20.0);
  const double bound = material.leastCriticalDamage();

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261226);
  const auto cell = std::make_unique<StrainedCell<Cfg>>(material, 0.0, 0.5, rng);

  constexpr std::size_t Steps = 60;
  std::array<Eigen::VectorXd, 2> before{cell->polynomials(0), cell->polynomials(1)};
  CHECK(before[1].cwiseAbs().maxCoeff() == 0.0);
  for (std::size_t step = 1; step <= Steps; ++step) {
    CAPTURE(step);
    cell->step();
    for (const std::size_t variable : {0, 1}) {
      CAPTURE(variable);
      const Eigen::VectorXd polynomials = cell->polynomials(variable);
      const Eigen::VectorXd values = polynomials + cell->deviation(variable);
      const double most = variable == 0 ? bound : 1.0;
      CHECK(polynomials.maxCoeff() < most + Eps);
      CHECK(polynomials.minCoeff() > -Eps);
      CHECK(values.maxCoeff() < most + Eps);
      CHECK(values.minCoeff() > -Eps);
      CHECK(std::abs(cell->mean(polynomials) - cell->mean(values)) < Eps);
      if (stop == DamageStop::Point) {
        // neither heals here
        CHECK((values - before[variable]).minCoeff() > -Eps);
      }
      before[variable] = values;
    }
  }
  // all of the cell is broken in part, and none of it as a whole
  CHECK(before[1].minCoeff() > 0.1);
  CHECK(before[1].maxCoeff() < 1.0);
}

TEST_CASE_TEMPLATE_APPLY(BreakageStopsWithDamage, ConfigsOfSolver<SolverType::NonLinearCK>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_DAMAGESTOP_T_H_
