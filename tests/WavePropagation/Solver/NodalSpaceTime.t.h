// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_NODALSPACETIME_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_NODALSPACETIME_T_H_

// The space-time predictor for a material that varies inside the cell. Its
// block sweep is replaced by a fixed point there, and the solve that fixed
// point is built on is factorised once for the cell -- source term and all --
// so what the samples ask for beyond that rides along in the iteration.
//
// What holds all of it is the residual of the system the predictor is supposed
// to solve, with the operator assembled at the sample points from the material
// itself. A material that does not vary leaves that residual at zero to the
// last bit; one that varies leaves what the iteration has not caught up with,
// which carries a factor of the timestep per step.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Kernels/Operands.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/poroelastic/Datastructures.h"
#include "WavePropagation/Physics/poroelastic/Helper.h"
#include "WavePropagation/Physics/poroelastic/Setup.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/STP/Setup.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace nodalspacetime {

constexpr double Dt = 1.05109e-06;

/// A poroelastic material whose permeability and viscosity are scaled, so that
/// the Biot drag -- the source term -- moves with the sample point while the
/// wave speeds barely do.
inline seissol::model::PoroElasticMaterial drawMaterial(double scale) {
  const auto values = std::vector<double>{
      {40.0e9, 2500, 12.0e9, 10.0e9, 0.2, 600.0e-15 * scale, 3, 2.5e9, 1040, 0.001 / scale}};
  return seissol::model::PoroElasticMaterial(values);
}

template <typename ViewT>
Eigen::MatrixXd denseOf(ViewT view, std::size_t rows, std::size_t columns) {
  Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(rows, columns);
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t column = 0; column < columns; ++column) {
      if (view.isInRange(row, column)) {
        dense(row, column) = view(row, column);
      }
    }
  }
  return dense;
}

/// The star matrix of one reference direction for one material.
template <typename Cfg>
Eigen::MatrixXd starOf(const seissol::model::PoroElasticMaterial& material,
                       const std::array<double, Cell::Dim>& gradient) {
  constexpr std::size_t NQ = seissol::model::PoroElasticMaterial::NumQuantities;
  Eigen::MatrixXd star = Eigen::MatrixXd::Zero(NQ, NQ);
  for (std::size_t dim = 0; dim < 3; ++dim) {
    alignas(Alignment) std::array<Real<Cfg>, seissol::tensor::star<Cfg>::size(0)> data{};
    auto view = seissol::init::star<Cfg>::template view<0>::create(data.data());
    seissol::model::getTransposedCoefficientMatrix<Cfg>(material, dim, view);
    star += gradient[dim] * denseOf(view, NQ, NQ);
  }
  return star;
}

template <typename Cfg>
Eigen::MatrixXd sourceOf(const seissol::model::PoroElasticMaterial& material) {
  constexpr std::size_t NQ = seissol::model::PoroElasticMaterial::NumQuantities;
  alignas(Alignment) std::array<Real<Cfg>, seissol::tensor::ET<Cfg>::size()> data{};
  auto view = seissol::init::ET<Cfg>::view::create(data.data());
  seissol::model::getTransposedSourceCoefficientTensor<Cfg>(material, view);
  return denseOf(view, NQ, NQ);
}

} // namespace nodalspacetime

TEST_CASE_TEMPLATE_DEFINE("Space time predictor at the material samples" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          NodalSpaceTimePredictor) {
  using namespace nodalspacetime;
  using real = Real<Cfg>;
  using Material = seissol::model::PoroElasticMaterial;

  if constexpr (NodalMaterial<Cfg>) {
    constexpr std::size_t NQ = Material::NumQuantities;
    constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
    constexpr std::size_t Order =
        tensor::spaceTimePredictor<Cfg>::Shape[multisim::BasisDim<Cfg> + 2];
    constexpr std::size_t Points = MaterialSampleCount<Cfg>;

    // no variation at all, then a tenth of the permeability across the cell
    for (const double variation : {0.0, 0.1}) {
      // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
      std::mt19937 rng(20260927);
      std::uniform_real_distribution<real> unit(0.0, 1.0);

      std::array<CoordinateT, Cell::NumVertices> vertices{};
      for (auto& vertex : vertices) {
        vertex = CoordinateT{unit(rng), unit(rng), unit(rng)};
      }
      // row dim holds the gradient of the dim-th reference coordinate
      const auto jacobianInverse =
          seissol::geometry::AffineTransform(vertices).refToSpaceJacobianInverse(
              seissol::geometry::CellTransform::VectorEigenT(Cell::ReferenceBarycenter.data()));
      std::array<std::array<double, Cell::Dim>, Cell::Dim> gradients{};
      for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
        for (std::size_t component = 0; component < Cell::Dim; ++component) {
          gradients[dim][component] = jacobianInverse(dim, component);
        }
      }

      // the cell's own material, and one per sample point around it
      const auto cellMaterial = drawMaterial(1.0);
      std::vector<Material> sampled;
      for (std::size_t point = 0; point < Points; ++point) {
        const double offset =
            variation * (2.0 * static_cast<double>(point) / static_cast<double>(Points) - 1.0);
        sampled.push_back(drawMaterial(1.0 + offset));
      }

      LocalIntegrationData<Cfg> localIntegration{};
      Eigen::Matrix3d inverse;
      for (std::size_t dim = 0; dim < 3; ++dim) {
        for (std::size_t component = 0; component < 3; ++component) {
          inverse(dim, component) = gradients[dim][component];
        }
      }
      // at every point the operator is formed at, where a cell may be curved
      initializer::CurvedCell<Cfg>::setConstantGradients(inverse,
                                                         localIntegration.referenceGradients);
      const auto meanSource = seissol::model::getSourceCoefficients<Cfg>(cellMaterial);
      for (std::size_t point = 0; point < Points; ++point) {
        const auto coefficients = seissol::model::getStarCoefficients<Cfg>(sampled[point]);
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
          localIntegration.materialCoefficients[i][point] = coefficients[i];
        }
        const auto source = seissol::model::getSourceCoefficients<Cfg>(sampled[point]);
        for (std::size_t i = 0; i < source.size(); ++i) {
          localIntegration.sourceCoefficients[i][point] = source[i];
          if constexpr (NodalSourceDeviation<Cfg>) {
            localIntegration.sourceDeviation[i][point] = source[i] - meanSource[i];
          }
        }
      }

      // the time system, factorised for the cell
      alignas(Alignment) std::array<real, tensor::ET<Cfg>::size()> sourceData{};
      auto sourceView = init::ET<Cfg>::view::create(sourceData.data());
      seissol::model::getTransposedSourceCoefficientTensor<Cfg>(cellMaterial, sourceView);
      std::array<std::array<real, tensor::Zinv<Cfg>::size(0)>, NQ> zMatrix{};

      alignas(PagesizeStack) std::array<real, tensor::spaceTimePredictor<Cfg>::size()> stp{};
      alignas(PagesizeStack) std::array<real, tensor::I<Cfg>::size()> integrated{};
      alignas(PagesizeStack) std::array<real, tensor::Q<Cfg>::size()> dofs{};

      // scaled the way the quantities are, so that the residual is not read off
      // a field the material barely moves
      const std::array<real, NQ> factor{{1e9, 1e9, 1e9, 1e9, 1e9, 1e9, 1, 1, 1, 1e9, 1, 1, 1}};
      auto viewQ = init::Q<Cfg>::view::create(dofs.data());
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
          for (std::size_t mode = 0; mode < Basis; ++mode) {
            multisim::multisimWrap<Cfg>(viewQ, sim, mode, quantity) = unit(rng) * factor[quantity];
          }
        }
      }

      kernel::spaceTimePredictor<Cfg> krnl;
      krnl.bindGlobals(seissol::Pool<Cfg>::host());
      for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
        auto zinv = init::Zinv<Cfg>::template view<0>::create(zMatrix[quantity].data());
        seissol::model::calcZinv<Cfg>(
            zinv, sourceView, quantity, seissol::model::isStiffRow<Material>(quantity), Dt);
      }
      kernels::bindOperands<Cfg>(krnl,
                                 kernels::heldBy(localIntegration),
                                 kernels::operand<tensor::Zinv>([&](std::size_t quantity) {
                                   return zMatrix[quantity].data();
                                 }),
                                 kernels::operand<tensor::G>([&](std::size_t i) {
                                   const auto& row = Material::StiffSourceRows[i];
                                   return sourceView(row.quantity, row.target) * Dt;
                                 }),
                                 kernels::operand<tensor::Q>(dofs.data()),
                                 kernels::operand<tensor::I>(integrated.data()),
                                 kernels::operand<tensor::timestep>(Dt),
                                 kernels::operand<tensor::spaceTimePredictor>(stp.data()));
      krnl.execute();

      // The residual of the system, with the operator assembled where the build
      // forms it: project a mode onto the samples, apply the star and the
      // deviation of the source there, and project back with the weights of the
      // rule the samples are the points of.
      const auto evaluate = denseOf(
          init::materialEval<Cfg>::view::create(const_cast<real*>(init::materialEval<Cfg>::Values)),
          Points,
          Basis);
      const auto project = denseOf(init::materialProject<Cfg>::view::create(
                                       const_cast<real*>(init::materialProject<Cfg>::Values)),
                                   Basis,
                                   Points);
      const auto timeOperator = denseOf(
          init::Z<Cfg>::view::create(const_cast<real*>(init::Z<Cfg>::Values)), Order, Order);
      const auto wHat = init::wHat<Cfg>::Values;
      const auto cellSource = sourceOf<Cfg>(cellMaterial);

      auto viewStp = init::spaceTimePredictor<Cfg>::view::create(stp.data());
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        const auto start = multisim::simtensor<Cfg>(viewQ, static_cast<int>(sim));
        const auto predicted = multisim::simtensor<Cfg>(viewStp, static_cast<int>(sim));
        Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, NQ * Order);
        for (std::size_t mode = 0; mode < Basis; ++mode) {
          for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
            for (std::size_t step = 0; step < Order; ++step) {
              field(mode, quantity * Order + step) = predicted(mode, quantity, step);
            }
          }
        }

        Eigen::MatrixXd deviationTerm = Eigen::MatrixXd::Zero(Basis, NQ * Order);
        // the left side: the time operator, and the source the cell carries
        Eigen::MatrixXd residual = Eigen::MatrixXd::Zero(Basis, NQ * Order);
        for (std::size_t mode = 0; mode < Basis; ++mode) {
          for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
            for (std::size_t step = 0; step < Order; ++step) {
              double value = 0.0;
              for (std::size_t inner = 0; inner < Order; ++inner) {
                value += timeOperator(step, inner) * field(mode, quantity * Order + inner);
              }
              for (std::size_t other = 0; other < NQ; ++other) {
                value -= Dt * cellSource(other, quantity) * field(mode, other * Order + step);
              }
              residual(mode, quantity * Order + step) = value;
            }
          }
        }

        // the right side: the load, the flux at the samples, and what the samples
        // ask of the source beyond the cell
        for (std::size_t mode = 0; mode < Basis; ++mode) {
          for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
            for (std::size_t step = 0; step < Order; ++step) {
              residual(mode, quantity * Order + step) -= wHat[step] * start(mode, quantity);
            }
          }
        }
        // every member of a family has a layout of its own
        const auto addDirection = [&](auto tag) {
          constexpr std::size_t Dim = decltype(tag)::value;
          // (changed for fused simulations only) NOLINTNEXTLINE(misc-const-correctness)
          Eigen::MatrixXd stiffness =
              denseOf(init::kDivMT<Cfg>::template view<Dim>::create(
                          const_cast<real*>(init::kDivMT<Cfg>::Values[Dim])),
                      Basis,
                      Basis);
          if constexpr (Cfg::NumSimulations > 1) {
            // the matrices of the reference cell are stored transposed for fused simulations
            stiffness.transposeInPlace();
          }
          const Eigen::MatrixXd atPoints = evaluate * stiffness * field;
          Eigen::MatrixXd applied = Eigen::MatrixXd::Zero(Points, NQ * Order);
          for (std::size_t point = 0; point < Points; ++point) {
            const Eigen::MatrixXd star = starOf<Cfg>(sampled[point], gradients[Dim]);
            for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
              for (std::size_t step = 0; step < Order; ++step) {
                double value = 0.0;
                for (std::size_t other = 0; other < NQ; ++other) {
                  value += atPoints(point, other * Order + step) * star(other, quantity);
                }
                applied(point, quantity * Order + step) = value;
              }
            }
          }
          residual -= Dt * project * applied;
        };
        addDirection(std::integral_constant<std::size_t, 0>{});
        addDirection(std::integral_constant<std::size_t, 1>{});
        addDirection(std::integral_constant<std::size_t, 2>{});
        {
          const Eigen::MatrixXd atPoints = evaluate * field;
          Eigen::MatrixXd applied = Eigen::MatrixXd::Zero(Points, NQ * Order);
          for (std::size_t point = 0; point < Points; ++point) {
            const Eigen::MatrixXd deviation = sourceOf<Cfg>(sampled[point]) - cellSource;
            for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
              for (std::size_t step = 0; step < Order; ++step) {
                double value = 0.0;
                for (std::size_t other = 0; other < NQ; ++other) {
                  value += atPoints(point, other * Order + step) * deviation(other, quantity);
                }
                applied(point, quantity * Order + step) = value;
              }
            }
          }
          deviationTerm = Dt * project * applied;
          residual -= deviationTerm;
        }

        // The load is what the residual is measured against, quantity by
        // quantity: they differ by nine orders of magnitude here, so one number
        // over all of them would only ever report the stresses.
        double relative = 0.0;
        double deviationRelative = 0.0;
        for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
          double load = 0.0;
          double worst = 0.0;
          double term = 0.0;
          for (std::size_t mode = 0; mode < Basis; ++mode) {
            for (std::size_t step = 0; step < Order; ++step) {
              load = std::max<double>(load, std::abs(wHat[step] * start(mode, quantity)));
              worst = std::max(worst, std::abs(residual(mode, quantity * Order + step)));
              term = std::max(term, std::abs(deviationTerm(mode, quantity * Order + step)));
            }
          }
          if (load > 0.0) {
            relative = std::max(relative, worst / load);
            deviationRelative = std::max(deviationRelative, term / load);
          }
        }
        // A material that does not vary leaves nothing: the iteration is then the
        // block sweep it replaces and it is exact. One that varies leaves what it
        // has not caught up with, and every step of the iteration carries one
        // more factor of how far the samples are from the cell. There are as many
        // steps as the order has, so order 2 leaves a good third of the term.
        const double bar = [&] {
          if (variation > 0.0) {
            return Order > 2 ? 2e-4 : 1e-2;
          }
          return std::is_same_v<real, double> ? 1e-12 : 1e-5;
        }();
        INFO("simulation " << sim << ", variation " << variation << ", relative residual "
                           << relative << ", deviation term " << deviationRelative);
        REQUIRE(relative < bar);
        // and the term is worth carrying: without it the residual would be its
        // own size, which is far above what the iteration leaves behind
        if (variation > 0.0) {
          REQUIRE(deviationRelative > (Order > 2 ? 10.0 : 1.5) * bar);
        }
      }
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalSpaceTimePredictor, ConfigsOfSolver<SolverType::STP>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_NODALSPACETIME_T_H_
