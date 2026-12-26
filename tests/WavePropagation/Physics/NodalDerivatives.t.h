// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALDERIVATIVES_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALDERIVATIVES_T_H_

// The time derivatives of the predictor where the material varies inside a cell, as the kernel a
// cell runs computes them:
//
// - with one material for the cell they are what the matrices give, contracted by hand, also where
//   the material is one per cell and the chain goes through the basis of a lower degree. Where the
//   build lets the k-th derivative keep only the polynomials up to the degree
//   ConvergenceOrder - 1 - k (seissol::generated::OperatorTables<Cfg>::NarrowedDerivatives), this
//   is where one dropped that a constant operator gives would show up;
// - with a material that differs from point to point they are the chain formed by hand at the
//   points: the derivative read at the points, multiplied by the operator there, and projected
//   back onto the polynomials the derivative keeps.

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Functions.h"
#include "Core/Numerical/Projection.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "VolumeTerm.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/Solver/StarOperands.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#include <yateto.h>

namespace seissol::unit_test {

namespace nodalderivatives {

/// The configurations whose chain this compares: not those of the anelastic solver, which keeps its
/// own chain, with the relaxation in tensors of its own; there is no single derivative to compare
/// there.
template <typename Cfg>
struct FormsDerivativeChain : std::bool_constant<Cfg::Solver != SolverType::LinearCKAnelastic> {};

/// Whether a kernel reads the source term as one matrix of the cell (ET), where the build carries
/// it that way.
template <typename KernelT, typename = void>
struct TakesSourceMatrix : std::false_type {};

template <typename KernelT>
struct TakesSourceMatrix<KernelT, std::void_t<decltype(std::declval<KernelT>().ET)>>
    : std::true_type {};

template <typename ViewT>
auto denseOf(const ViewT& view, std::size_t rows, std::size_t columns) -> Eigen::MatrixXd {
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

/// a global matrix as the mathematics has it: a configuration that bundles simulations stores the
/// matrices from the matrix files the other way round
template <typename Cfg, typename ViewT>
auto mathMatrix(const ViewT& view, std::size_t rows, std::size_t columns) -> Eigen::MatrixXd {
  const Eigen::MatrixXd stored = denseOf(view, rows, columns);
  return Cfg::NumSimulations > 1 ? Eigen::MatrixXd(stored.transpose()) : stored;
}

/// calls `function` with every member index of a family, as a constant
template <typename F, std::size_t... Ks>
void forEachMember(const F& function, std::index_sequence<Ks...> /*members*/) {
  (function(std::integral_constant<std::size_t, Ks>{}), ...);
}

/// The projection of what is given at the samples onto the polynomials up to `degree`, in the
/// basis of the build: the L2 projection with the weights of the rule of the samples, of which
/// `project` is the one onto every function of the cell. It is formed from the Dubiner functions up
/// to that degree, which span those polynomials whatever the basis, and the mass matrix of the
/// cell.
template <typename Cfg>
auto projectionOntoDegree(std::size_t degree, const Eigen::MatrixXd& project) -> Eigen::MatrixXd {
  using real = Real<Cfg>;
  constexpr std::size_t Points = tensor::materialEval<Cfg>::Shape[0];
  constexpr std::size_t Basis = tensor::materialEval<Cfg>::Shape[1];
  const auto nodes =
      init::materialNodes<Cfg>::view::create(const_cast<real*>(init::materialNodes<Cfg>::Values));
  const auto indices = numerical::projection::modalIndices<Cell::Dim>(degree + 1);
  Eigen::MatrixXd lower(Points, indices.size());
  for (std::size_t point = 0; point < Points; ++point) {
    const std::array<double, Cell::Dim> xi{nodes(point, 0), nodes(point, 1), nodes(point, 2)};
    for (std::size_t function = 0; function < indices.size(); ++function) {
      lower(point, function) = functions::dubinerP<Cell::Dim>(indices[function], xi);
    }
  }
  // those functions in the basis of the cell, which the projection onto all of it keeps
  const Eigen::MatrixXd inCell = project * lower;
  // a rule of ConvergenceOrder points per direction integrates the product of two functions
  const auto rule = seissol::quadrature::simplexRule<Cell::Dim>(Cfg::ConvergenceOrder);
  Eigen::MatrixXd mass = Eigen::MatrixXd::Zero(Basis, Basis);
  for (std::size_t q = 0; q < rule.first.size(); ++q) {
    const basis_function::SampledBasisFunctions<double> sampled(
        Cfg::ConvergenceOrder, rule.first[q][0], rule.first[q][1], rule.first[q][2]);
    const Eigen::Map<const Eigen::VectorXd> values(sampled.data().data(), Basis);
    mass += rule.second[q] * values * values.transpose();
  }
  return inCell * (inCell.transpose() * mass * inCell).inverse() * inCell.transpose() * mass *
         project;
}

/// The basis of a degree in the basis of the cell, column by column: its functions sampled at the
/// samples of the material and projected with `project`, which keeps a polynomial of the degree of
/// the cell. What raises a derivative the build keeps in the basis of its degree
/// (seissol::generated::OperatorTables<Cfg>::DerivativesByDegree).
template <typename Cfg>
auto embeddingOfDegree(std::size_t degree, const Eigen::MatrixXd& project) -> Eigen::MatrixXd {
  using real = Real<Cfg>;
  constexpr std::size_t Points = tensor::materialEval<Cfg>::Shape[0];
  const auto nodes =
      init::materialNodes<Cfg>::view::create(const_cast<real*>(init::materialNodes<Cfg>::Values));
  const auto indices = numerical::projection::modalIndices<Cell::Dim>(degree + 1);
  Eigen::MatrixXd sampled(Points, indices.size());
  for (std::size_t point = 0; point < Points; ++point) {
    const std::array<double, Cell::Dim> xi{nodes(point, 0), nodes(point, 1), nodes(point, 2)};
    for (std::size_t function = 0; function < indices.size(); ++function) {
      sampled(point, function) =
          functions::basisP<BuildBasis, Cell::Dim>(degree, indices[function], xi);
    }
  }
  return project * sampled;
}

/// What the kernel gives for one material per sample point, against `reference`, which forms the
/// derivatives of the field `dofs` from the operators per point (the star matrices of the three
/// directions, and the source) and is handed the field of one simulation.
template <typename Cfg, typename MaterialT, typename ReferenceT>
void compareChain(const std::vector<MaterialT>& materials,
                  const Eigen::Matrix3d& gradients,
                  std::mt19937& rng,
                  const ReferenceT& reference) {
  using real = Real<Cfg>;
  using DerivativeT = kernel::derivative<Cfg>;
  constexpr std::size_t NQ = tensor::star<Cfg>::Shape[0][0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Derivatives = yateto::numFamilyMembers<tensor::dQ<Cfg>>();
  static_assert(Derivatives == Cfg::ConvergenceOrder);
  std::normal_distribution<double> gauss(0.0, 1.0);

  LocalIntegrationData<Cfg> localIntegration{};
  initializer::CurvedCell<Cfg>::setConstantGradients(gradients,
                                                     localIntegration.referenceGradients);
  for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
    const auto starCoefficients = seissol::model::getStarCoefficients<Cfg>(materials[point]);
    for (std::size_t i = 0; i < starCoefficients.size(); ++i) {
      localIntegration.materialCoefficients[i][point] = starCoefficients[i];
    }
    if constexpr (NodalSource<Cfg>) {
      const auto sourceCoefficients = seissol::model::getSourceCoefficients<Cfg>(materials[point]);
      for (std::size_t i = 0; i < sourceCoefficients.size(); ++i) {
        localIntegration.sourceCoefficients[i][point] = sourceCoefficients[i];
      }
    }
  }

  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs{};
  for (auto& value : dofs) {
    value = static_cast<real>(gauss(rng));
  }
  alignas(Alignment) std::array<real, yateto::computeFamilySize<tensor::dQ<Cfg>>()> derivatives{};
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> integrated{};
  std::array<double, Derivatives> powers{};
  for (auto& power : powers) {
    power = gauss(rng);
  }

  DerivativeT krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  kernels::bindStarOperands<Cfg>(krnl, localIntegration);
  kernels::bindSourceOperands(krnl, localIntegration);
  // a kernel that reads the source term as one matrix reads the one of the material of the cell,
  // which is one material for the cell there
  // (written there only) NOLINTNEXTLINE(misc-const-correctness)
  alignas(Alignment) std::array<real, tensor::ET<Cfg>::size()> sourceMatrix{};
  if constexpr (TakesSourceMatrix<DerivativeT>::value) {
    auto sourceView = init::ET<Cfg>::view::create(sourceMatrix.data());
    seissol::model::getTransposedSourceCoefficientTensor<Cfg>(materials[0], sourceView);
    krnl.ET = sourceMatrix.data();
  }
  krnl.dQ(0) = dofs.data();
  for (std::size_t k = 1; k < Derivatives; ++k) {
    krnl.dQ(k) = derivatives.data() + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, k);
  }
  krnl.I = integrated.data();
  for (std::size_t k = 0; k < Derivatives; ++k) {
    krnl.power(k) = powers[k];
  }
  // where the build forms the volume term of the corrector in the chain, the chain writes it too
  kernels::LocalTmp<Cfg> tmp(0.0);
  bindVolumeFused(krnl, tmp);
  // the member that writes the derivatives out
  krnl.execute(0);

  // the other one keeps them, and leaves the same time integral and the same volume term
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> integratedAlone{};
  kernels::LocalTmp<Cfg> tmpAlone(0.0);
  for (std::size_t k = 1; k < Derivatives; ++k) {
    krnl.dQ(k) = nullptr;
  }
  krnl.I = integratedAlone.data();
  bindVolumeFused(krnl, tmpAlone);
  krnl.execute(1);
  const auto checkSame = [](const real* values, const real* wanted, std::size_t count) {
    double scale = 0;
    for (std::size_t i = 0; i < count; ++i) {
      scale = std::max(scale, std::abs(static_cast<double>(wanted[i])));
    }
    REQUIRE(scale > 0);
    for (std::size_t i = 0; i < count; ++i) {
      REQUIRE(values[i] ==
              AbsApprox(wanted[i]).delta(scale * 100 * std::numeric_limits<real>::epsilon()));
    }
  };
  checkSame(integratedAlone.data(), integrated.data(), integrated.size());
  if constexpr (volumeterm::TakesVolumeFused<DerivativeT>::value) {
    checkSame(tmpAlone.volumeFused, tmp.volumeFused, tensor::volumeFused<Cfg>::size());
  }

  // Where the operator is one per cell, that volume term is the strong form, the time integral of
  // the time derivative: the derivatives from the first on, each with the Taylor weight of the one
  // before. The volume kernel adds it to a field of zeros here.
  constexpr bool HandsOnTaylorVolume =
      volumeterm::TakesVolumeFused<DerivativeT>::value && !NodalMaterial<Cfg>;
  // (written there only) NOLINTNEXTLINE(misc-const-correctness)
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> volumeTerm{};
  if constexpr (HandsOnTaylorVolume) {
    kernel::volume<Cfg> volume{};
    volume.bindGlobals(seissol::Pool<Cfg>::host());
    volume.Q = volumeTerm.data();
    bindVolumeFused(volume, tmp);
    volume.execute();
  }

  auto viewQ = init::Q<Cfg>::view::create(dofs.data());
  auto viewI = init::I<Cfg>::view::create(integrated.data());
  // the projection from the samples of the material, which raises a derivative kept in the basis of
  // its degree into the basis of the cell
  const Eigen::MatrixXd project =
      denseOf(init::materialProject<Cfg>::view::create(
                  const_cast<real*>(init::materialProject<Cfg>::Values)),
              Basis,
              tensor::materialEval<Cfg>::Shape[0]);
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    auto slicedQ = multisim::simtensor<Cfg>(viewQ, simulation);
    Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, NQ);
    for (std::size_t row = 0; row < Basis; ++row) {
      for (std::size_t column = 0; column < NQ; ++column) {
        field(row, column) = slicedQ(row, column);
      }
    }
    const std::vector<Eigen::MatrixXd> expected = reference(field);
    REQUIRE(expected.size() == Derivatives);

    // entries of a derivative cancel against each other, so what an entry may be off by follows
    // the size of its column, which differ by orders of magnitude between stresses and velocities
    // -- and a column that vanishes is held to the size of the whole derivative
    const auto check = [](const Eigen::MatrixXd& computed, const Eigen::MatrixXd& wanted) {
      const double whole = wanted.cwiseAbs().maxCoeff();
      for (std::size_t column = 0; column < Columns; ++column) {
        const double scale = std::max(1e-10 * whole, wanted.col(column).cwiseAbs().maxCoeff());
        for (std::size_t row = 0; row < Basis; ++row) {
          REQUIRE(computed(row, column) == doctest::Approx(wanted(row, column))
                                               .epsilon(std::is_same_v<real, double> ? 1e-10 : 1e-3)
                                               .scale(scale));
        }
      }
    };

    Eigen::MatrixXd expectedIntegral = powers[0] * expected[0];
    // every member of a family has a layout of its own, so it has to be read through its own view
    const auto checkDerivative = [&](auto tag) {
      constexpr std::size_t K = decltype(tag)::value;
      if constexpr (K > 0 && K < Derivatives) {
        auto view = init::dQ<Cfg>::template view<K>::create(
            derivatives.data() + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, K));
        const auto sliced = multisim::simtensor<Cfg>(view, simulation);
        // (raised where it is in the basis of its degree) NOLINTNEXTLINE(misc-const-correctness)
        Eigen::MatrixXd computed = denseOf(sliced, Basis, Columns);
        if constexpr (seissol::generated::OperatorTables<Cfg>::DerivativesByDegree) {
          // the derivative in the basis of its degree, in the leading rows
          const auto embedding = embeddingOfDegree<Cfg>(Cfg::ConvergenceOrder - 1 - K, project);
          const Eigen::MatrixXd raised = embedding * computed.topRows(embedding.cols());
          computed = raised;
        }
        const std::size_t derivative = K;
        CAPTURE(derivative);
        check(computed, expected[K]);
        expectedIntegral += powers[K] * expected[K];
      }
    };
    forEachMember(checkDerivative, std::make_index_sequence<Derivatives>{});

    const auto slicedI = multisim::simtensor<Cfg>(viewI, simulation);
    check(denseOf(slicedI, Basis, Columns), expectedIntegral);

    if constexpr (HandsOnTaylorVolume) {
      Eigen::MatrixXd expectedVolume = Eigen::MatrixXd::Zero(Basis, Columns);
      for (std::size_t k = 1; k < Derivatives; ++k) {
        expectedVolume += powers[k - 1] * expected[k];
      }
      auto viewVolume = init::Q<Cfg>::view::create(volumeTerm.data());
      auto slicedVolume = multisim::simtensor<Cfg>(viewVolume, simulation);
      check(denseOf(slicedVolume, Basis, Columns), expectedVolume);
    }
  }
}

/// the operators of one material: the star matrices of the three directions for the rows of the
/// inverse Jacobian `gradients`, and the source
template <typename Cfg, typename MaterialT>
auto operatorsOf(const MaterialT& material, const Eigen::Matrix3d& gradients)
    -> std::array<Eigen::MatrixXd, Cell::Dim + 1> {
  using real = Real<Cfg>;
  constexpr std::size_t NQ = tensor::star<Cfg>::Shape[0][0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  std::array<Eigen::MatrixXd, Cell::Dim> directional;
  for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
    alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> data{};
    auto view = init::star<Cfg>::template view<0>::create(data.data());
    seissol::model::getTransposedCoefficientMatrix<Cfg>(material, dim, view);
    directional[dim] = denseOf(view, NQ, Columns);
  }
  std::array<Eigen::MatrixXd, Cell::Dim + 1> operators;
  for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
    operators[dim] = Eigen::MatrixXd::Zero(NQ, Columns);
    for (std::size_t component = 0; component < Cell::Dim; ++component) {
      operators[dim] += gradients(dim, component) * directional[component];
    }
  }
  alignas(Alignment) std::array<real, tensor::ET<Cfg>::size()> sourceData{};
  auto sourceView = init::ET<Cfg>::view::create(sourceData.data());
  seissol::model::getTransposedSourceCoefficientTensor<Cfg>(material, sourceView);
  operators[Cell::Dim] = denseOf(sourceView, NQ, Columns);
  return operators;
}

/// the derivative matrices the chain applies, as the mathematics has them
template <typename Cfg>
auto stiffnessMatrices() -> std::array<Eigen::MatrixXd, Cell::Dim> {
  using real = Real<Cfg>;
  std::array<Eigen::MatrixXd, Cell::Dim> stiffness;
  const auto read = [&](auto tag) {
    constexpr std::size_t Dim = decltype(tag)::value;
    stiffness[Dim] = mathMatrix<Cfg>(init::kDivMT<Cfg>::template view<Dim>::create(
                                         const_cast<real*>(init::kDivMT<Cfg>::Values[Dim])),
                                     tensor::kDivMT<Cfg>::Shape[Dim][0],
                                     tensor::kDivMT<Cfg>::Shape[Dim][1]);
  };
  read(std::integral_constant<std::size_t, 0>{});
  read(std::integral_constant<std::size_t, 1>{});
  read(std::integral_constant<std::size_t, 2>{});
  return stiffness;
}

inline auto randomGradients(std::mt19937& rng) -> Eigen::Matrix3d {
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::Matrix3d gradients;
  for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
    for (std::size_t component = 0; component < Cell::Dim; ++component) {
      gradients(dim, component) = gauss(rng) / CellSize;
    }
  }
  return gradients;
}

template <typename Cfg>
void constantMaterial() {
  using Material = model::MaterialOf<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261013);
  const auto stiffness = stiffnessMatrices<Cfg>();
  for (std::size_t sample = 0; sample < 4; ++sample) {
    const auto material = coefficients::configuredMaterial<Material>(rng);
    const auto gradients = randomGradients(rng);
    const auto operators = operatorsOf<Cfg>(material, gradients);
    // the chain of the matrix form, every mode of every derivative: a derivative the kernel keeps
    // fewer modes of has to be zero beyond them
    const auto reference = [&](const Eigen::MatrixXd& field) {
      std::vector<Eigen::MatrixXd> chain{field};
      for (std::size_t k = 1; k < Cfg::ConvergenceOrder; ++k) {
        Eigen::MatrixXd next = chain.back() * operators[Cell::Dim];
        for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
          next += stiffness[dim] * chain.back() * operators[dim];
        }
        chain.push_back(next);
      }
      return chain;
    };
    compareChain<Cfg>(
        std::vector<Material>(MaterialSampleCount<Cfg>, material), gradients, rng, reference);
  }
}

template <typename Cfg>
void varyingMaterial() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Points = tensor::materialEval<Cfg>::Shape[0];
  constexpr std::size_t Basis = tensor::materialEval<Cfg>::Shape[1];
  static_assert(Points == MaterialSampleCount<Cfg>);
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261014);
  const auto stiffness = stiffnessMatrices<Cfg>();
  // the material points and their weights: read a field there, project back from there
  const Eigen::MatrixXd evaluate = denseOf(
      init::materialEval<Cfg>::view::create(const_cast<real*>(init::materialEval<Cfg>::Values)),
      Points,
      Basis);
  const Eigen::MatrixXd project =
      denseOf(init::materialProject<Cfg>::view::create(
                  const_cast<real*>(init::materialProject<Cfg>::Values)),
              Basis,
              Points);
  // what the k-th derivative is projected onto
  std::vector<Eigen::MatrixXd> projections{project};
  for (std::size_t k = 1; k < Cfg::ConvergenceOrder; ++k) {
    projections.push_back(seissol::generated::OperatorTables<Cfg>::NarrowedDerivatives
                              ? projectionOntoDegree<Cfg>(Cfg::ConvergenceOrder - 1 - k, project)
                              : project);
  }

  for (std::size_t sample = 0; sample < 3; ++sample) {
    std::vector<Material> materials;
    materials.reserve(Points);
    for (std::size_t point = 0; point < Points; ++point) {
      materials.push_back(coefficients::configuredMaterial<Material>(rng));
    }
    const auto gradients = randomGradients(rng);
    std::vector<std::array<Eigen::MatrixXd, Cell::Dim + 1>> operators;
    operators.reserve(Points);
    for (const auto& material : materials) {
      operators.push_back(operatorsOf<Cfg>(material, gradients));
    }
    const auto reference = [&](const Eigen::MatrixXd& field) {
      std::vector<Eigen::MatrixXd> chain{field};
      for (std::size_t k = 1; k < Cfg::ConvergenceOrder; ++k) {
        const Eigen::MatrixXd& previous = chain.back();
        Eigen::MatrixXd product = Eigen::MatrixXd::Zero(Points, previous.cols());
        const Eigen::MatrixXd atPoints = evaluate * previous;
        std::array<Eigen::MatrixXd, Cell::Dim> derivativeAtPoints;
        for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
          derivativeAtPoints[dim] = evaluate * stiffness[dim] * previous;
        }
        for (std::size_t point = 0; point < Points; ++point) {
          product.row(point) = atPoints.row(point) * operators[point][Cell::Dim];
          for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
            product.row(point) += derivativeAtPoints[dim].row(point) * operators[point][dim];
          }
        }
        chain.emplace_back(projections[k] * product);
      }
      return chain;
    };
    compareChain<Cfg>(materials, gradients, rng, reference);
  }
}

} // namespace nodalderivatives

TEST_CASE_TEMPLATE_DEFINE("Time derivatives against the matrix form" * doctest::test_suite("model"),
                          Cfg,
                          TimeDerivativesAgainstMatrixForm) {
  // every build that carries the coefficients of its operator binds the chain the same way
  if constexpr (FactoredStar<Cfg>) {
    nodalderivatives::constantMaterial<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(TimeDerivativesAgainstMatrixForm,
                         ConfigsWhere<nodalderivatives::FormsDerivativeChain>);

TEST_CASE_TEMPLATE_DEFINE("Nodal time derivatives where the material varies inside the cell" *
                              doctest::test_suite("model"),
                          Cfg,
                          NodalTimeDerivatives) {
  if constexpr (NodalMaterial<Cfg>) {
    nodalderivatives::varyingMaterial<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalTimeDerivatives,
                         ConfigsWhere<nodalderivatives::FormsDerivativeChain>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALDERIVATIVES_T_H_
