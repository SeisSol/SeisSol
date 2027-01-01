// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INVERSEWEIGHT_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INVERSEWEIGHT_T_H_

// The coefficient matrix of every direction is the inverse weight of the medium times one without
// material, A_d = W^-1 B_d (see WeightEntry): checked against the matrices the materials write
// themselves, for solids, a fluid in an elastic build, acoustic, anisotropic and poroelastic media,
// and for the media with memory variables against the operator of the solver that relaxes them,
// whether it has the memory variables among the quantities of its operator or apart from them.

#include <doctest.h>

#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/Setup.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <random>
#include <type_traits>

namespace seissol::unit_test {

namespace inverseweight {

/// The transposed coefficient matrix of direction `dim` from the entries the material declares,
/// with the coefficients given.
template <typename MaterialT, std::size_t N, typename ValuesT>
Eigen::Matrix<double, N, N> fromEntries(const ValuesT& values, unsigned dim) {
  Eigen::Matrix<double, N, N> matrix = Eigen::Matrix<double, N, N>::Zero();
  for (const auto& entry : seissol::model::MaterialSetup<MaterialT>::CoefficientEntries) {
    if (entry.dim == dim) {
      matrix(entry.row, entry.column) += entry.factor * values.at(entry.coefficient);
    }
  }
  return matrix;
}

/// The inverse weight of a material, from the entries it declares: W^-T, as the transposed
/// coefficient matrices take it.
template <typename MaterialT, std::size_t N>
Eigen::Matrix<double, N, N> inverseWeight(const MaterialT& material) {
  using Setup = seissol::model::MaterialSetup<MaterialT>;
  const auto values = Setup::getCoefficients(material);
  Eigen::Matrix<double, N, N> weight = Eigen::Matrix<double, N, N>::Zero();
  for (const auto& entry : Setup::WeightEntries) {
    weight(entry.row, entry.column) += entry.factor * values.at(entry.coefficient);
  }
  return weight;
}

/// The inner product of the energy of a medium on its quantities, as a diagonal: the strain energy,
/// sigma : epsilon, counts the three shear components of a symmetric tensor twice.
template <typename MaterialT, std::size_t N>
Eigen::Matrix<double, N, N> energyProduct() {
  Eigen::Matrix<double, N, N> product = Eigen::Matrix<double, N, N>::Identity();
  std::size_t offset = 0;
  for (const auto& group : MaterialT::PrimaryGroups) {
    if (group.kind == seissol::model::QuantityKind::SymTensor2) {
      for (std::size_t shear = 3; shear < 6; ++shear) {
        product(offset + shear, offset + shear) = 2.0;
      }
    }
    offset += group.extent();
  }
  return product;
}

/// A_d^T = B_d^T W^-T for every direction, against the matrices the material writes itself. The
/// weight is self-adjoint against the inner product of the energy, W^-T times it symmetric; an
/// isotropic weight, which couples no normal strain to a shear stress, is symmetric by itself.
template <typename MaterialT, std::size_t N>
void checkWeight(const MaterialT& material, bool isotropic = true) {
  using Setup = seissol::model::MaterialSetup<MaterialT>;
  const auto weight = inverseWeight<MaterialT, N>(material);
  const Eigen::Matrix<double, N, N> weighted = weight * energyProduct<MaterialT, N>();
  REQUIRE(weighted == weighted.transpose());
  if (isotropic) {
    REQUIRE(weight == weight.transpose());
  }
  for (unsigned dim = 0; dim < 3; ++dim) {
    Eigen::Matrix<double, N, N> reference = Eigen::Matrix<double, N, N>::Zero();
    Setup::getTransposedCoefficientMatrix(material, dim, reference);
    const Eigen::Matrix<double, N, N> candidate =
        fromEntries<MaterialT, N>(Setup::getUnweightedCoefficients(material), dim) * weight;
    const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
    for (std::size_t row = 0; row < N; ++row) {
      for (std::size_t column = 0; column < N; ++column) {
        REQUIRE(candidate(row, column) ==
                doctest::Approx(reference(row, column)).epsilon(1e-13).scale(scale));
      }
    }
  }
}

/// Whether the medium of a configuration has memory variables.
template <typename Cfg>
struct Relaxes : std::bool_constant<(model::MaterialOf<Cfg>::Mechanisms > 0)> {};

/// What the inverse weight of the operator of the solver `SolverT` has on its diagonal for the
/// memory variables, a value per column of the operator: what their coupling block enters the
/// operator with, the relaxation frequency of the mechanism, or one where the solver holds that
/// elsewhere. One for the quantities of the medium itself.
template <typename SolverT, typename MaterialT>
std::array<double, MaterialT::NumQuantities> relaxationWeights(const MaterialT& material) {
  using Setup = seissol::model::SolverSetup<SolverT, MaterialT>;
  constexpr std::size_t Weighted = seissol::model::totalExtent(MaterialT::PrimaryGroups);
  const auto coefficients = Setup::getCoefficients(material);
  std::array<double, MaterialT::NumQuantities> weights{};
  weights.fill(1.0);
  Setup::forEachCoefficientEntry([&](std::size_t coefficient,
                                     std::size_t /*dim*/,
                                     std::size_t /*row*/,
                                     std::size_t column,
                                     double /*factor*/) {
    if (column >= Weighted) {
      weights.at(column) = coefficients.at(coefficient);
    }
  });
  return weights;
}

/// The same for the operator of the solver `SolverT` of a medium with memory variables: the inverse
/// weight is the base material's on the quantities of the medium, and on the memory variables,
/// which a mechanism couples to the strain rate, what that coupling enters with
/// (relaxationWeights).
template <typename SolverT, typename MaterialT>
void checkSolverWeight(const MaterialT& material) {
  using Setup = seissol::model::SolverSetup<SolverT, MaterialT>;
  constexpr std::size_t N = MaterialT::NumQuantities;
  constexpr std::size_t Weighted = seissol::model::totalExtent(MaterialT::PrimaryGroups);
  const auto diagonal = relaxationWeights<SolverT>(material);
  Eigen::Matrix<double, N, N> weight =
      Eigen::Map<const Eigen::Vector<double, N>>(diagonal.data()).asDiagonal();
  weight.template topLeftCorner<Weighted, Weighted>() =
      inverseWeight<MaterialT, Weighted>(material);
  const auto unweighted = Setup::getUnweightedCoefficients(material);
  for (unsigned dim = 0; dim < 3; ++dim) {
    Eigen::Matrix<double, N, N> reference = Eigen::Matrix<double, N, N>::Zero();
    Setup::getTransposedCoefficientMatrix(material, dim, reference);
    Eigen::Matrix<double, N, N> withoutMaterial = Eigen::Matrix<double, N, N>::Zero();
    Setup::forEachCoefficientEntry([&](std::size_t coefficient,
                                       std::size_t entryDim,
                                       std::size_t row,
                                       std::size_t column,
                                       double factor) {
      if (entryDim == dim) {
        withoutMaterial(row, column) += factor * unweighted.at(coefficient);
      }
    });
    const Eigen::Matrix<double, N, N> candidate = withoutMaterial * weight;
    const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
    for (std::size_t row = 0; row < N; ++row) {
      for (std::size_t column = 0; column < N; ++column) {
        REQUIRE(candidate(row, column) ==
                doctest::Approx(reference(row, column)).epsilon(1e-13).scale(scale));
      }
    }
  }
}

} // namespace inverseweight

TEST_CASE("The operator of a medium is its inverse weight times the one without material" *
          doctest::test_suite("model")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261015);
  std::uniform_real_distribution<double> positive(0.5, 5.0);
  SUBCASE("elastic") {
    for (std::size_t sample = 0; sample < 16; ++sample) {
      inverseweight::checkWeight<seissol::model::ElasticMaterial, 9>(coefficients::elastic(
          positive(rng) * 1000.0, positive(rng) * 1e10, positive(rng) * 1e10));
    }
  }
  SUBCASE("a fluid in an elastic build") {
    inverseweight::checkWeight<seissol::model::ElasticMaterial, 9>(
        coefficients::elastic(1000.0, 0.0, 2.25e9));
  }
  SUBCASE("acoustic") {
    for (std::size_t sample = 0; sample < 16; ++sample) {
      inverseweight::checkWeight<seissol::model::AcousticMaterial, 4>(
          coefficients::acoustic(positive(rng) * 1000.0, positive(rng) * 1e10));
    }
  }
  SUBCASE("anisotropic") {
    using Material = seissol::model::AnisotropicMaterial;
    for (std::size_t sample = 0; sample < 16; ++sample) {
      // any 21 constants for the operator, which is linear in them
      inverseweight::checkWeight<Material, 9>(coefficients::anisotropic(rng), false);
    }
    for (std::size_t sample = 0; sample < 16; ++sample) {
      // and a physical medium for the energy: positive definite against its inner product
      const auto material = coefficients::configuredMaterial<Material>(rng);
      const auto weight = inverseweight::inverseWeight<Material, 9>(material);
      const Eigen::Matrix<double, 9, 9> weighted =
          weight * inverseweight::energyProduct<Material, 9>();
      REQUIRE(Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 9, 9>>(weighted)
                  .eigenvalues()
                  .minCoeff() > 0.0);
    }
  }
  SUBCASE("viscoelastic, the base material's") {
    using Material = seissol::model::ViscoElasticMaterial<3>;
    for (std::size_t sample = 0; sample < 8; ++sample) {
      const auto material = coefficients::configuredMaterial<Material>(rng, sample % 4 == 3);
      inverseweight::checkWeight<Material, 9>(material);
    }
  }
  SUBCASE("viscoacoustic, the base material's") {
    using Material = seissol::model::ViscoAcousticMaterial<3>;
    for (std::size_t sample = 0; sample < 8; ++sample) {
      const auto material = coefficients::configuredMaterial<Material>(rng);
      inverseweight::checkWeight<Material, 4>(material);
    }
  }
#ifdef SEISSOL_KERNELS_STP
  // the poroelastic declaration only exists where its solver is built
  SUBCASE("poroelastic") {
    for (std::size_t sample = 0; sample < 16; ++sample) {
      const auto material =
          coefficients::configuredMaterial<seissol::model::PoroElasticMaterial>(rng);
      inverseweight::checkWeight<seissol::model::PoroElasticMaterial, 13>(material);
      // a symmetric positive definite weight: the energy of the medium
      const auto weight =
          inverseweight::inverseWeight<seissol::model::PoroElasticMaterial, 13>(material);
      REQUIRE(Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 13, 13>>(weight)
                  .eigenvalues()
                  .minCoeff() > 0.0);
    }
  }
#endif
}

TEST_CASE_TEMPLATE_DEFINE("The operator of the solver that relaxes a medium is its inverse weight "
                          "times the one without material" *
                              doctest::test_suite("model"),
                          Cfg,
                          RelaxationInverseWeight) {
  using Material = model::MaterialOf<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261015);
  for (std::size_t sample = 0; sample < 8; ++sample) {
    // a fluid among them, where the medium has shear
    const auto material = coefficients::configuredMaterial<Material>(rng, sample % 4 == 3);
    inverseweight::checkSolverWeight<kernels::SolverOf<Cfg>>(material);
  }
}
TEST_CASE_TEMPLATE_APPLY(RelaxationInverseWeight, ConfigsWhere<inverseweight::Relaxes>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INVERSEWEIGHT_T_H_
