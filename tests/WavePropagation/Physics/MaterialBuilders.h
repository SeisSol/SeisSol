// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_MATERIALBUILDERS_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_MATERIALBUILDERS_H_

// The materials the tests of the operators build theirs from, and the checks of the decomposition a
// material declares against the matrices it writes itself (see CoefficientStructure.t.h): shared by
// the tests of the operators of the wave propagation and of the features, without the test cases of
// the decomposition.

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <utility>

namespace seissol::unit_test::coefficients {

/// The bar a comparison of values that went through the precision of the configuration `Cfg` can be
/// held to: the given one where it is double, and one fit for float otherwise.
template <typename Cfg>
constexpr double tolerance(double inDouble) {
  return std::is_same_v<Real<Cfg>, double> ? inDouble : 1e-5;
}

/// The coefficient matrix as the declared decomposition builds it.
template <typename MaterialT, std::size_t N>
Eigen::Matrix<double, N, N> assembled(const MaterialT& material, unsigned dim) {
  using Setup = seissol::model::MaterialSetup<MaterialT>;
  const auto coefficients = Setup::getCoefficients(material);
  Eigen::Matrix<double, N, N> matrix = Eigen::Matrix<double, N, N>::Zero();
  for (const auto& entry : Setup::CoefficientEntries) {
    if (entry.dim == dim) {
      matrix(entry.row, entry.column) += entry.factor * coefficients.at(entry.coefficient);
    }
  }
  return matrix;
}

/// The declaration has to reproduce what the material writes itself.
template <typename MaterialT, std::size_t N>
void checkDeclaration(const MaterialT& material) {
  for (unsigned dim = 0; dim < 3; ++dim) {
    Eigen::Matrix<double, N, N> reference = Eigen::Matrix<double, N, N>::Zero();
    seissol::model::MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(
        material, dim, reference);

    const auto candidate = assembled<MaterialT, N>(material, dim);
    const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
    for (std::size_t row = 0; row < N; ++row) {
      for (std::size_t column = 0; column < N; ++column) {
        REQUIRE(candidate(row, column) ==
                doctest::Approx(reference(row, column)).epsilon(1e-13).scale(scale));
      }
    }
  }
}

/// No entry may be claimed twice within one direction, or the decomposition
/// would silently add two contributions into the same slot.
template <typename MaterialT, std::size_t N>
void checkUnique() {
  std::array<std::array<bool, N * N>, 3> seen{};
  for (const auto& entry : seissol::model::MaterialSetup<MaterialT>::CoefficientEntries) {
    auto& slot = seen.at(entry.dim).at(entry.row * N + entry.column);
    REQUIRE_FALSE(slot);
    slot = true;
  }
}

inline seissol::model::ElasticMaterial elastic(double rho, double mu, double lambda) {
  seissol::model::ElasticMaterial material{};
  material.rho = rho;
  material.mu = mu;
  material.lambda = lambda;
  return material;
}

inline seissol::model::AcousticMaterial acoustic(double rho, double lambda) {
  seissol::model::AcousticMaterial material{};
  material.rho = rho;
  material.lambda = lambda;
  return material;
}

inline seissol::model::AnisotropicMaterial anisotropic(std::mt19937& rng) {
  std::uniform_real_distribution<double> modulus(1e9, 1e11);
  seissol::model::AnisotropicMaterial material{};
  material.rho = 2500.0;
  for (auto* component :
       {&material.c11, &material.c12, &material.c13, &material.c14, &material.c15, &material.c16,
        &material.c22, &material.c23, &material.c24, &material.c25, &material.c26, &material.c33,
        &material.c34, &material.c35, &material.c36, &material.c44, &material.c45, &material.c46,
        &material.c55, &material.c56, &material.c66}) {
    *component = modulus(rng);
  }
  return material;
}

/// An acoustic medium carries no shear modulus at all.
template <typename T, typename = void>
struct HasShear : std::false_type {};
template <typename T>
struct HasShear<T, std::void_t<decltype(std::declval<T&>().mu)>> : std::true_type {};

/// Only a material with relaxation carries quality factors, and not every one
/// of those attenuates shear: the acoustic one has no shear to attenuate, so
/// it carries one instead of two.
template <typename T, typename = void>
struct HasQuality : std::false_type {};
template <typename T>
struct HasQuality<T, std::void_t<decltype(std::declval<T&>().qp)>> : std::true_type {};

template <typename T, typename = void>
struct HasShearQuality : std::false_type {};
template <typename T>
struct HasShearQuality<T, std::void_t<decltype(std::declval<T&>().qs)>> : std::true_type {};

template <typename T>
void setQualityFactors(T& material, double compressional, double shear) {
  if constexpr (HasQuality<T>::value) {
    material.qp = compressional;
  }
  if constexpr (HasShearQuality<T>::value) {
    material.qs = shear;
  }
}

/// The attenuation the materials with relaxation are fitted for here.
inline initializer::parameters::WavePropagationParameters attenuationBand() {
  initializer::parameters::WavePropagationParameters parameters{};
  parameters.freqCentral = 1.0;
  parameters.freqRatio = 100.0;
  return parameters;
}

/// The tensor the solver of the configuration `Cfg` states its source term in: E, where the memory
/// variables have a tensor dimension of their own, and ET otherwise.
template <typename Cfg>
constexpr std::size_t sourceTensorSize() {
  if constexpr (Cfg::Solver == SolverType::LinearCKAnelastic) {
    return tensor::E<Cfg>::size();
  } else {
    return tensor::ET<Cfg>::size();
  }
}

template <typename Cfg>
auto sourceTensorView(Real<Cfg>* data) {
  if constexpr (Cfg::Solver == SolverType::LinearCKAnelastic) {
    return init::E<Cfg>::view::create(data);
  } else {
    return init::ET<Cfg>::view::create(data);
  }
}

/// A material of the type `MaterialT`, with enough in it that its source term is non-trivial.
/// ``withoutShear`` asks for the medium an elastic configuration represents an acoustic cell by,
/// which is the same material with no shear modulus.
template <typename MaterialT>
MaterialT configuredMaterial(std::mt19937& rng, bool withoutShear = false) {
  std::uniform_real_distribution<double> unit(0.3, 0.9);

  MaterialT material{};
  if constexpr (std::is_base_of_v<seissol::model::AnisotropicMaterial, MaterialT>) {
    // an isotropic tensor with a mild perturbation, so that everything derived
    // from it stays well posed and the comparison is about the layout
    const double lambda = 2e10 * unit(rng);
    const double mu = 3e10 * unit(rng);
    material.rho = 2500.0 * unit(rng);
    material.c11 = material.c22 = material.c33 = lambda + 2 * mu;
    material.c12 = material.c13 = material.c23 = lambda;
    material.c44 = material.c55 = material.c66 = mu;
    material.c16 = 0.05 * mu * unit(rng);
    material.c45 = 0.05 * mu * unit(rng);
  } else if constexpr (std::is_base_of_v<seissol::model::PoroElasticMaterial, MaterialT>) {
    material.rho = 2500.0;
    material.lambda = 1.2e10;
    material.mu = 1.0e10;
    material.bulkSolid = 4.0e10;
    material.porosity = unit(rng) * 0.3;
    material.permeability = 6.0e-13 * unit(rng);
    material.tortuosity = 1.0 + 2.0 * unit(rng);
    material.bulkFluid = 2.5e9;
    material.rhoFluid = 1040.0;
    material.viscosity = 1.0e-3 * unit(rng);
  } else if constexpr (std::is_same_v<seissol::model::DamageMaterial, MaterialT>) {
    // pre-strained by up to 2e-4 in every component
    material.rho = 2500.0 * unit(rng);
    material.lambda0 = 2e10 * unit(rng);
    material.mu0 = 3e10 * unit(rng);
    material.gammaR = 3e10 * unit(rng);
    material.xi0 = -unit(rng);
    double sign = 2e-4;
    for (double MaterialT::* const strain : {&MaterialT::epsInitXX,
                                             &MaterialT::epsInitYY,
                                             &MaterialT::epsInitZZ,
                                             &MaterialT::epsInitXY,
                                             &MaterialT::epsInitYZ,
                                             &MaterialT::epsInitXZ}) {
      material.*strain = sign * unit(rng);
      sign = -sign;
    }
  } else {
    material.rho = 2500.0 * unit(rng);
    material.lambda = 2e10 * unit(rng);
    if constexpr (HasShear<MaterialT>::value) {
      material.mu = withoutShear ? 0.0 : 3e10 * unit(rng);
    }
    setQualityFactors(material, 100.0 * unit(rng), 50.0 * unit(rng));
    material.initialize(attenuationBand());
  }
  return material;
}

template <typename ArrayT>
double largest(const ArrayT& values) {
  double result = 0.0;
  for (const auto value : values) {
    result = std::max(result, std::abs(static_cast<double>(value)));
  }
  return result;
}

/// The source term the solver of the configuration `Cfg` declares, written out entry by entry.
template <typename Cfg, typename ViewT, typename ScalarsT>
void writeSource(ViewT& view, const ScalarsT& scalars) {
  using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
  Setup::forEachSourceCoefficientEntry([&](std::size_t coefficient, auto... rest) {
    const std::array<double, sizeof...(rest)> arguments{static_cast<double>(rest)...};
    constexpr std::size_t Indices = sizeof...(rest) - 1;
    const double weight = arguments[Indices] * scalars.at(coefficient);
    // the entry at the indices before the weight, as many as the view of the term has; a call
    // whose count of arguments depends on the entry, so that a compiler instantiates it only for
    // the entries the solver has (clang would for both branches of an if constexpr, and the view
    // of the other count of indices does not compile)
    [&]<std::size_t... Index>(std::index_sequence<Index...>) {
      view(static_cast<std::size_t>(arguments[Index])...) += weight;
    }(std::make_index_sequence<Indices>{});
  });
}

/// A source term's entries, as the declared decomposition builds them.
template <typename MaterialT, std::size_t N>
Eigen::Matrix<double, N, N> assembledSource(const MaterialT& material, std::size_t mech) {
  using Setup = seissol::model::MaterialSetup<MaterialT>;
  const auto coefficients = Setup::getSourceCoefficients(material, mech);
  Eigen::Matrix<double, N, N> matrix = Eigen::Matrix<double, N, N>::Zero();
  for (const auto& entry : Setup::SourceEntries) {
    matrix(entry.row, entry.column) += entry.factor * coefficients.at(entry.coefficient);
  }
  return matrix;
}

template <typename MaterialT, std::size_t N>
void checkSourceDeclaration(const MaterialT& material, std::size_t mech) {
  Eigen::Matrix<double, N, N> reference = Eigen::Matrix<double, N, N>::Zero();
  seissol::model::MaterialSetup<MaterialT>::forEachSourceEntry(
      material, mech, [&reference](std::size_t row, std::size_t column, double value) {
        reference(row, column) += value;
      });

  const auto candidate = assembledSource<MaterialT, N>(material, mech);
  const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
  for (std::size_t row = 0; row < N; ++row) {
    for (std::size_t column = 0; column < N; ++column) {
      REQUIRE(candidate(row, column) ==
              doctest::Approx(reference(row, column)).epsilon(1e-13).scale(scale));
    }
  }
}

template <std::size_t Mechanisms>
seissol::model::ViscoElasticMaterial<Mechanisms> viscoelastic(std::mt19937& rng) {
  std::uniform_real_distribution<double> value(-1e11, -1e9);
  seissol::model::ViscoElasticMaterial<Mechanisms> material{};
  material.rho = 2500.0;
  material.mu = 3e10;
  material.lambda = 2e10;
  // the quality factors are what the attenuation fit turns into theta, so a
  // material that leaves them at zero has no relaxation to speak of
  material.qp = 100.0;
  material.qs = 50.0;
  for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
    for (std::size_t component = 0; component < 3; ++component) {
      material.theta[mech][component] = value(rng);
    }
  }
  return material;
}

#ifdef SEISSOL_KERNELS_STP
inline seissol::model::PoroElasticMaterial poroelastic(std::mt19937& rng) {
  std::uniform_real_distribution<double> unit(0.1, 0.9);
  seissol::model::PoroElasticMaterial material{};
  material.rho = 2500.0;
  material.mu = 1e10;
  material.lambda = 1.2e10;
  material.bulkSolid = 4e10;
  material.porosity = unit(rng) * 0.3;
  material.permeability = 1e-12;
  material.tortuosity = 1.0 + unit(rng);
  material.bulkFluid = 2.2e9;
  material.rhoFluid = 1000.0;
  material.viscosity = 1e-3;
  return material;
}
#endif

/// A matrix of yateto as the mathematics has it: a configuration that bundles simulations stores
/// the matrices from the matrix files the other way round.
template <typename Cfg, typename ViewT>
Eigen::MatrixXd mathMatrix(ViewT view, std::size_t rows, std::size_t columns) {
  constexpr bool Flip = Cfg::NumSimulations > 1;
  Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(rows, columns);
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t column = 0; column < columns; ++column) {
      const std::size_t first = Flip ? column : row;
      const std::size_t second = Flip ? row : column;
      if (view.isInRange(first, second)) {
        matrix(row, column) = view(first, second);
      }
    }
  }
  return matrix;
}

} // namespace seissol::unit_test::coefficients

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_MATERIALBUILDERS_H_
