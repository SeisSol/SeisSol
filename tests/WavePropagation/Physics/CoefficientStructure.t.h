// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COEFFICIENTSTRUCTURE_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COEFFICIENTSTRUCTURE_T_H_

// A material's coefficient decomposition does not depend on the configurations of the build, so
// these tests run in every build. The assembly into the generated layout of the operators needs a
// configuration whose material it is, and the tables of the flux of a face and of the points of a
// face (GeneratedCode/coefficients.h) are those of the first configuration.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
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
#include <vector>

namespace seissol::unit_test {

namespace coefficients {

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
    if constexpr (Indices == 2) {
      view(static_cast<std::size_t>(arguments[0]), static_cast<std::size_t>(arguments[1])) +=
          weight;
    } else {
      view(static_cast<std::size_t>(arguments[0]),
           static_cast<std::size_t>(arguments[1]),
           static_cast<std::size_t>(arguments[2])) += weight;
    }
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

} // namespace coefficients

TEST_CASE("Coefficient decomposition" * doctest::test_suite("model")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260926);
  std::uniform_real_distribution<double> positive(0.5, 5.0);

  SUBCASE("elastic") {
    for (std::size_t sample = 0; sample < 64; ++sample) {
      coefficients::checkDeclaration<seissol::model::ElasticMaterial, 9>(coefficients::elastic(
          positive(rng) * 1000.0, positive(rng) * 1e10, positive(rng) * 1e10));
    }
    // acoustic material suppresses the shear-coupled 1/rho, which the
    // decomposition carries as a coefficient of its own
    for (std::size_t sample = 0; sample < 16; ++sample) {
      coefficients::checkDeclaration<seissol::model::ElasticMaterial, 9>(
          coefficients::elastic(positive(rng) * 1000.0, 0.0, positive(rng) * 1e10));
    }
    coefficients::checkUnique<seissol::model::ElasticMaterial, 9>();
  }

  SUBCASE("acoustic") {
    for (std::size_t sample = 0; sample < 16; ++sample) {
      coefficients::checkDeclaration<seissol::model::AcousticMaterial, 4>(
          coefficients::acoustic(positive(rng) * 1000.0, positive(rng) * 1e10));
    }
    coefficients::checkUnique<seissol::model::AcousticMaterial, 4>();
  }

  SUBCASE("anisotropic") {
    for (std::size_t sample = 0; sample < 32; ++sample) {
      coefficients::checkDeclaration<seissol::model::AnisotropicMaterial, 9>(
          coefficients::anisotropic(rng));
    }
    // no uniqueness check here: the three directional matrices share their
    // stress block, so a slot legitimately takes one entry per direction
  }

#ifdef SEISSOL_KERNELS_STP
  // the poroelastic declaration only exists where its solver is built
  SUBCASE("poroelastic") {
    for (std::size_t sample = 0; sample < 32; ++sample) {
      coefficients::checkDeclaration<seissol::model::PoroElasticMaterial, 13>(
          coefficients::poroelastic(rng));
    }
    // the declaration assumes an isotropic frame, which is what makes cBar
    // three values rather than twenty-one; the comparison above is what
    // catches an anisotropic one
    coefficients::checkUnique<seissol::model::PoroElasticMaterial, 13>();
  }

  SUBCASE("poroelastic source") {
    // the Biot drag, which a cell carries as two scalars where the material
    // varies inside it
    for (std::size_t sample = 0; sample < 32; ++sample) {
      coefficients::checkSourceDeclaration<seissol::model::PoroElasticMaterial, 13>(
          coefficients::poroelastic(rng), 0);
    }
  }
#endif

  SUBCASE("viscoelastic source") {
    constexpr std::size_t Mechanisms = 3;
    for (std::size_t sample = 0; sample < 16; ++sample) {
      const auto material = coefficients::viscoelastic<Mechanisms>(rng);
      // the flux is the base material's, so its decomposition has to be too
      coefficients::checkDeclaration<seissol::model::ViscoElasticMaterial<Mechanisms>, 9>(material);
      for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
        coefficients::checkSourceDeclaration<seissol::model::ViscoElasticMaterial<Mechanisms>, 6>(
            material, mech);
      }
    }
  }
}

/// The operator of a solver that carries the relaxation in the same matrix, the coupling block of
/// the memory variables included, has to be what its declaration of entries puts together.
TEST_CASE_TEMPLATE_DEFINE("Coefficient decomposition of the solver, with the relaxation blocks" *
                              doctest::test_suite("model"),
                          Cfg,
                          RelaxationDecomposition) {
  using Material = model::MaterialOf<Cfg>;
  using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, Material>;
  constexpr std::size_t N = Material::NumQuantities;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260926);
  std::uniform_real_distribution<double> positive(0.5, 5.0);

  for (std::size_t sample = 0; sample < 16; ++sample) {
    auto material = coefficients::configuredMaterial<Material>(rng);
    for (std::size_t mech = 0; mech < Material::Mechanisms; ++mech) {
      material.omega[mech] = positive(rng);
    }

    for (unsigned dim = 0; dim < 3; ++dim) {
      Eigen::Matrix<double, N, N> reference = Eigen::Matrix<double, N, N>::Zero();
      Setup::getTransposedCoefficientMatrix(material, dim, reference);

      const auto solverCoefficients = Setup::getCoefficients(material);
      Eigen::Matrix<double, N, N> candidate = Eigen::Matrix<double, N, N>::Zero();
      Setup::forEachCoefficientEntry([&](std::size_t coefficient,
                                         std::size_t entryDim,
                                         std::size_t row,
                                         std::size_t column,
                                         double factor) {
        if (entryDim == dim) {
          candidate(row, column) += factor * solverCoefficients.at(coefficient);
        }
      });

      const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
      for (std::size_t row = 0; row < N; ++row) {
        for (std::size_t column = 0; column < N; ++column) {
          REQUIRE(candidate(row, column) ==
                  doctest::Approx(reference(row, column)).epsilon(1e-13).scale(scale));
        }
      }
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(RelaxationDecomposition, ConfigsOfSolver<SolverType::LinearCKAnelastic>);

/// The declaration says a coefficient is either a field or one number for the
/// whole run. That is a claim about the model, and this holds it: a coefficient
/// marked Global must not move when the material does, and one marked Material
/// has to be reachable from the material at all.
TEST_CASE_TEMPLATE_DEFINE("Coefficient origins" * doctest::test_suite("model"),
                          Cfg,
                          CoefficientOrigins) {
  using MaterialOfConfig = model::MaterialOf<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  auto rng = std::mt19937(20260926);
  const auto parameters = coefficients::attenuationBand();

  const auto check = [&](auto prototype) {
    using Material = decltype(prototype);
    using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, Material>;
    constexpr auto Origins = Setup::CoefficientOrigins;

    auto base = prototype;
    base.initialize(parameters);
    const auto reference = Setup::getCoefficients(base);
    REQUIRE(Origins.size() == reference.size());

    // how far a coefficient moves over the whole sweep, so that a Material one
    // can be shown to depend on the material at all
    std::array<double, Setup::NumCoefficients> movement{};

    for (const auto& parameter : Material::ParameterMap) {
      // not a structured binding: INFO captures the name in a lambda, which
      // may not capture one before C++20
      const auto& name = parameter.first;
      const auto member = parameter.second;
      auto perturbed = prototype;
      // a factor rather than an offset, so every parameter is probed on its
      // own scale
      perturbed.*member *= 1.5;
      perturbed.initialize(parameters);
      const auto moved = Setup::getCoefficients(perturbed);

      for (std::size_t i = 0; i < reference.size(); ++i) {
        const double scale = std::max(std::abs(reference[i]), std::abs(moved[i]));
        const double relative = scale > 0.0 ? std::abs(moved[i] - reference[i]) / scale : 0.0;
        movement[i] = std::max(movement[i], relative);

        if (Origins[i] == seissol::model::CoefficientOrigin::Global) {
          INFO("coefficient " << i << " is declared Global but " << name << " moves it");
          REQUIRE(relative <= 1e-14);
        }
      }
    }

    for (std::size_t i = 0; i < reference.size(); ++i) {
      if (Origins[i] == seissol::model::CoefficientOrigin::Material) {
        INFO("coefficient " << i << " is declared Material but no parameter reaches it");
        REQUIRE(movement[i] > 0.0);
      }
    }
  };

  /// The same question for the source term, where a material has one. Every
  /// scalar it is stated in has to be reachable from the material, or a cell
  /// that samples the material inside itself would be sampling a constant.
  /// The relaxation frequencies are the counterpart: they follow the frequency
  /// band alone, which is why they stay one number for the whole domain.
  const auto checkSource = [&](auto prototype) {
    using Material = decltype(prototype);
    using Setup = seissol::model::MaterialSetup<Material>;
    constexpr std::size_t Mechanisms = std::max<std::size_t>(Material::Mechanisms, 1);

    auto base = prototype;
    base.initialize(parameters);

    std::array<std::array<double, Setup::NumSourceCoefficients>, Mechanisms> movement{};
    double frequencyMovement = 0.0;

    for (const auto& [name, member] : Material::ParameterMap) {
      auto perturbed = prototype;
      perturbed.*member *= 1.5;
      perturbed.initialize(parameters);

      for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
        const auto reference = Setup::getSourceCoefficients(base, mech);
        const auto moved = Setup::getSourceCoefficients(perturbed, mech);
        for (std::size_t i = 0; i < reference.size(); ++i) {
          const double scale = std::max(std::abs(reference[i]), std::abs(moved[i]));
          if (scale > 0.0) {
            movement[mech][i] =
                std::max(movement[mech][i], std::abs(moved[i] - reference[i]) / scale);
          }
        }
        if constexpr (Material::Mechanisms > 0) {
          const double scale =
              std::max(std::abs(base.omega[mech]), std::abs(perturbed.omega[mech]));
          if (scale > 0.0) {
            frequencyMovement = std::max(
                frequencyMovement, std::abs(perturbed.omega[mech] - base.omega[mech]) / scale);
          }
        }
      }
    }

    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      for (std::size_t i = 0; i < Setup::NumSourceCoefficients; ++i) {
        INFO("source coefficient " << i << " of mechanism " << mech
                                   << " is not reached by any material parameter");
        REQUIRE(movement[mech][i] > 0.0);
      }
    }
    INFO("a relaxation frequency moves with the material");
    REQUIRE(frequencyMovement <= 1e-14);
  };

  if constexpr (std::is_same_v<MaterialOfConfig, model::ElasticMaterial>) {
    check(coefficients::elastic(2700.0, 3.24e10, 3.24e10));
  } else if constexpr (std::is_same_v<MaterialOfConfig, model::AcousticMaterial>) {
    check(coefficients::acoustic(1000.0, 2.25e9));
  } else if constexpr (std::is_same_v<MaterialOfConfig,
                                      model::ViscoElasticMaterial<MaterialOfConfig::Mechanisms>>) {
    check(coefficients::viscoelastic<MaterialOfConfig::Mechanisms>(rng));
    checkSource(coefficients::viscoelastic<MaterialOfConfig::Mechanisms>(rng));
  }
#ifdef SEISSOL_KERNELS_STP
  if constexpr (std::is_same_v<MaterialOfConfig, model::PoroElasticMaterial>) {
    checkSource(coefficients::poroelastic(rng));
  }
#endif
}
TEST_CASE_TEMPLATE_APPLY(CoefficientOrigins, MaterialConfigs);

/// The flux operator is not linear in either material -- the Riemann solver is
/// not -- but it occupies few entries and spans few dimensions, so it decomposes
/// the same way the star does: scalars read off a computed operator, times fixed
/// entries. This holds that, including where one side is acoustic and where
/// there is no other side at all. The table of these scalars is the one of the first
/// configuration.
TEST_CASE_TEMPLATE("Flux decomposition" * doctest::test_suite("model"), Cfg, FirstConfig) {
  using real = Real<Cfg>;
  if (seissol::generated::FluxNumCoefficients == 0) {
    // The operator of a face is not these scalars for every layout: one that
    // couples a second medium across a face, or a material without an isotropic
    // wave split, has no such table. Then no face may carry its operator that
    // way, and the matrix form is what the flux is built from.
    REQUIRE_FALSE(seissol::NodalFlux);
    return;
  }
  using Material = model::MaterialOf<Cfg>;
  // the operator is stated over the quantities of the Riemann problem and the
  // columns the star writes, which are not the same count where a solver
  // carries the relaxation in the same matrix
  constexpr std::size_t N = tensor::QgodLocal<Cfg>::Shape[0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  using Matrix = Eigen::Matrix<double, N, Columns>;
  using Square = Eigen::Matrix<double, N, N>;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  auto rng = std::mt19937(20260926);
  const auto draw = [&](bool acoustic) {
    return coefficients::configuredMaterial<Material>(rng, acoustic);
  };

  const auto fluxOperator =
      [](const Material& local, const Material& neighbor, bool plus, seissol::FaceType faceType) {
        alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> localData{};
        alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> neighborData{};
        auto godLocal = init::QgodLocal<Cfg>::view::create(localData.data());
        auto godNeighbor = init::QgodNeighbor<Cfg>::view::create(neighborData.data());
        seissol::model::getTransposedGodunovState(local, neighbor, faceType, godLocal, godNeighbor);

        Matrix coefficientMatrix = Matrix::Zero();
        seissol::model::getTransposedCoefficientMatrix<Cfg>(
            plus ? local : neighbor, 0, coefficientMatrix);
        Square godunov = Square::Zero();
        auto& view = plus ? godLocal : godNeighbor;
        for (std::size_t row = 0; row < N; ++row) {
          for (std::size_t column = 0; column < N; ++column) {
            if (view.isInRange(row, column)) {
              godunov(row, column) = view(row, column);
            }
          }
        }
        return Matrix(godunov * coefficientMatrix);
      };

  // The Rusanov form: the central flux of the local material and a penalty of
  // half the larger wave speed on the whole diagonal, added on the plus side
  // and taken off on the minus side -- which is what the flux solvers build
  // from the central Godunov state and the Rusanov correction.
  const auto rusanovOperator = [&](const Material& local, const Material& neighbor, bool plus) {
    Matrix coefficientMatrix = Matrix::Zero();
    seissol::model::getTransposedCoefficientMatrix<Cfg>(local, 0, coefficientMatrix);
    // the central state and the penalty cover the diagonal the Godunov state
    // stores, which is the elastic rows alone where a solver folds the
    // relaxation into its quantities
    alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> stateData{};
    const auto state = init::QgodLocal<Cfg>::view::create(stateData.data());
    Square central = Square::Zero();
    Matrix result = Matrix::Zero();
    const double penalty = 0.5 * std::max(local.getMaxWaveSpeed(), neighbor.getMaxWaveSpeed());
    for (std::size_t i = 0; i < std::min(N, Columns); ++i) {
      if (state.isInRange(i, i)) {
        central(i, i) = 0.5;
        result(i, i) += plus ? penalty : -penalty;
      }
    }
    result += central * coefficientMatrix;
    return result;
  };

  // read the scalars off an operator, put it back together from them, and
  // require the two to agree
  const auto requireDecomposes = [&](const Matrix& reference) {
    std::array<double, seissol::generated::FluxNumCoefficients> scalars{};
    for (std::size_t a = 0; a < scalars.size(); ++a) {
      const auto& source = seissol::generated::FluxCoefficientSources[a];
      scalars[a] = reference(source.row, source.column);
    }

    Matrix candidate = Matrix::Zero();
    for (const auto& entry : seissol::generated::FluxCoefficientEntries) {
      candidate(entry.row, entry.column) += entry.factor * scalars[entry.coefficient];
    }

    const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
    for (std::size_t row = 0; row < N; ++row) {
      for (std::size_t column = 0; column < Columns; ++column) {
        REQUIRE(candidate(row, column) == doctest::Approx(reference(row, column))
                                              .epsilon(coefficients::tolerance<Cfg>(1e-14))
                                              .scale(scale));
      }
    }
  };

  const auto check = [&](bool acousticLocal, bool acousticNeighbor, seissol::FaceType faceType) {
    for (std::size_t sample = 0; sample < 64; ++sample) {
      const auto local = draw(acousticLocal);
      // a face without another cell behind it is handed the cell's own
      // material, the way the initialization does it
      const auto neighbor = faceType == seissol::FaceType::Regular ? draw(acousticNeighbor) : local;
      // a face without another cell behind it has its neighbor operator
      // poisoned with a signalling NaN on purpose, so there is nothing to
      // decompose there
      const bool hasNeighbor = faceType == seissol::FaceType::Regular;
      for (const bool plus :
           hasNeighbor ? std::vector<bool>{true, false} : std::vector<bool>{true}) {
        requireDecomposes(fluxOperator(local, neighbor, plus, faceType));
        // the Rusanov form is only taken between two cells
        if (hasNeighbor) {
          requireDecomposes(rusanovOperator(local, neighbor, plus));
        }
      }
    }
  };

  SUBCASE("elastic against elastic") { check(false, false, seissol::FaceType::Regular); }
  SUBCASE("acoustic against elastic") { check(true, false, seissol::FaceType::Regular); }
  SUBCASE("elastic against acoustic") { check(false, true, seissol::FaceType::Regular); }
  SUBCASE("acoustic against acoustic") { check(true, true, seissol::FaceType::Regular); }
  SUBCASE("free surface") { check(false, false, seissol::FaceType::FreeSurface); }
  SUBCASE("free surface, acoustic") { check(true, true, seissol::FaceType::FreeSurface); }
}

/// The two cells sharing a face parametrise it differently, and the generated
/// fP carries the map between the two in the modal basis with a mass factor.
/// Strip the factor and read the result at the points the flux of a face is
/// integrated at, and it is a renumbering of those points, nothing more -- which
/// is what a value given at the points needs, and what a flux built from the
/// material of both sides is made of. The points and their renumbering are those of
/// the first configuration.
TEST_CASE_TEMPLATE("Face orientation renumbering" * doctest::test_suite("model"),
                   Cfg,
                   FirstConfig) {
  constexpr auto Points = seissol::generated::FaceNodes;
  constexpr auto Modes = tensor::M2inv<Cfg>::Shape[0];

  // Every matrix here comes from a matrix file, and a configuration that bundles
  // simulations stores those the other way round; the identity below is the
  // mathematical one.
  const auto atPoints =
      coefficients::mathMatrix<Cfg>(init::V2mToFaceQuad<Cfg>::view::create(
                                        const_cast<Real<Cfg>*>(init::V2mToFaceQuad<Cfg>::Values)),
                                    Points,
                                    Modes);
  const auto massInverse = coefficients::mathMatrix<Cfg>(
      init::M2inv<Cfg>::view::create(const_cast<Real<Cfg>*>(init::M2inv<Cfg>::Values)),
      Modes,
      Modes);

  REQUIRE(seissol::generated::FaceOrientations == 3);
  const auto check = [&](auto tag) {
    constexpr unsigned Orientation = decltype(tag)::value;
    const auto facePermutation = coefficients::mathMatrix<Cfg>(
        init::fP<Cfg>::template view<Orientation>::create(
            const_cast<Real<Cfg>*>(init::fP<Cfg>::Values[Orientation])),
        Modes,
        Modes);
    const std::size_t orientation = Orientation;

    // the same map without the mass factor, read at the points
    const Eigen::MatrixXd mapped = atPoints * (massInverse * facePermutation);

    // the renumbering, applied to the values at the points
    Eigen::MatrixXd renumbered = Eigen::MatrixXd::Zero(Points, Modes);
    const auto& renumbering = seissol::generated::FaceOrientationPermutations[orientation];
    for (std::size_t point = 0; point < Points; ++point) {
      renumbered.row(point) = atPoints.row(renumbering[point]);
    }

    for (std::size_t row = 0; row < Points; ++row) {
      for (std::size_t column = 0; column < Modes; ++column) {
        INFO("orientation " << orientation << " at (" << row << "," << column << ")");
        REQUIRE(
            mapped(row, column) ==
            doctest::Approx(renumbered(row, column)).epsilon(coefficients::tolerance<Cfg>(1e-10)));
      }
    }
  };
  check(std::integral_constant<unsigned, 0>{});
  check(std::integral_constant<unsigned, 1>{});
  check(std::integral_constant<unsigned, 2>{});
}

/// The source term of the solver of a configuration, put together from the scalars a
/// cell carries and the entries the generator wrote into the kernel, against
/// the tensor the solver builds for itself. The two are composed the same way
/// -- one block per relaxation mechanism, wherever that solver puts it -- so a
/// block placed at the wrong offset, or a relaxation frequency counted twice,
/// shows up here.
TEST_CASE_TEMPLATE("Source assembly from coefficients" * doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, Material>;

  if constexpr (Setup::NumSourceCoefficients > 0) {
    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng(20260927);
    constexpr std::size_t Size = coefficients::sourceTensorSize<Cfg>();

    for (std::size_t sample = 0; sample < 16; ++sample) {
      const auto material = coefficients::configuredMaterial<Material>(rng);

      std::array<real, Size> referenceData{};
      auto reference = coefficients::sourceTensorView<Cfg>(referenceData.data());
      Setup::getTransposedSourceCoefficientTensor(material, reference);

      std::array<real, Size> candidateData{};
      auto candidate = coefficients::sourceTensorView<Cfg>(candidateData.data());
      candidate.setZero();
      const auto scalars = Setup::getSourceCoefficients(material);
      coefficients::writeSource<Cfg>(candidate, scalars);

      const double scale = std::max(1.0, coefficients::largest(referenceData));
      for (std::size_t i = 0; i < referenceData.size(); ++i) {
        REQUIRE(candidateData.at(i) == doctest::Approx(referenceData.at(i))
                                           .epsilon(coefficients::tolerance<Cfg>(1e-13))
                                           .scale(scale));
      }
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("Star assembly from coefficients" * doctest::test_suite("model"),
                          Cfg,
                          StarAssembly) {
  using real = Real<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260927);
  std::uniform_real_distribution<double> positive(0.5, 5.0);
  std::normal_distribution<double> gauss(0.0, 1.0);

  for (std::size_t sample = 0; sample < 64; ++sample) {
    const auto material =
        coefficients::elastic(positive(rng) * 1000.0, positive(rng) * 1e10, positive(rng) * 1e10);
    const double gradient[3] = {gauss(rng), gauss(rng), gauss(rng)};

    // what the setup of the cells builds without the factored star: the three directional
    // matrices, each scaled by its row of the Jacobian
    std::array<std::array<real, tensor::star<Cfg>::size(0)>, 3> directional{};
    for (unsigned dim = 0; dim < 3; ++dim) {
      auto view = init::star<Cfg>::template view<0>::create(directional.at(dim).data());
      seissol::model::MaterialSetup<
          seissol::model::ElasticMaterial>::getTransposedCoefficientMatrix(material, dim, view);
    }

    std::array<real, tensor::star<Cfg>::size(0)> assembledData{};
    auto view = init::star<Cfg>::template view<0>::create(assembledData.data());
    const auto coefficients = seissol::model::getStarCoefficients<Cfg>(material);
    seissol::model::assembleStarMatrix<Cfg, seissol::model::ElasticMaterial>(
        coefficients.data(), gradient, view);

    for (std::size_t idx = 0; idx < assembledData.size(); ++idx) {
      const double reference = gradient[0] * directional[0].at(idx) +
                               gradient[1] * directional[1].at(idx) +
                               gradient[2] * directional[2].at(idx);
      const double scale = std::max(1.0, std::abs(reference));
      REQUIRE(assembledData.at(idx) ==
              doctest::Approx(reference).epsilon(coefficients::tolerance<Cfg>(1e-13)).scale(scale));
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(StarAssembly, ConfigsOfMaterial<model::MaterialType::Elastic>);

TEST_CASE_TEMPLATE("Face rotation structure" * doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // The face rotation is stored by its pattern, and its inverse is a function of
  // the forward matrix rather than an independent one. Both are properties of
  // how the rotation is built, so they are checked here: a flux that wants the
  // rotation per face node can rely on them and keep one matrix instead of two.
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using SolverT = kernels::SolverOf<Cfg>;

  // A face takes an arbitrary orthonormal frame -- the normal is a face normal
  // and the first tangent one of its edges -- so nothing may lean on a
  // particular choice of tangents.
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260927);
  std::normal_distribution<double> gauss(0.0, 1.0);

  for (std::size_t sample = 0; sample < 64; ++sample) {
    Eigen::Matrix3d gaussian;
    for (unsigned row = 0; row < 3; ++row) {
      for (unsigned column = 0; column < 3; ++column) {
        gaussian(row, column) = gauss(rng);
      }
    }
    Eigen::Matrix3d frame = Eigen::HouseholderQR<Eigen::Matrix3d>(gaussian).householderQ();
    if (frame.determinant() < 0.0) {
      frame.col(2) *= -1.0;
    }
    const CoordinateT normal{frame(0, 0), frame(1, 0), frame(2, 0)};
    const CoordinateT tangent1{frame(0, 1), frame(1, 1), frame(2, 1)};
    const CoordinateT tangent2{frame(0, 2), frame(1, 2), frame(2, 2)};

    alignas(Alignment) std::array<real, tensor::T<Cfg>::size()> forwardData{};
    alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> inverseData{};
    auto forwardView = init::T<Cfg>::view::create(forwardData.data());
    auto inverseView = init::Tinv<Cfg>::view::create(inverseData.data());
    seissol::model::getFaceRotationMatrix<Cfg>(
        normal, tangent1, tangent2, forwardView, inverseView);

    const auto densify = [](auto& view, std::size_t rows, std::size_t columns) {
      Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(rows, columns);
      for (std::size_t row = 0; row < rows; ++row) {
        for (std::size_t column = 0; column < columns; ++column) {
          if (view.isInRange(row, column)) {
            matrix(row, column) = view(row, column);
          }
        }
      }
      return matrix;
    };
    const Eigen::MatrixXd forward =
        densify(forwardView, forwardView.shape(0), forwardView.shape(1));
    const Eigen::MatrixXd inverse =
        densify(inverseView, inverseView.shape(0), inverseView.shape(1));

    // One dense block per quantity group, and nothing outside them -- not
    // merely numerically zero, but absent from the storage. A GPU build served
    // by gemmforge/chainforge keeps the rotation as a full square, since those
    // read their operands as dense; there the rest has to be zero.
    constexpr bool Packed =
        tensor::T<Cfg>::size() < tensor::T<Cfg>::Shape[0] * tensor::T<Cfg>::Shape[1];
    std::size_t offset = 0;
    for (const auto& group : Material::template RotationGroups<SolverT>) {
      const std::size_t extent = group.extent();
      for (std::size_t row = 0; row < forwardView.shape(0); ++row) {
        for (std::size_t column = offset; column < offset + extent; ++column) {
          const bool inBlock = row >= offset && row < offset + extent;
          if (Packed) {
            REQUIRE(forwardView.isInRange(row, column) == inBlock);
          } else if (!inBlock) {
            REQUIRE(forward(row, column) == 0.0);
          }
        }
      }
      offset += extent;
    }

    // The inverse undoes the forward rotation on the quantities it spans. Where
    // the two span different sets -- a solver that rotates one anelastic block
    // forwards and none back -- that is the leading square of the forward one.
    const auto inverted = static_cast<std::size_t>(inverseView.shape(0));
    const Eigen::MatrixXd product = inverse * forward.topLeftCorner(inverted, inverted);
    for (std::size_t row = 0; row < inverted; ++row) {
      for (std::size_t column = 0; column < inverted; ++column) {
        const double expected = (row == column) ? 1.0 : 0.0;
        REQUIRE(std::abs(product(row, column) - expected) < coefficients::tolerance<Cfg>(1e-12));
      }
    }

    // Per group, the inverse follows from the forward matrix alone: a rotated
    // vector is orthogonal, so its inverse is its transpose, and a symmetric
    // second-order tensor in Voigt form differs from the transpose by the
    // weights of its shear components.
    offset = 0;
    for (const auto& group : Material::template InverseRotationGroups<SolverT>) {
      const std::size_t extent = group.extent();
      const Eigen::MatrixXd block = forward.block(offset, offset, extent, extent);
      const Eigen::MatrixXd inverseBlock = inverse.block(offset, offset, extent, extent);
      Eigen::VectorXd weights = Eigen::VectorXd::Ones(extent);
      if (group.kind == seissol::model::QuantityKind::SymTensor2) {
        for (std::size_t component = 3; component < extent; ++component) {
          weights(component) = 0.5;
        }
      }
      const Eigen::MatrixXd derived =
          weights.asDiagonal() * block.transpose() * weights.cwiseInverse().asDiagonal();
      for (std::size_t row = 0; row < extent; ++row) {
        for (std::size_t column = 0; column < extent; ++column) {
          // the two are built from the same products of the same frame, so the
          // agreement is exact rather than merely close
          REQUIRE(derived(row, column) == inverseBlock(row, column));
        }
      }
      offset += extent;
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COEFFICIENTSTRUCTURE_T_H_
