// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALENERGY_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALENERGY_T_H_

// The volume energies of a material that varies inside a cell are integrated
// point by point, each point with the material there. A material that does not
// vary has to give what the cell moments give, and a density that varies has
// to be read at the points it is integrated at: a sample taken for the wrong
// point, or an interpolation that misses a parameter, shows up in either.
// The energies of a damaged material are taken of what a cell transports, and
// one of them of a moment that is weighted with the damage.

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/EnergyQuadrature.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <string_view>
#include <type_traits>

namespace seissol::unit_test {

namespace nodalenergy {

template <typename Cfg>
using Energy = model::EnergyCompute<model::MaterialOf<Cfg>>;
template <typename Cfg>
using Quadrature = writer::EnergyQuadrature<Cfg>;

template <typename Cfg>
constexpr double Tolerance = std::is_same_v<Real<Cfg>, double> ? 1e-10 : 1e-4;
/// What a material interpolated to a point may be off by, which follows the
/// precision the interpolation is stored in.
template <typename Cfg>
constexpr double MaterialTolerance = std::is_same_v<Real<Cfg>, double> ? 1e-10 : 1e-5;

/// A point of a set given as a points x 3 matrix. A row that is zero, such as
/// a vertex at the origin, may be left out of the storage, so every entry is
/// read through the range of the view.
template <typename ViewT>
std::array<double, 3> pointOf(const ViewT& view, std::size_t row) {
  std::array<double, 3> point{};
  for (std::size_t j = 0; j < 3; ++j) {
    if (view.isInRange(row, j)) {
      point[j] = view(row, j);
    }
  }
  return point;
}

/// Random degrees of freedom, and the anelastic ones where the configuration has them.
template <typename Cfg>
struct Dofs {
  using real = Real<Cfg>;
  static constexpr bool Anelastic = Cfg::Solver == SolverType::LinearCKAnelastic;
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs{};
  // the anelastic variables of the solver that keeps them apart (one real elsewhere, where none
  // reads them)
  alignas(Alignment) std::array<real, Anelastic ? kernels::size<tensor::Qane<Cfg>>() : 1> dofsAne{};
  [[nodiscard]] const real* anelastic() const { return Anelastic ? dofsAne.data() : nullptr; }

  explicit Dofs(std::mt19937& rng) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    for (auto& value : dofs) {
      value = static_cast<real>(gauss(rng));
    }
    if constexpr (Anelastic) {
      // the anelastic variables are strain rates, far smaller than the stresses
      for (auto& value : dofsAne) {
        value = static_cast<real>(1e-9 * gauss(rng));
      }
    }
  }
};

/// What the output gives for a cell whose material is the same everywhere.
template <typename Cfg>
std::array<double, Quadrature<Cfg>::Count> fromMoments(const model::MaterialOf<Cfg>& material,
                                                       const Dofs<Cfg>& dofs) {
  constexpr auto Variant = configIdOf<Cfg>();
  alignas(Alignment) std::array<double, tensor::momentQ<Cfg>::size()> linData{};
  runtime::kernel::momentQCompute linKrnl;
  linKrnl.I = runtime::init::I::view(Variant, dofs.dofs.data());
  linKrnl.momentQ = runtime::init::momentQ::view(Variant, linData.data());
  linKrnl.execute(Variant);

  alignas(Alignment) std::array<double, tensor::momentQQ<Cfg>::size()> quadData{};
  runtime::kernel::momentQQCompute quadKrnl;
  quadKrnl.I = runtime::init::I::view(Variant, dofs.dofs.data());
  quadKrnl.momentQQ = runtime::init::momentQQ::view(Variant, quadData.data());
  quadKrnl.execute(Variant);

  const auto moments =
      Energy<Cfg>::template computeMoments<Cfg>(dofs.dofs.data(), dofs.anelastic());
  const auto data = Energy<Cfg>::template initEnergyData<Cfg>(material);

  auto lin = init::momentQ<Cfg>::view::create(linData.data());
  auto quad = init::momentQQ<Cfg>::view::create(quadData.data());
  std::array<double, Quadrature<Cfg>::Count> result{};
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    const auto values =
        Energy<Cfg>::template computeEnergies<Cfg>(material,
                                                   data,
                                                   multisim::simtensor<Cfg>(lin, sim),
                                                   multisim::simtensor<Cfg>(quad, sim),
                                                   moments,
                                                   sim);
    for (std::size_t i = 0; i < values.size(); ++i) {
      result[values.size() * sim + i] = values[i];
    }
  }
  return result;
}

/// Random values of what a damaged cell transports: strains of 1e-4 and stresses of 1e7, so that
/// the terms of an energy have about the same size, and a damage of a tenth.
template <typename Cfg>
struct Transported {
  using real = Real<Cfg>;
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> data{};

  explicit Transported(std::mt19937& rng) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    auto view = init::I<Cfg>::view::create(data.data());
    for (std::size_t quantity = 0; quantity < view.shape(1); ++quantity) {
      for (std::size_t basis = 0; basis < view.shape(0); ++basis) {
        view(basis, quantity) = static_cast<real>(scaleOf(quantity) * gauss(rng));
      }
    }
  }

  private:
  static double scaleOf(std::size_t quantity) {
    if (quantity >= Energy<Cfg>::StrainIdx && quantity < Energy<Cfg>::StrainIdx + 6) {
      return 1e-4;
    }
    if (quantity >= Energy<Cfg>::StressIdx && quantity < Energy<Cfg>::StressIdx + 6) {
      return 1e7;
    }
    if (quantity == Energy<Cfg>::AlphaIdx || quantity == Energy<Cfg>::BreakageIdx) {
      return 0.1;
    }
    return 1.0;
  }
};

/// What the output gives for a damaged cell whose material is the same everywhere.
template <typename Cfg>
std::array<double, Quadrature<Cfg>::Count>
    fromWeightedMoments(const model::MaterialOf<Cfg>& material,
                        const Transported<Cfg>& transported) {
  constexpr auto Variant = configIdOf<Cfg>();
  alignas(Alignment) std::array<double, tensor::momentQ<Cfg>::size()> linData{};
  runtime::kernel::momentQCompute linKrnl;
  linKrnl.I = runtime::init::I::view(Variant, transported.data.data());
  linKrnl.momentQ = runtime::init::momentQ::view(Variant, linData.data());
  linKrnl.execute(Variant);

  alignas(Alignment) std::array<double, tensor::momentQQ<Cfg>::size()> quadData{};
  runtime::kernel::momentQQCompute quadKrnl;
  quadKrnl.I = runtime::init::I::view(Variant, transported.data.data());
  quadKrnl.momentQQ = runtime::init::momentQQ::view(Variant, quadData.data());
  quadKrnl.execute(Variant);

  // the damage as the weight
  alignas(Alignment) std::array<double, tensor::energyWeight<Cfg>::size()> weightData{};
  auto weight = init::energyWeight<Cfg>::view::create(weightData.data());
  const auto columns = init::I<Cfg>::view::create(transported.data.data());
  for (std::size_t basis = 0; basis < weight.shape(0); ++basis) {
    weight(basis) = columns(basis, Energy<Cfg>::WeightColumn);
  }
  alignas(Alignment) std::array<double, tensor::momentQQweighted<Cfg>::size()> weightedData{};
  kernel::momentQQweightedCompute<Cfg> weightedKrnl;
  weightedKrnl.bindGlobals(seissol::Pool<Cfg>::host());
  weightedKrnl.I = transported.data.data();
  weightedKrnl.energyWeight = weightData.data();
  weightedKrnl.momentQQweighted = weightedData.data();
  weightedKrnl.execute();

  return Energy<Cfg>::template computeEnergies<Cfg>(
      material,
      Energy<Cfg>::template initEnergyData<Cfg>(material),
      init::momentQ<Cfg>::view::create(linData.data()),
      init::momentQQ<Cfg>::view::create(quadData.data()),
      init::momentQQweighted<Cfg>::view::create(weightedData.data()),
      Energy<Cfg>::template computeMoments<Cfg>(transported.data.data(), nullptr),
      0);
}

/// What the terms of an energy that is a difference of others amount to.
template <typename Cfg>
double magnitudeOf(const std::array<double, Quadrature<Cfg>::Count>& values) {
  return std::abs(values[Energy<Cfg>::FreeIdx]) + std::abs(values[Energy<Cfg>::UndamagedIdx]) +
         std::abs(values[Energy<Cfg>::OnsetIdx]);
}

/// The symmetric tensor of six values in the order xx, yy, zz, xy, yz, xz.
template <typename ReadT>
Eigen::Matrix3d symmetric(const ReadT& read) {
  Eigen::Matrix3d result;
  result << read(0), read(3), read(5), read(3), read(1), read(4), read(5), read(4), read(2);
  return result;
}

} // namespace nodalenergy

TEST_CASE_TEMPLATE_DEFINE("Nodal energies of a material that does not vary" *
                              doctest::test_suite("model"),
                          Cfg,
                          NodalEnergiesConstant) {
  using namespace nodalenergy;
  using Material = model::MaterialOf<Cfg>;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260928);
  const Quadrature<Cfg> quadrature;

  for (std::size_t attempt = 0; attempt < 4; ++attempt) {
    const auto material = coefficients::configuredMaterial<Material>(rng);
    std::array<Material, LTS::MaterialNodes<Cfg>> samples;
    samples.fill(material);
    const Dofs<Cfg> dofs(rng);

    const auto expected = fromMoments<Cfg>(material, dofs);
    std::array<double, Quadrature<Cfg>::Points> shearModulus{};
    const auto actual =
        quadrature.energies(samples, dofs.dofs.data(), dofs.anelastic(), shearModulus);

    for (std::size_t i = 0; i < expected.size(); ++i) {
      CAPTURE(i);
      REQUIRE(actual[i] == doctest::Approx(expected[i]).epsilon(Tolerance<Cfg>));
    }
    for (const auto modulus : shearModulus) {
      REQUIRE(modulus == doctest::Approx(material.getMuBar()).epsilon(MaterialTolerance<Cfg>));
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalEnergiesConstant, LinearConfigs);

TEST_CASE_TEMPLATE_DEFINE("Nodal energies read the material where they integrate" *
                              doctest::test_suite("model"),
                          Cfg,
                          NodalEnergiesVarying) {
  using namespace nodalenergy;
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;

  // the density of a poroelastic material enters the kinetic energy together
  // with the fluid, which is beside the point here
  if constexpr (!std::is_base_of_v<seissol::model::PoroElasticMaterial, Material>) {
    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng(20260929);
    const Quadrature<Cfg> quadrature;
    constexpr auto Points = Quadrature<Cfg>::Points;
    constexpr auto EnergyCount = Energy<Cfg>::EnergyCount;

    // a field of degree two, or one where the basis does not reach that,
    // which every sample set carries exactly
    constexpr double Quadratic = Cfg::ConvergenceOrder > 2 ? 1.0 : 0.0;
    const auto field = [&](const double* point) {
      return 1.0 + 0.3 * point[0] - 0.2 * point[1] + 0.5 * point[2] +
             Quadratic * 0.4 * point[0] * point[2];
    };
    const bool hasShearModulus = Material::ParameterMap.count("mu") > 0;

    const auto material = coefficients::configuredMaterial<Material>(rng);
    std::array<Material, LTS::MaterialNodes<Cfg>> samples;
    const auto nodes =
        init::materialNodes<Cfg>::view::create(const_cast<real*>(init::materialNodes<Cfg>::Values));
    for (std::size_t node = 0; node < LTS::MaterialNodes<Cfg>; ++node) {
      const auto point = pointOf(nodes, node);
      samples[node] = material;
      samples[node].rho = material.rho * field(point.data());
      if (hasShearModulus) {
        samples[node].*Material::ParameterMap.at("mu") = material.getMuBar() * field(point.data());
      }
    }
    const Dofs<Cfg> dofs(rng);

    std::array<double, Points> shearModulus{};
    const auto actual =
        quadrature.energies(samples, dofs.dofs.data(), dofs.anelastic(), shearModulus);

    std::array<std::array<double, 3>, Points> points{};
    double weights[Points]{};
    seissol::quadrature::tetrahedronQuadrature(points.data(), weights, Cfg::ConvergenceOrder + 1);

    constexpr auto Variant = configIdOf<Cfg>();
    alignas(Alignment) std::array<double, tensor::dofsQP<Cfg>::size()> atPointsData{};
    runtime::kernel::evalAtQP evalKrnl;
    evalKrnl.Q = runtime::init::Q::view(Variant, dofs.dofs.data());
    evalKrnl.dofsQP = runtime::init::dofsQP::view(Variant, atPointsData.data());
    evalKrnl.execute(Variant);
    auto atPoints = init::dofsQP<Cfg>::view::create(atPointsData.data());

    // whichever of the two a material reports its kinetic energy as
    std::array<std::size_t, 2> kinetic{EnergyCount, EnergyCount};
    for (std::size_t i = 0; i < EnergyCount; ++i) {
      if (Energy<Cfg>::Energies[i].name == std::string_view("elastic_kinetic_energy")) {
        kinetic[0] = i;
      }
      if (Energy<Cfg>::Energies[i].name == std::string_view("acoustic_kinetic_energy")) {
        kinetic[1] = i;
      }
    }

    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto values = multisim::simtensor<Cfg>(atPoints, sim);
      double expected = 0;
      for (std::size_t point = 0; point < Points; ++point) {
        double velocitySq = 0;
        for (std::size_t i = 0; i < 3; ++i) {
          const double velocity = values(point, Material::VelocityOffset + i);
          velocitySq += velocity * velocity;
        }
        expected += weights[point] * 0.5 * material.rho * field(points[point].data()) * velocitySq;
      }

      double reported = 0;
      for (const auto index : kinetic) {
        if (index < EnergyCount) {
          reported += actual[EnergyCount * sim + index];
        }
      }
      REQUIRE(reported == doctest::Approx(expected).epsilon(Tolerance<Cfg>));
    }

    if (hasShearModulus) {
      for (std::size_t point = 0; point < Points; ++point) {
        REQUIRE(shearModulus[point] ==
                doctest::Approx(material.getMuBar() * field(points[point].data()))
                    .epsilon(MaterialTolerance<Cfg>));
      }
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalEnergiesVarying, LinearConfigs);

TEST_CASE_TEMPLATE_DEFINE("Nodal energies of a damaged material that does not vary" *
                              doctest::test_suite("model"),
                          Cfg,
                          NodalEnergiesDamagedConstant) {
  using namespace nodalenergy;
  using Material = model::MaterialOf<Cfg>;
  using E = Energy<Cfg>;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261224);
  const Quadrature<Cfg> quadrature;

  for (const double held : {0.0, 1.0, 0.0, 1.0}) {
    auto material = coefficients::configuredMaterial<Material>(rng);
    material.backgroundHeld = held;
    std::array<Material, LTS::MaterialNodes<Cfg>> samples;
    samples.fill(material);
    REQUIRE_FALSE(quadrature.varies(samples));
    const Transported<Cfg> transported(rng);

    const auto expected = fromWeightedMoments<Cfg>(material, transported);
    std::array<double, Quadrature<Cfg>::Points> shearModulus{};
    const auto actual =
        quadrature.energies(samples, transported.data.data(), nullptr, shearModulus);

    const auto magnitude = magnitudeOf<Cfg>(expected);
    for (std::size_t i = 0; i < expected.size(); ++i) {
      CAPTURE(i);
      const bool weighted = i == E::OnsetIdx || i == E::RootIdx;
      if (weighted && Cfg::ConvergenceOrder > 4) {
        // the product of three fields is beyond the degree of the quadrature
        continue;
      }
      const bool difference = weighted || i == E::ReleasedIdx;
      REQUIRE(
          actual[i] ==
          doctest::Approx(expected[i]).epsilon(Tolerance<Cfg>).scale(difference ? magnitude : 0.0));
    }

    // any parameter that differs at one point only has the cell integrated point by point
    for (const auto& parameter : Material::ParameterMap) {
      auto varied = samples;
      varied.back().*parameter.second *= 1.01;
      CAPTURE(parameter.first);
      REQUIRE(quadrature.varies(varied) == (material.*parameter.second != 0.0));
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalEnergiesDamagedConstant, ConfigsOfSolver<SolverType::NonLinearCK>);

TEST_CASE_TEMPLATE_DEFINE("Nodal energies of a damaged material that varies in a curved cell" *
                              doctest::test_suite("model"),
                          Cfg,
                          NodalEnergiesDamagedVarying) {
  using namespace nodalenergy;
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using E = Energy<Cfg>;
  constexpr auto Points = Quadrature<Cfg>::Points;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261225);
  const Quadrature<Cfg> quadrature;

  // every parameter follows a field of its own that every sample set carries exactly
  constexpr double Quadratic = Cfg::ConvergenceOrder > 2 ? 1.0 : 0.0;
  const auto fieldOf = [&](std::size_t parameter, const std::array<double, 3>& point) {
    const double turn = 0.7 * static_cast<double>(parameter);
    return 1.0 + 0.3 * std::cos(turn) * point[0] - 0.2 * std::sin(turn) * point[1] +
           0.1 * point[2] + Quadratic * 0.4 * std::sin(turn + 1.0) * point[0] * point[2];
  };
  const std::array<double Material::*, 11> parameters{&Material::rho,
                                                      &Material::lambda0,
                                                      &Material::mu0,
                                                      &Material::gammaR,
                                                      &Material::xi0,
                                                      &Material::epsInitXX,
                                                      &Material::epsInitYY,
                                                      &Material::epsInitZZ,
                                                      &Material::epsInitXY,
                                                      &Material::epsInitYZ,
                                                      &Material::epsInitXZ};
  const auto materialAt = [&](const Material& material, const std::array<double, 3>& point) {
    Material local = material;
    for (std::size_t i = 0; i < parameters.size(); ++i) {
      local.*parameters[i] *= fieldOf(i, point);
    }
    return local;
  };

  std::array<std::array<double, 3>, Points> points{};
  double weights[Points]{};
  seissol::quadrature::tetrahedronQuadrature(points.data(), weights, Cfg::ConvergenceOrder + 1);
  std::array<double, Points> jacobians{};
  for (std::size_t point = 0; point < Points; ++point) {
    jacobians[point] = 2.0 + 0.5 * points[point][0] - 0.8 * points[point][1] * points[point][2];
  }

  for (const double held : {0.0, 1.0}) {
    auto material = coefficients::configuredMaterial<Material>(rng);
    material.backgroundHeld = held;
    std::array<Material, LTS::MaterialNodes<Cfg>> samples;
    const auto nodes =
        init::materialNodes<Cfg>::view::create(const_cast<real*>(init::materialNodes<Cfg>::Values));
    for (std::size_t node = 0; node < LTS::MaterialNodes<Cfg>; ++node) {
      samples[node] = materialAt(material, pointOf(nodes, node));
    }
    REQUIRE(quadrature.varies(samples));
    const Transported<Cfg> transported(rng);

    std::array<double, Points> shearModulus{};
    const auto actual =
        quadrature.energies(samples, transported.data.data(), nullptr, shearModulus, jacobians);

    alignas(Alignment) std::array<double, tensor::transportQP<Cfg>::size()> atPointsData{};
    kernel::evalTransportAtQP<Cfg> evalKrnl;
    evalKrnl.bindGlobals(seissol::Pool<Cfg>::host());
    evalKrnl.I = transported.data.data();
    evalKrnl.transportQP = atPointsData.data();
    evalKrnl.execute();
    const auto values = init::transportQP<Cfg>::view::create(atPointsData.data());

    std::array<double, Quadrature<Cfg>::Count> expected{};
    for (std::size_t point = 0; point < Points; ++point) {
      const auto local = materialAt(material, points[point]);
      const auto at = [&](std::size_t offset) {
        return
            [&values, point, offset](std::size_t i) -> double { return values(point, offset + i); };
      };
      const auto velocity = at(E::VelocityIdx);
      const Eigen::Vector3d v(velocity(0), velocity(1), velocity(2));
      const std::array<double, 6> initialValues{local.epsInitXX,
                                                local.epsInitYY,
                                                local.epsInitZZ,
                                                local.epsInitXY,
                                                local.epsInitYZ,
                                                local.epsInitXZ};
      const Eigen::Matrix3d initial = symmetric([&](std::size_t i) { return initialValues[i]; });
      const Eigen::Matrix3d strain = symmetric(at(E::StrainIdx)) + initial;
      const Eigen::Matrix3d background =
          local.lambda0 * initial.trace() * Eigen::Matrix3d::Identity() + 2.0 * local.mu0 * initial;
      const Eigen::Matrix3d stress = symmetric(at(E::StressIdx)) + held * background;
      const double damage = values(point, E::AlphaIdx);

      const double weight = weights[point] * jacobians[point];
      const double free = 0.5 * stress.cwiseProduct(strain).sum();
      const double undamaged =
          0.5 * local.lambda0 * strain.trace() * strain.trace() + local.mu0 * strain.squaredNorm();
      const double onset = local.gammaR * local.xi0 * damage * strain.squaredNorm();
      expected[E::MomentumXIdx] += weight * local.rho * v(0);
      expected[E::MomentumYIdx] += weight * local.rho * v(1);
      expected[E::MomentumZIdx] += weight * local.rho * v(2);
      expected[E::KineticIdx] += weight * 0.5 * local.rho * v.squaredNorm();
      expected[E::FreeIdx] += weight * free;
      expected[E::UndamagedIdx] += weight * undamaged;
      expected[E::ReleasedIdx] += weight * (undamaged - free);
      expected[E::OnsetIdx] += weight * onset;
      expected[E::RootIdx] += weight * (undamaged - free - onset);
      expected[E::MeanDamageIdx] += weight * damage;
      expected[E::MeanBreakageIdx] += weight * values(point, E::BreakageIdx);
    }

    const auto magnitude = magnitudeOf<Cfg>(expected);
    for (std::size_t i = 0; i < expected.size(); ++i) {
      CAPTURE(i);
      const bool difference = i == E::OnsetIdx || i == E::RootIdx || i == E::ReleasedIdx;
      // (the positions of the samples are in the precision of the configuration)
      REQUIRE(actual[i] == doctest::Approx(expected[i])
                               .epsilon(MaterialTolerance<Cfg>)
                               .scale(difference ? magnitude : 0.0));
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalEnergiesDamagedVarying, ConfigsOfSolver<SolverType::NonLinearCK>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALENERGY_T_H_
