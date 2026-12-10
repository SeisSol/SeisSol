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

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/EnergyQuadrature.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h"
#include "WavePropagation/Solver/Storage.h"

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
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  alignas(Alignment) std::array<real, tensor::momentQ<Cfg>::size()> linData{};
  runtime::kernel::momentQCompute linKrnl;
  linKrnl.Q = runtime::init::Q::view(Variant, dofs.dofs.data());
  linKrnl.momentQ = runtime::init::momentQ::view(Variant, linData.data());
  linKrnl.execute(Variant);

  alignas(Alignment) std::array<real, tensor::momentQQ<Cfg>::size()> quadData{};
  runtime::kernel::momentQQCompute quadKrnl;
  quadKrnl.Q = runtime::init::Q::view(Variant, dofs.dofs.data());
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
    alignas(Alignment) std::array<real, tensor::dofsQP<Cfg>::size()> atPointsData{};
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

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALENERGY_T_H_
