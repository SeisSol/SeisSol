// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Numerical/BasisFunction.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "MassMatrix.h"
#include "ReferenceSum.h"
#include "TestConfigs.h"

#include <array>
#include <cstddef>
#include <random>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("The moments of the unknowns are in double precision" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr auto Variant = configIdOf<Cfg>();
  const MassMatrix<Cfg> mass;

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  // (what a cell transports, which is its state where the flux of the solver is linear)
  alignas(Alignment) Real<Cfg> dofs[tensor::I<Cfg>::size()]{};
  auto dofsView = init::I<Cfg>::view::create(dofs);
  fillRandom(dofsView, generator);

  alignas(Alignment) double linear[tensor::momentQ<Cfg>::size()]{};
  runtime::kernel::momentQCompute linearKrnl;
  linearKrnl.momentQ = runtime::init::momentQ::view(Variant, linear);
  linearKrnl.I = runtime::init::I::view(Variant, dofs);
  linearKrnl.execute(Variant);
  auto linearView = init::momentQ<Cfg>::view::create(linear);

  alignas(Alignment) double quadratic[tensor::momentQQ<Cfg>::size()]{};
  runtime::kernel::momentQQCompute quadraticKrnl;
  quadraticKrnl.momentQQ = runtime::init::momentQQ::view(Variant, quadratic);
  quadraticKrnl.I = runtime::init::I::view(Variant, dofs);
  quadraticKrnl.execute(Variant);
  auto quadraticView = init::momentQQ<Cfg>::view::create(quadratic);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto q = multisim::simtensor<Cfg>(dofsView, sim);
    const auto momentQ = multisim::simtensor<Cfg>(linearView, sim);
    const auto momentQQ = multisim::simtensor<Cfg>(quadraticView, sim);
    for (std::size_t i = 0; i < q.shape(1); ++i) {
      CAPTURE(i);
      ReferenceSum integral;
      for (std::size_t k = 0; k < mass.Count; ++k) {
        for (std::size_t l = 0; l < mass.Count; ++l) {
          integral.add(basis_function::constantCoefficient(l) * mass(l, k) * q(k, i));
        }
      }
      CHECK(momentQ(0, i) == integral.approx());

      for (std::size_t j = 0; j < q.shape(1); ++j) {
        CAPTURE(j);
        ReferenceSum product;
        for (std::size_t k = 0; k < mass.Count; ++k) {
          for (std::size_t l = 0; l < mass.Count; ++l) {
            product.add(mass(k, l) * q(k, i) * q(l, j));
          }
        }
        CHECK(momentQQ(i, j) == product.approx());
      }
    }
  }
}

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
TEST_CASE_TEMPLATE_DEFINE("The moments of the anelastic unknowns are in double precision" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          AnelasticMomentsPrecision) {
  constexpr auto Variant = configIdOf<Cfg>();
  const MassMatrix<Cfg> mass;

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  alignas(Alignment) Real<Cfg> dofs[tensor::Q<Cfg>::size()]{};
  auto dofsView = init::Q<Cfg>::view::create(dofs);
  fillRandom(dofsView, generator);
  alignas(Alignment) Real<Cfg> dofsAne[tensor::Qane<Cfg>::size()]{};
  auto dofsAneView = init::Qane<Cfg>::view::create(dofsAne);
  fillRandom(dofsAneView, generator);

  alignas(Alignment) double anelastic[tensor::momentQaneQane<Cfg>::size()]{};
  runtime::kernel::momentQaneQaneCompute anelasticKrnl;
  anelasticKrnl.momentQaneQane = runtime::init::momentQaneQane::view(Variant, anelastic);
  anelasticKrnl.Qane = runtime::init::Qane::view(Variant, dofsAne);
  anelasticKrnl.execute(Variant);
  auto anelasticView = init::momentQaneQane<Cfg>::view::create(anelastic);

  alignas(Alignment) double cross[tensor::momentQQane<Cfg>::size()]{};
  runtime::kernel::momentQQaneCompute crossKrnl;
  crossKrnl.momentQQane = runtime::init::momentQQane::view(Variant, cross);
  crossKrnl.Q = runtime::init::Q::view(Variant, dofs);
  crossKrnl.Qane = runtime::init::Qane::view(Variant, dofsAne);
  crossKrnl.execute(Variant);
  auto crossView = init::momentQQane<Cfg>::view::create(cross);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto q = multisim::simtensor<Cfg>(dofsView, sim);
    const auto qAne = multisim::simtensor<Cfg>(dofsAneView, sim);
    const auto momentQaneQane = multisim::simtensor<Cfg>(anelasticView, sim);
    const auto momentQQane = multisim::simtensor<Cfg>(crossView, sim);
    for (std::size_t n = 0; n < qAne.shape(2); ++n) {
      CAPTURE(n);
      for (std::size_t j = 0; j < qAne.shape(1); ++j) {
        CAPTURE(j);
        // the mass matrix times the coefficients of the anelastic unknown j of the mechanism n
        const auto productWith = [&](auto&& coefficient) {
          ReferenceSum product;
          for (std::size_t k = 0; k < mass.Count; ++k) {
            for (std::size_t l = 0; l < mass.Count; ++l) {
              product.add(mass(k, l) * coefficient(k) * qAne(l, j, n));
            }
          }
          return product.approx();
        };
        for (std::size_t i = 0; i < q.shape(1); ++i) {
          CAPTURE(i);
          CHECK(momentQQane(i, j, n) == productWith([&](std::size_t k) { return q(k, i); }));
        }
        for (std::size_t m = 0; m < qAne.shape(2); ++m) {
          CAPTURE(m);
          for (std::size_t i = 0; i < qAne.shape(1); ++i) {
            CAPTURE(i);
            CHECK(momentQaneQane(i, j, m, n) ==
                  productWith([&](std::size_t k) { return qAne(k, i, m); }));
          }
        }
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(AnelasticMomentsPrecision, ConfigsOfSolver<SolverType::LinearCKAnelastic>);
#endif // SEISSOL_KERNELS_LINEARCKANELASTIC

TEST_CASE_TEMPLATE("The square of a face displacement is in double precision" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  alignas(Alignment) real rotation[tensor::displacementRotationMatrix<Cfg>::size()]{};
  auto rotationView = init::displacementRotationMatrix<Cfg>::view::create(rotation);
  fillRandom(rotationView, generator);

  // the same displacement at all nodes of the face
  alignas(Alignment) real displacement[tensor::rotatedFaceDisplacement<Cfg>::size()]{};
  auto displacementView = init::rotatedFaceDisplacement<Cfg>::view::create(displacement);
  fillRandom(displacementView, generator);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto nodes = multisim::simtensor<Cfg>(displacementView, sim);
    for (std::size_t node = 1; node < nodes.shape(0); ++node) {
      for (std::size_t p = 0; p < Cell::Dim; ++p) {
        nodes(node, p) = nodes(0, p);
      }
    }
  }

  alignas(Alignment) double squared[tensor::faceDisplacementSquared<Cfg>::size()]{};
  runtime::kernel::faceDisplacementSquaredCompute krnl;
  krnl.rotatedFaceDisplacement =
      runtime::init::rotatedFaceDisplacement::view(Variant, displacement);
  krnl.displacementRotationMatrix =
      runtime::init::displacementRotationMatrix::view(Variant, rotation);
  krnl.faceDisplacementSquared = runtime::init::faceDisplacementSquared::view(Variant, squared);
  krnl.execute(Variant);
  auto squaredView = init::faceDisplacementSquared<Cfg>::view::create(squared);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto nodes = multisim::simtensor<Cfg>(displacementView, sim);
    const auto integral = multisim::simtensor<Cfg>(squaredView, sim);
    for (std::size_t n = 0; n < Cell::Dim; ++n) {
      CAPTURE(n);
      // the square of the rotated displacement, times the area of the reference triangle
      ReferenceSum square;
      for (std::size_t p = 0; p < Cell::Dim; ++p) {
        for (std::size_t q = 0; q < Cell::Dim; ++q) {
          square.add(0.5 * rotationView(n, p) * nodes(0, p) * rotationView(n, q) * nodes(0, q));
        }
      }
      CHECK(integral(n) == square.approx());
    }
  }
}

TEST_CASE_TEMPLATE("The unknowns at a point are in double precision" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr auto Variant = configIdOf<Cfg>();
  constexpr std::array<double, Cell::Dim> Point{0.17, 0.23, 0.31};
  const basis_function::SampledBasisFunctions<double> basis(
      Cfg::ConvergenceOrder, Point[0], Point[1], Point[2]);
  const basis_function::SampledBasisFunctionDerivatives<double> basisDerivatives(
      Cfg::ConvergenceOrder, Point[0], Point[1], Point[2]);

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  alignas(Alignment) Real<Cfg> dofs[tensor::Q<Cfg>::size()]{};
  auto dofsView = init::Q<Cfg>::view::create(dofs);
  fillRandom(dofsView, generator);

  alignas(Alignment) double values[tensor::QAtPoint<Cfg>::size()]{};
  runtime::kernel::evaluateDOFSAtPoint krnl;
  krnl.QAtPoint = runtime::init::QAtPoint::view(Variant, values);
  krnl.Q = runtime::init::Q::view(Variant, dofs);
  krnl.basisFunctionsAtPoint =
      runtime::init::basisFunctionsAtPoint::view(Variant, basis.data().data());
  krnl.execute(Variant);
  auto valuesView = init::QAtPoint<Cfg>::view::create(values);

  alignas(Alignment) double derivatives[tensor::QDerivativeAtPoint<Cfg>::size()]{};
  runtime::kernel::evaluateDerivativeDOFSAtPoint derivativeKrnl;
  derivativeKrnl.QDerivativeAtPoint = runtime::init::QDerivativeAtPoint::view(Variant, derivatives);
  derivativeKrnl.Q = runtime::init::Q::view(Variant, dofs);
  derivativeKrnl.basisFunctionDerivativesAtPoint =
      runtime::init::basisFunctionDerivativesAtPoint::view(Variant, basisDerivatives.data().data());
  derivativeKrnl.execute(Variant);
  auto derivativesView = init::QDerivativeAtPoint<Cfg>::view::create(derivatives);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto q = multisim::simtensor<Cfg>(dofsView, sim);
    const auto qAtPoint = multisim::simtensor<Cfg>(valuesView, sim);
    const auto qDerivativeAtPoint = multisim::simtensor<Cfg>(derivativesView, sim);
    for (std::size_t i = 0; i < q.shape(1); ++i) {
      CAPTURE(i);
      ReferenceSum value;
      for (std::size_t k = 0; k < basis.size(); ++k) {
        value.add(q(k, i) * basis.data()[k]);
      }
      CHECK(qAtPoint(i) == value.approx());

      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        CAPTURE(d);
        ReferenceSum derivative;
        for (std::size_t k = 0; k < basis.size(); ++k) {
          derivative.add(q(k, i) * basisDerivatives.data()[d * basis.size() + k]);
        }
        CHECK(qDerivativeAtPoint(i, d) == derivative.approx());
      }
    }
  }
}

} // namespace seissol::unit_test
