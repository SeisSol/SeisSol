// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Common/ConfigDispatch.h"
#include "Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/VolumeQuadrature.h"
#include "Numerical/BasisFunction.h"
#include "Solver/MultipleSimulations.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <array>
#include <cstddef>
#include <limits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("The matrices of the volume quadrature invert each other" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using Quadrature = kernels::VolumeQuadrature<Cfg>;
  const auto projection = init::V3QuadTo3m<Cfg>::view::create(Quadrature::projection().data());
  const auto evaluation = init::V3mTo3Quad<Cfg>::view::create(Quadrature::evaluation().data());

  // the matrices are transposed for fused simulations
  const auto entry = [](const auto& view, std::size_t row, std::size_t column) {
    return multisim::multisimTranspose<Cfg>(
        [&](std::size_t i, std::size_t j) { return static_cast<double>(view(i, j)); }, row, column);
  };

  constexpr auto BasisCount = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  const double tolerance = 1e4 * std::numeric_limits<Real<Cfg>>::epsilon();
  for (std::size_t to = 0; to < BasisCount; ++to) {
    for (std::size_t from = 0; from < BasisCount; ++from) {
      double sum = 0;
      for (std::size_t point = 0; point < Quadrature::PointCount; ++point) {
        sum += entry(projection, to, point) * entry(evaluation, point, from);
      }
      CAPTURE(to);
      CAPTURE(from);
      CHECK(sum == AbsApprox(to == from ? 1.0 : 0.0).epsilon(tolerance));
    }
  }
}

TEST_CASE_TEMPLATE("The volume quadrature evaluates the basis at its points" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using Quadrature = kernels::VolumeQuadrature<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  constexpr auto BasisCount = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr auto QuantityCount = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];

  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs{};
  alignas(Alignment) std::array<real, tensor::dofsQP<Cfg>::size()> dofsAtPoints{};
  auto dofsView = init::Q<Cfg>::view::create(dofs.data());
  const auto coefficient = [](std::size_t sim, std::size_t basis, std::size_t quantity) {
    return 1.0 / (1.0 + basis) + 0.25 * quantity - 0.125 * sim;
  };
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto simView = multisim::simtensor<Cfg>(dofsView, sim);
    for (std::size_t basis = 0; basis < BasisCount; ++basis) {
      for (std::size_t quantity = 0; quantity < QuantityCount; ++quantity) {
        simView(basis, quantity) = static_cast<real>(coefficient(sim, basis, quantity));
      }
    }
  }

  runtime::kernel::evalAtQP krnl;
  krnl.V3mTo3Quad = runtime::init::V3mTo3Quad::view(Variant, Quadrature::evaluation().data());
  krnl.Q = runtime::init::Q::view(Variant, dofs.data());
  krnl.dofsQP = runtime::init::dofsQP::view(Variant, dofsAtPoints.data());
  krnl.execute(Variant);

  const auto points = Quadrature::rule().first;
  REQUIRE(points.size() == Quadrature::PointCount);
  const auto pointsView = init::dofsQP<Cfg>::view::create(dofsAtPoints.data());
  const double tolerance = 1e4 * std::numeric_limits<real>::epsilon();
  for (std::size_t point = 0; point < points.size(); ++point) {
    const basis_function::SampledBasisFunctions<double> basisAtPoint(
        Cfg::ConvergenceOrder, points[point][0], points[point][1], points[point][2]);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto simView = multisim::simtensor<Cfg>(pointsView, sim);
      for (std::size_t quantity = 0; quantity < QuantityCount; ++quantity) {
        double expected = 0;
        for (std::size_t basis = 0; basis < BasisCount; ++basis) {
          expected += coefficient(sim, basis, quantity) * basisAtPoint.data()[basis];
        }
        CAPTURE(point);
        CAPTURE(sim);
        CAPTURE(quantity);
        CHECK(simView(point, quantity) == AbsApprox(expected).epsilon(tolerance));
      }
    }
  }
}

} // namespace seissol::unit_test
