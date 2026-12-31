// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_EQUILIBRIUM_KERNELS_T_H_
#define SEISSOL_TESTS_FEATURES_EQUILIBRIUM_KERNELS_T_H_

// What the kernels of the pre-run for the equilibrium do to the unknowns of a cell.

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/BasisFunction.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/ReferenceSum.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace equilibriumtest {

/// The rounding errors that the sum over the basis functions of a cell may have, for coefficients
/// of the size of one.
template <typename Cfg>
constexpr double Tolerance = 1e4 * std::numeric_limits<Real<Cfg>>::epsilon();

/// The value of the unknown `quantity` of the simulation `sim` at a point of a cell: `view` holds
/// its coefficients, and `basis` the values of the basis functions there.
template <typename Cfg, typename ViewT>
double
    valueAt(ViewT& view, const std::vector<double>& basis, std::size_t sim, std::size_t quantity) {
  double value = 0;
  for (std::size_t function = 0; function < basis.size(); ++function) {
    value += basis[function] *
             static_cast<double>(multisim::multisimWrap<Cfg>(view, sim, function, quantity));
  }
  return value;
}

/// Calls `check(basis)` with the values of the basis functions of a cell at a few of its points.
template <typename Cfg, typename CheckT>
void atSomePoints(const CheckT& check) {
  for (const auto& point : {std::array<double, 3>{0.1, 0.2, 0.3},
                            std::array<double, 3>{0.6, 0.1, 0.1},
                            std::array<double, 3>{0.0, 0.0, 1.0}}) {
    CAPTURE(point[0]);
    check(basis_function::SampledBasisFunctions<double>(
              static_cast<std::uint32_t>(Cfg::ConvergenceOrder), point[0], point[1], point[2])
              .data());
  }
}

} // namespace equilibriumtest

TEST_CASE_TEMPLATE("The weight accelerates all of a cell downwards" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  if constexpr (!std::is_void_v<kernel::equilibriumWeightIntegral<Cfg>>) {
    constexpr double Weight = -9.81;
    constexpr auto Vertical = model::MaterialOf<Cfg>::VelocityOffset + 2;

    alignas(Alignment) real integral[tensor::I<Cfg>::size()]{};
    kernel::equilibriumWeightIntegral<Cfg> integralKrnl;
    integralKrnl.bindGlobals(seissol::Pool<Cfg>::host());
    integralKrnl.I = integral;
    integralKrnl.equilibriumWeight = Weight;
    integralKrnl.execute();
    // it adds to what is there
    integralKrnl.execute();

    alignas(Alignment) real derivative[tensor::dQ<Cfg>::size(1)]{};
    kernel::equilibriumWeightDerivative<Cfg> derivativeKrnl;
    derivativeKrnl.bindGlobals(seissol::Pool<Cfg>::host());
    derivativeKrnl.dQ(1) = derivative;
    derivativeKrnl.equilibriumWeight = Weight;
    derivativeKrnl.execute();

    auto integralView = init::I<Cfg>::view::create(integral);
    auto derivativeView = init::dQ<Cfg>::template view<1>::create(derivative);
    const std::size_t quantities = multisim::simtensor<Cfg>(integralView, 0).shape(1);
    // (the derivative is a polynomial of a lower degree)
    const auto functions = basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder - 1);
    equilibriumtest::atSomePoints<Cfg>([&](const std::vector<double>& basis) {
      const std::vector<double> lower(basis.begin(),
                                      basis.begin() + static_cast<std::ptrdiff_t>(functions));
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        for (std::size_t quantity = 0; quantity < quantities; ++quantity) {
          CAPTURE(quantity);
          const double expected = quantity == Vertical ? Weight : 0;
          CHECK(std::abs(equilibriumtest::valueAt<Cfg>(integralView, basis, sim, quantity) -
                         2 * expected) < equilibriumtest::Tolerance<Cfg>);
          CHECK(std::abs(equilibriumtest::valueAt<Cfg>(derivativeView, lower, sim, quantity) -
                         expected) < equilibriumtest::Tolerance<Cfg>);
        }
      }
    });
  }
}

TEST_CASE_TEMPLATE("A step of the pre-run adds what is constant, and takes from the velocities" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  if constexpr (!std::is_void_v<kernel::equilibrium<Cfg>>) {
    constexpr double Timestep = 0.25;
    constexpr double Loss = 0.4;
    constexpr auto Velocity = model::MaterialOf<Cfg>::VelocityOffset;

    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(20261231);
    alignas(Alignment) real before[tensor::Q<Cfg>::size()]{};
    alignas(Alignment) real rate[tensor::equilibriumRate<Cfg>::size()]{};
    auto beforeView = init::Q<Cfg>::view::create(before);
    auto rateView = init::equilibriumRate<Cfg>::view::create(rate);
    fillRandom(beforeView, generator);
    fillRandom(rateView, generator);

    alignas(Alignment) real after[tensor::Q<Cfg>::size()]{};
    std::copy_n(before, tensor::Q<Cfg>::size(), after);
    kernel::equilibrium<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    krnl.Q = after;
    krnl.equilibriumRate = rate;
    krnl.equilibriumTimestep = Timestep;
    krnl.equilibriumLoss = Loss;
    krnl.execute();

    auto afterView = init::Q<Cfg>::view::create(after);
    const auto shape = multisim::simtensor<Cfg>(afterView, 0);
    const auto rateShape = multisim::simtensor<Cfg>(rateView, 0);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      for (std::size_t function = 0; function < shape.shape(0); ++function) {
        for (std::size_t quantity = 0; quantity < shape.shape(1); ++quantity) {
          CAPTURE(function);
          CAPTURE(quantity);
          const auto entry = [&](auto& view) {
            return static_cast<double>(multisim::multisimWrap<Cfg>(view, sim, function, quantity));
          };
          const double added = quantity < rateShape.shape(1) ? Timestep * entry(rateView) : 0;
          const bool isVelocity = quantity >= Velocity && quantity < Velocity + 3;
          const double expected = (isVelocity ? 1 - Loss : 1) * (entry(beforeView) + added);
          CHECK(std::abs(entry(afterView) - expected) < equilibriumtest::Tolerance<Cfg>);
        }
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_EQUILIBRIUM_KERNELS_T_H_
