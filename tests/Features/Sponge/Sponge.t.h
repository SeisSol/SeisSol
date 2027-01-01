// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/quantities.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/ReferenceSum.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace sponge {

/// The unknowns of a cell at random, in the configuration `Cfg`, and what a sponge leaves of them
/// over a time step.
template <typename Cfg>
class DampedCell {
  public:
  using real = Real<Cfg>;

  DampedCell(const std::array<double, Cell::NumVertices>& rates, double timestep) {
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(20261226);
    fillRandom(init::Q<Cfg>::view::create(before_), generator);
    std::copy_n(before_, tensor::Q<Cfg>::size(), after_);

    alignas(Alignment) real spongeRate[tensor::spongeRate<Cfg>::size()]{};
    std::copy_n(rates.begin(), rates.size(), spongeRate);

    kernel::sponge<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    krnl.Q = after_;
    // the memory variables decay as the other unknowns do
    if constexpr (requires { krnl.Qane; }) {
      fillRandom(init::Qane<Cfg>::view::create(beforeAne_), generator);
      std::copy_n(beforeAne_, tensor::Qane<Cfg>::size(), afterAne_);
      krnl.Qane = afterAne_;
    }
    krnl.spongeRate = spongeRate;
    krnl.spongeTimestep = timestep;
    krnl.execute();
  }

  /// Calls `check(before, after)` with the coefficients of every unknown of the waves in double
  /// precision.
  template <typename CheckT>
  void forEachUnknown(const CheckT& check) {
    forEachColumn(true, check);
    if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
      auto beforeAne = init::Qane<Cfg>::view::create(beforeAne_);
      auto afterAne = init::Qane<Cfg>::view::create(afterAne_);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        CAPTURE(sim);
        const auto beforeSim = multisim::simtensor<Cfg>(beforeAne, sim);
        const auto afterSim = multisim::simtensor<Cfg>(afterAne, sim);
        for (std::size_t p = 0; p < beforeSim.shape(1); ++p) {
          for (std::size_t mechanism = 0; mechanism < beforeSim.shape(2); ++mechanism) {
            CAPTURE(p);
            CAPTURE(mechanism);
            check(coefficients(beforeSim, p, mechanism), coefficients(afterSim, p, mechanism));
          }
        }
      }
    }
  }

  /// The same for what a cell keeps to itself, as its damage.
  template <typename CheckT>
  void forEachKept(const CheckT& check) {
    forEachColumn(false, check);
  }

  private:
  /// What the cells couple through is the waves.
  template <typename CheckT>
  void forEachColumn(bool coupled, const CheckT& check) {
    auto before = init::Q<Cfg>::view::create(before_);
    auto after = init::Q<Cfg>::view::create(after_);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      CAPTURE(sim);
      const auto beforeSim = multisim::simtensor<Cfg>(before, sim);
      const auto afterSim = multisim::simtensor<Cfg>(after, sim);
      for (std::size_t p = 0; p < beforeSim.shape(1); ++p) {
        CAPTURE(p);
        if ((p < generated::Quantities<Cfg>::CoupledQuantities) == coupled) {
          check(coefficients(beforeSim, p), coefficients(afterSim, p));
        }
      }
    }
  }

  template <typename ViewT, typename... IndicesT>
  static std::vector<double> coefficients(const ViewT& view, IndicesT... indices) {
    std::vector<double> values(view.shape(0));
    for (std::size_t k = 0; k < values.size(); ++k) {
      values[k] = view(k, indices...);
    }
    return values;
  }

  static constexpr std::size_t AneSize =
      std::max<std::size_t>(kernels::size<tensor::Qane<Cfg>>(), 1);

  alignas(Alignment) real before_[tensor::Q<Cfg>::size()]{};
  alignas(Alignment) real after_[tensor::Q<Cfg>::size()]{};
  alignas(Alignment) real beforeAne_[AneSize]{};
  alignas(Alignment) real afterAne_[AneSize]{};
};

/// Each of the `count` coefficients that the sponge leaves is a sum over all coefficients of the
/// cell, whose rounding errors add up.
template <typename Cfg>
double tolerance(std::size_t count) {
  constexpr std::size_t Least = 10;
  return 10 * static_cast<double>(std::max(count, Least)) *
         std::numeric_limits<Real<Cfg>>::epsilon();
}

} // namespace sponge

TEST_CASE_TEMPLATE("The waves of a cell of the sponge decay at its rate" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr double Rate = 3;
  constexpr double Timestep = 0.1;

  sponge::DampedCell<Cfg> cell({Rate, Rate, Rate, Rate}, Timestep);
  cell.forEachUnknown([&](const auto& before, const auto& after) {
    const double tolerance = sponge::tolerance<Cfg>(before.size());
    for (std::size_t k = 0; k < before.size(); ++k) {
      CAPTURE(k);
      // (the coefficients are of the size of one)
      CHECK(std::abs(after[k] - std::exp(-Rate * Timestep) * before[k]) < tolerance);
    }
  });
}

TEST_CASE_TEMPLATE("The sponge leaves what a cell keeps to itself as it is" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  sponge::DampedCell<Cfg> cell({0, 20, 100, 1e30}, 0.01);
  cell.forEachKept([](const auto& before, const auto& after) { CHECK(before == after); });
}

TEST_CASE_TEMPLATE("Between the vertices of a cell, the sponge interpolates what it leaves" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr double Timestep = 0.01;
  // from no sponge at all to one that takes everything at once
  const auto rates = std::array<double, Cell::NumVertices>{0, 20, 100, 1e30};

  // (exact for the products of two polynomials of the cell with a linear function; not taken apart
  // by a structured binding, which Clang 18 cannot capture in a lambda where OpenMP is on)
  const auto rule = quadrature::simplexRule<3>(Cfg::ConvergenceOrder + 1);
  const auto& points = rule.first;
  const auto& weights = rule.second;
  std::vector<std::vector<double>> basis;
  std::vector<double> factor;
  for (const auto& point : points) {
    basis.push_back(basis_function::SampledBasisFunctions<double>(
                        Cfg::ConvergenceOrder, point[0], point[1], point[2])
                        .data());
    // (the vertices of the reference cell are the origin and the three unit points)
    factor.push_back((1 - point[0] - point[1] - point[2]) * std::exp(-rates[0] * Timestep) +
                     point[0] * std::exp(-rates[1] * Timestep) +
                     point[1] * std::exp(-rates[2] * Timestep) +
                     point[2] * std::exp(-rates[3] * Timestep));
  }

  sponge::DampedCell<Cfg> cell(rates, Timestep);
  cell.forEachUnknown([&](const auto& before, const auto& after) {
    const double tolerance = sponge::tolerance<Cfg>(before.size());
    std::vector<double> residual(before.size());
    double energyBefore = 0;
    double energyAfter = 0;
    for (std::size_t q = 0; q < weights.size(); ++q) {
      double valueBefore = 0;
      double valueAfter = 0;
      for (std::size_t k = 0; k < before.size(); ++k) {
        valueBefore += basis[q][k] * before[k];
        valueAfter += basis[q][k] * after[k];
      }
      for (std::size_t k = 0; k < before.size(); ++k) {
        residual[k] += weights[q] * basis[q][k] * (valueAfter - factor[q] * valueBefore);
      }
      energyBefore += weights[q] * valueBefore * valueBefore;
      energyAfter += weights[q] * valueAfter * valueAfter;
    }
    // the projection of the product onto the polynomials of the cell
    for (std::size_t k = 0; k < before.size(); ++k) {
      CAPTURE(k);
      CHECK(std::abs(residual[k]) < tolerance);
    }
    // which takes energy out of the cell
    CHECK(energyAfter < energyBefore);
  });
}

} // namespace seissol::unit_test
