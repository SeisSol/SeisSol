// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Config.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Functions.h"
#include "Core/Numerical/Projection.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace seissol::unit_test {

namespace basisfunctions {
/// what the Dubiner basis scales its function `function` of an order by in the basis of the
/// build: one, or the inverse of its norm in the normalized basis. Not for the Bernstein basis.
inline double dubinerScale(std::size_t order, std::size_t function) {
  if constexpr (BuildBasis == BasisType::DubinerNormalized) {
    const auto index = numerical::projection::modalIndices<3>(order)[function];
    return 1.0 / std::sqrt(functions::dubinerNormSquared<3>(index));
  }
  return 1.0;
}
} // namespace basisfunctions

TEST_CASE_TEMPLATE("Sampled Basis Functions are the basis of the matrices" *
                       doctest::test_suite("numerical"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // the functions of the basis of the build at the samples of the material, where the generated
  // matrices hold them (init::materialEval)
  const auto nodes = init::materialNodes<Cfg>::view::create(init::materialNodes<Cfg>::Values);
  const auto evaluate = init::materialEval<Cfg>::view::create(init::materialEval<Cfg>::Values);
  constexpr double Epsilon = 100 * std::numeric_limits<Real<Cfg>>::epsilon();
  for (std::size_t sample = 0; sample < tensor::materialEval<Cfg>::Shape[0]; ++sample) {
    const basis_function::SampledBasisFunctions<double> sampled(
        Cfg::ConvergenceOrder, nodes(sample, 0), nodes(sample, 1), nodes(sample, 2));
    REQUIRE(sampled.size() == tensor::materialEval<Cfg>::Shape[1]);
    for (std::size_t function = 0; function < sampled.size(); ++function) {
      const double expected =
          evaluate.isInRange(sample, function) ? evaluate(sample, function) : 0.0;
      REQUIRE(sampled.data()[function] ==
              AbsApprox(expected).epsilon(Epsilon * std::max(1.0, std::abs(expected))));
    }
  }
}

TEST_CASE_TEMPLATE("Sampled Derivatives are the ones of the Sampled Basis Functions" *
                       doctest::test_suite("numerical"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr std::size_t Order = Cfg::ConvergenceOrder;
  constexpr double Step = 1e-6;
  const std::array<double, 3> point{0.2, 0.15, 0.3};
  const basis_function::SampledBasisFunctionDerivatives<double> derivatives(
      Order, point[0], point[1], point[2]);
  const auto functions = derivatives.size() / 3;
  for (std::size_t direction = 0; direction < 3; ++direction) {
    auto forward = point;
    auto backward = point;
    forward[direction] += Step;
    backward[direction] -= Step;
    const basis_function::SampledBasisFunctions<double> ahead(
        Order, forward[0], forward[1], forward[2]);
    const basis_function::SampledBasisFunctions<double> behind(
        Order, backward[0], backward[1], backward[2]);
    for (std::size_t function = 0; function < functions; ++function) {
      const double difference = (ahead.data()[function] - behind.data()[function]) / (2.0 * Step);
      REQUIRE(derivatives.data()[function + functions * direction] ==
              AbsApprox(difference).epsilon(1e-6 * std::max(1.0, std::abs(difference))));
    }
  }
}

TEST_CASE_TEMPLATE("Sampled Basis Functions" * doctest::test_suite("numerical"),
                   RealT,
                   float,
                   double) {
  // the values of the Dubiner basis, scaled in the normalized one; the Bernstein basis is checked
  // against the matrices alone
  if constexpr (BuildBasis == BasisType::Bernstein) {
    return;
  }
  constexpr double Epsilon = 10 * std::numeric_limits<RealT>::epsilon();
  std::vector<RealT> precomputedValues = {1.0,
                                          0.19999999999999998,
                                          0.20000000000000007,
                                          0.20000000000000018,
                                          -0.019999999999999997,
                                          0.16000000000000003,
                                          -0.29,
                                          0.16000000000000014,
                                          0.1600000000000002,
                                          -0.6500000000000001,
                                          -0.027999999999999987,
                                          -0.02799999999999999,
                                          -0.028,
                                          -0.028000000000000025,
                                          -0.028,
                                          0.2240000000000001,
                                          -0.406,
                                          -0.13599999999999998,
                                          -0.13600000000000004,
                                          0.242,
                                          -0.007399999999999997,
                                          -0.05599999999999999,
                                          -0.007399999999999997,
                                          -0.056000000000000015,
                                          0.11409999999999997,
                                          -0.05599999999999997,
                                          -0.05599999999999998,
                                          -0.056,
                                          -0.05600000000000005,
                                          0.006999999999999989,
                                          -0.05599999999999993,
                                          0.10149999999999984,
                                          -0.05600000000000014,
                                          -0.05600000000000016,
                                          0.34900000000000025,
                                          0.0009199999999999995,
                                          -0.01923999999999999,
                                          -0.03471999999999999,
                                          0.008479999999999994,
                                          0.014779999999999995,
                                          -0.008259999999999955,
                                          -0.019240000000000004,
                                          -0.14560000000000006,
                                          -0.019240000000000004,
                                          -0.14560000000000012,
                                          0.2966600000000001,
                                          -0.009520000000000042,
                                          -0.009520000000000044,
                                          -0.009520000000000048,
                                          -0.009520000000000056,
                                          0.018200000000000008,
                                          -0.14560000000000012,
                                          0.26390000000000013,
                                          0.13790000000000005,
                                          0.1379000000000001,
                                          -0.44044};

  for (std::size_t order = 1; order <= 6; ++order) {
    const basis_function::SampledBasisFunctions<RealT> sampledBasisFunctions(order, 0.3, 0.3, 0.3);
    const auto funs = sampledBasisFunctions.size();
    REQUIRE(funs <= precomputedValues.size());
    for (size_t i = 0; i < funs; ++i) {
      const double scale = basisfunctions::dubinerScale(order, i);
      REQUIRE(sampledBasisFunctions.data().at(i) ==
              AbsApprox(precomputedValues.at(i) * scale).epsilon(Epsilon * scale));
    }
  }
}

TEST_CASE_TEMPLATE("Sampled Derivatives Functions" * doctest::test_suite("numerical"),
                   RealT,
                   float,
                   double) {
  // as for the values
  if constexpr (BuildBasis == BasisType::Bernstein) {
    return;
  }
  constexpr double Epsilon = 100 * std::numeric_limits<RealT>::epsilon();

  std::array<std::vector<RealT>, 3> precomputedValues = {{{0.0,
                                                           1.9999999999999996,
                                                           0.0,
                                                           0.0,
                                                           1.1999999999999997,
                                                           1.6000000000000003,
                                                           0.0,
                                                           1.6000000000000012,
                                                           0.0,
                                                           -0.0,
                                                           0.11999999999999994,
                                                           1.6799999999999993,
                                                           -0.28,
                                                           0.0,
                                                           1.68,
                                                           2.2400000000000007,
                                                           0.0,
                                                           -1.3599999999999997,
                                                           0.0,
                                                           0.0,
                                                           -0.1999999999999999,
                                                           0.23999999999999994,
                                                           0.4439999999999998,
                                                           -0.5600000000000002,
                                                           0.0,
                                                           0.23999999999999988,
                                                           3.3599999999999985,
                                                           -0.56,
                                                           -0.0,
                                                           -0.41999999999999926,
                                                           -0.5599999999999993,
                                                           0.0,
                                                           -0.5600000000000014,
                                                           -0.0,
                                                           0.0,
                                                           -0.11399999999999993,
                                                           -0.5199999999999998,
                                                           0.14879999999999993,
                                                           -0.5087999999999997,
                                                           0.14779999999999996,
                                                           0.0,
                                                           -0.5200000000000001,
                                                           0.6240000000000002,
                                                           1.1544000000000003,
                                                           -1.4560000000000013,
                                                           0.0,
                                                           0.04080000000000018,
                                                           0.5712000000000026,
                                                           -0.09520000000000048,
                                                           -0.0,
                                                           -1.0920000000000005,
                                                           -1.4560000000000013,
                                                           0.0,
                                                           1.3790000000000004,
                                                           0.0,
                                                           0.0},
                                                          {0.0,
                                                           0.9999999999999998,
                                                           2.9999999999999996,
                                                           0.0,
                                                           0.9999999999999999,
                                                           1.8000000000000003,
                                                           0.400000000000001,
                                                           0.8000000000000007,
                                                           2.400000000000002,
                                                           -0.0,
                                                           0.29999999999999993,
                                                           1.2599999999999998,
                                                           0.7,
                                                           -2.1,
                                                           1.4000000000000004,
                                                           2.5200000000000005,
                                                           0.5600000000000016,
                                                           -0.68,
                                                           -2.04,
                                                           0.0,
                                                           -0.07599999999999998,
                                                           0.34800000000000003,
                                                           0.16199999999999987,
                                                           -0.7419999999999999,
                                                           0.08399999999999871,
                                                           0.5999999999999999,
                                                           2.5199999999999996,
                                                           1.4,
                                                           -4.2,
                                                           -0.3499999999999994,
                                                           -0.6299999999999991,
                                                           -0.14000000000000018,
                                                           -0.2800000000000007,
                                                           -0.8400000000000022,
                                                           0.0,
                                                           -0.09699999999999998,
                                                           -0.27899999999999997,
                                                           -0.1599999999999999,
                                                           -0.4456,
                                                           -0.4364999999999998,
                                                           1.2425000000000002,
                                                           -0.1976000000000001,
                                                           0.9048000000000006,
                                                           0.42119999999999996,
                                                           -1.9292000000000007,
                                                           0.2183999999999968,
                                                           0.10200000000000048,
                                                           0.42840000000000206,
                                                           0.23800000000000116,
                                                           -0.7140000000000036,
                                                           -0.9100000000000006,
                                                           -1.6380000000000012,
                                                           -0.3640000000000012,
                                                           0.6895000000000002,
                                                           2.0685000000000007,
                                                           0.0},
                                                          {0.0,
                                                           0.9999999999999999,
                                                           0.9999999999999998,
                                                           4.0,
                                                           0.9999999999999999,
                                                           1.0,
                                                           1.0000000000000004,
                                                           2.0000000000000004,
                                                           2.000000000000001,
                                                           -0.9999999999999964,
                                                           0.2999999999999999,
                                                           1.3799999999999997,
                                                           0.2999999999999999,
                                                           -0.7799999999999999,
                                                           1.2400000000000002,
                                                           2.6800000000000006,
                                                           -0.9199999999999988,
                                                           -0.11999999999999966,
                                                           -0.11999999999999922,
                                                           -4.680000000000003,
                                                           -0.07600000000000001,
                                                           0.5719999999999998,
                                                           0.3019999999999999,
                                                           -0.238,
                                                           -0.6160000000000003,
                                                           0.3199999999999999,
                                                           2.4799999999999995,
                                                           0.3199999999999998,
                                                           -1.84,
                                                           -0.5299999999999994,
                                                           1.0900000000000005,
                                                           -2.959999999999999,
                                                           -1.9600000000000006,
                                                           -1.960000000000001,
                                                           4.759999999999996,
                                                           -0.09699999999999998,
                                                           -0.205,
                                                           0.24319999999999992,
                                                           -0.46959999999999985,
                                                           -0.22929999999999987,
                                                           0.5914999999999998,
                                                           -0.2864000000000001,
                                                           0.8152000000000008,
                                                           0.6964000000000002,
                                                           -1.2908000000000004,
                                                           -0.23240000000000216,
                                                           -0.3907999999999997,
                                                           -0.023599999999998067,
                                                           -0.3908,
                                                           -0.7580000000000022,
                                                           -0.7180000000000005,
                                                           -2.446000000000001,
                                                           1.8739999999999992,
                                                           0.9414999999999983,
                                                           0.9414999999999984,
                                                           1.876000000000009}}};

  for (std::size_t order = 1; order <= 6; ++order) {
    basis_function::SampledBasisFunctionDerivatives<RealT> sampledBasisFunctionDerivatives(
        order, 0.3, 0.3, 0.3);
    const auto funs = sampledBasisFunctionDerivatives.size() / 3;
    const auto dataView = [&](auto i, auto dir) {
      return sampledBasisFunctionDerivatives.data()[i + funs * dir];
    };
    REQUIRE(funs <= precomputedValues[0].size());
    for (size_t i = 0; i < funs; ++i) {
      const double scale = basisfunctions::dubinerScale(order, i);
      for (size_t direction = 0; direction < 3; ++direction) {
        REQUIRE(dataView(i, direction) ==
                AbsApprox(precomputedValues[direction].at(i) * scale).epsilon(Epsilon * scale));
      }
    }
  }
}
} // namespace seissol::unit_test
