// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHCORRECTION_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHCORRECTION_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "FrictionTimeRule.t.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <Eigen/Core>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>

namespace seissol::unit_test {

namespace strengthcorrection {

using dr::friction_law::common::RangeType;
using initializer::parameters::FrictionTimeRule;

/// What the strength of a face leaves out of the normal stress: a matrix with other values at each
/// point and for each field of both cells, and amplitudes that differ between the fused
/// simulations. Together between 0.4 and 1.9 MPa of compression.
template <typename Cfg>
struct Correction {
  using real = Real<Cfg>;
  static constexpr std::size_t FieldCount = DynamicRupture::fieldCount<Cfg>();

  alignas(Alignment) DynamicRupture::StrengthCorrectionArray<Cfg> matrix[1]{};
  alignas(Alignment) real amplitudes[2][FieldCount * Cfg::NumSimulations]{};
  const real* plus[1]{amplitudes[0]};
  const real* minus[1]{amplitudes[1]};

  static double entry(std::size_t field, std::size_t point) {
    return -(1 + 0.25 * std::cos(static_cast<double>(field + 2 * point))) / (2 * FieldCount);
  }
  static double amplitude(std::size_t field, std::size_t simulation) {
    return 1e6 * (1 + 0.5 * std::sin(static_cast<double>(3 * field + simulation)));
  }

  Correction() {
    for (std::size_t field = 0; field < 2 * FieldCount; ++field) {
      for (std::size_t point = 0; point < std::size(matrix[0][field]); ++point) {
        matrix[0][field][point] = static_cast<real>(entry(field, point));
      }
      for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
        amplitudes[field / FieldCount][(field % FieldCount) * Cfg::NumSimulations + simulation] =
            static_cast<real>(amplitude(field, simulation));
      }
    }
  }
  Correction(const Correction&) = delete;
  Correction(Correction&&) = delete;
  auto operator=(const Correction&) -> Correction& = delete;
  auto operator=(Correction&&) -> Correction& = delete;
  ~Correction() = default;

  /// for an entry of the arrays over the points and the simulations
  static double at(std::size_t index) {
    double sum = 0;
    for (std::size_t field = 0; field < 2 * FieldCount; ++field) {
      sum +=
          entry(field, index / Cfg::NumSimulations) * amplitude(field, index % Cfg::NumSimulations);
    }
    return sum;
  }

  void addTo(dr::friction_law::FrictionLawData<Cfg>& data) const {
    data.strengthCorrection = matrix;
    data.stepAmplitudesPlus = plus;
    data.stepAmplitudesMinus = minus;
  }
};

/// A face with the correction slips as one whose stress sources compress it less by as much, and
/// the cells take the same normal stress as without it.
template <typename Cfg, RangeType Type, FrictionTimeRule Rule>
void checkSlip() {
  using namespace dr::misc::quantity_indices;
  using Face = frictiontimerule::Face<Cfg, Rule>;
  constexpr std::uint32_t Sweeps = 2;
  constexpr std::uint32_t Steps = 3;
  constexpr double Tolerance = 1e5 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());

  Face plain(Sweeps);
  plain.template run<Type>(Steps);

  const Correction<Cfg> correction;
  Face corrected(Sweeps);
  correction.addTo(corrected.data);
  corrected.template run<Type>(Steps);

  Face relieved(Sweeps);
  for (std::uint32_t index = 0; index < Face::NumPaddedPoints; ++index) {
    relieved.sourceStress[0][N][index] =
        static_cast<Real<Cfg>>(Face::SourceNormalStress[0] - Correction<Cfg>::at(index));
  }
  relieved.template run<Type>(Steps);

  constexpr std::uint32_t NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  for (std::uint32_t index = 0; index < NumPoints; ++index) {
    CAPTURE(index);
    const auto isRelieved = [&](const auto& ofCorrected, const auto& ofRelieved) {
      CHECK(ofCorrected[0][index] == doctest::Approx(ofRelieved[0][index]).epsilon(Tolerance));
    };
    isRelieved(corrected.accumulatedSlip, relieved.accumulatedSlip);
    isRelieved(corrected.slipRate, relieved.slipRate);
    isRelieved(corrected.mu, relieved.mu);
    isRelieved(corrected.traction1, relieved.traction1);
    CHECK(corrected.accumulatedSlip[0][index] > 1.1 * plain.accumulatedSlip[0][index]);

    const auto normalStress = N * Face::NumPaddedPoints + index;
    CHECK(corrected.imposedStatePlus[0][normalStress] ==
          doctest::Approx(plain.imposedStatePlus[0][normalStress]).epsilon(Tolerance));
    CHECK(corrected.imposedStateMinus[0][normalStress] ==
          doctest::Approx(plain.imposedStateMinus[0][normalStress]).epsilon(Tolerance));
  }
}

template <typename Cfg, RangeType Type>
void checkSlipWithBothRules() {
  checkSlip<Cfg, Type, FrictionTimeRule::Box>();
  checkSlip<Cfg, Type, FrictionTimeRule::Collocation>();
}

} // namespace strengthcorrection

TEST_CASE_TEMPLATE_DEFINE("The strength leaves out a part of the normal stress" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthWithCorrection) {
  using namespace strengthcorrection;
  checkSlipWithBothRules<Cfg, RangeType::CPU>();
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
  // not in SYCL, whose work items need a device, nor with icx (see StrengthFit.t.h)
  checkSlipWithBothRules<Cfg, RangeType::GPU>();
#endif
}

TEST_CASE_TEMPLATE_DEFINE("The fault output leaves out what the strength does, at any point" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthCorrectionOfOutput) {
  // polynomials of the degree of the scheme, another one for each field
  constexpr std::size_t Degree = Cfg::ConvergenceOrder - 1;
  const auto polynomial = [](std::size_t field, double xi, double eta) {
    const auto number = static_cast<double>(field);
    return std::pow(1 + std::cos(number) * xi + std::sin(2 * number) * eta, Degree);
  };

  alignas(Alignment) DynamicRupture::StrengthCorrectionArray<Cfg> atPoints{};
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  for (std::size_t field = 0; field < std::size(atPoints); ++field) {
    for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      atPoints[field][point] =
          static_cast<Real<Cfg>>(polynomial(field, points(point, 0), points(point, 1)));
    }
  }

  constexpr double Tolerance = 1e4 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
  for (const auto& onFace : {Eigen::Vector2d(0, 0),
                             Eigen::Vector2d(1, 0),
                             Eigen::Vector2d(0, 1),
                             Eigen::Vector2d(0.3, 0.1),
                             Eigen::Vector2d(0.2, 0.7)}) {
    CAPTURE(onFace.transpose());
    const auto ofFields = dr::strengthCorrectionAt<Cfg>(atPoints, onFace);
    REQUIRE(ofFields.size() == std::size(atPoints));
    for (std::size_t field = 0; field < ofFields.size(); ++field) {
      CAPTURE(field);
      CHECK(ofFields[field] ==
            doctest::Approx(polynomial(field, onFace(0), onFace(1))).epsilon(Tolerance));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(StrengthWithCorrection, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(StrengthCorrectionOfOutput, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_STRENGTHCORRECTION_T_H_
