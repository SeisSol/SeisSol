// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/LinearSlipWeakening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace stressaverage {

/// A face on which the waves change the normal stress and the pore pressure from point to point,
/// around an average that differs from simulation to simulation.
template <typename Cfg>
struct Face {
  using real = Real<Cfg>;
  static constexpr std::uint32_t NumPoints = dr::misc::NumBoundaryGaussPoints<Cfg>;
  static constexpr std::uint32_t NumPaddedPoints = dr::misc::NumPaddedPoints<Cfg>;

  alignas(Alignment) real cohesion[1][NumPaddedPoints]{};
  alignas(Alignment) real mu[1][NumPaddedPoints]{};
  alignas(Alignment) real slipRateMagnitude[1][NumPaddedPoints]{};
  alignas(Alignment) real sharedMemory[NumPaddedPoints]{};

  dr::friction_law::FrictionLawData<Cfg> data;
  dr::friction_law::FrictionLawArgs<Cfg> args;

  explicit Face(bool isNormalStressAveraged) {
    for (std::uint32_t point = 0; point < NumPaddedPoints; ++point) {
      cohesion[0][point] = -1e5 * (1 + point);
      mu[0][point] = 0.3 + 0.002 * point;
    }
    data.cohesion = cohesion;
    data.mu = mu;
    data.slipRateMagnitude = slipRateMagnitude;
    data.drParameters.isNormalStressAveraged = isNormalStressAveraged;
    args.data = &data;
    args.spaceWeights = init::quadweights<Cfg>::Values;
    std::fill(std::begin(args.deltaT), std::end(args.deltaT), static_cast<real>(1e-3));
  }

  Face(const Face&) = delete;
  Face(Face&&) = delete;
  auto operator=(const Face&) -> Face& = delete;
  auto operator=(Face&&) -> Face& = delete;
  ~Face() = default;

  /// the values of the points `chi` and `tau` of the reference face, each less its average 1/3
  static std::array<double, 2> offCentre(std::uint32_t point) {
    const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
    const auto i = point / Cfg::NumSimulations;
    return {points(i, 0) - 1.0 / 3, points(i, 1) - 1.0 / 3};
  }

  static double averageNormalStress(std::uint32_t simulation) { return -1e7 * (1 + simulation); }
  static double averagePressure(std::uint32_t simulation) { return 3e6 * (1 + 2 * simulation); }
  static double normalStress(std::uint32_t point) {
    const auto [chi, tau] = offCentre(point);
    return averageNormalStress(point % Cfg::NumSimulations) + 4e7 * chi - 1e7 * tau;
  }
  static double pressure(std::uint32_t point) {
    return averagePressure(point % Cfg::NumSimulations) + 2e7 * offCentre(point)[1];
  }
  static double initialNormalStress(std::uint32_t point) { return -5e7 - 1e5 * point; }
  static double initialPressure(std::uint32_t point) { return 1e7 + 2e5 * point; }

  /// Runs `body(ctx, pointIndex)` for each point of the face, after `prepare(ctx)` for the range it
  /// lies in: for all points at once, or one after the other as the threads of a device. These meet
  /// in the shared memory of the face, so that there is a first round, in which they fill it.
  template <dr::friction_law::common::RangeType Type, typename PrepareT, typename BodyT>
  void forEachPoint(const PrepareT& prepare, const BodyT& body) {
    constexpr bool OnHost = Type == dr::friction_law::common::RangeType::CPU;
    for (const bool isLastRound : {false, true}) {
      for (std::uint32_t range = 0; range < (OnHost ? 1 : NumPaddedPoints); ++range) {
        dr::friction_law::FrictionLawContext<Cfg, Type> ctx{};
        ctx.pointIndex = range;
        ctx.data = &data;
        ctx.args = &args;
        ctx.sharedMemory = sharedMemory;
        dr::friction_law::forEachPoint(ctx, [&](std::uint32_t point) {
          if (point < NumPoints * Cfg::NumSimulations) {
            ctx.faultStresses.normalStress[point] = normalStress(point);
            ctx.faultStresses.fluidPressure[point] = pressure(point);
            ctx.initialStress.normalStress[point] = initialNormalStress(point);
            ctx.initialStress.fluidPressure[point] = initialPressure(point);
          }
        });
        prepare(ctx);
        if (isLastRound) {
          dr::friction_law::forEachPoint(ctx, [&](std::uint32_t point) {
            if (point < NumPoints * Cfg::NumSimulations) {
              body(ctx, point);
            }
          });
        }
      }
    }
  }
};

template <typename Cfg, dr::friction_law::common::RangeType Type>
void checkStrength(bool isRequested) {
  using namespace dr::friction_law;
  using Law = LinearSlipWeakening<Cfg, NoSpecialization<Cfg>, NoTP<Cfg>, Undamped<Cfg>>;
  constexpr double Tolerance = 100 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());
  CAPTURE(isRequested);

  using TestFace = Face<Cfg>;
  TestFace face(isRequested);
  const bool isAveraged = isRequested && dr::CanAverageNormalStress<Cfg>;
  std::size_t checked = 0;
  face.template forEachPoint<Type>(
      [](auto& ctx) {
        Law::calcNormalStress(ctx, typename NoTP<Cfg>::template StepCoefficients<Type>{});
        Law::calcStrengthHook(ctx, 0);
      },
      [&](const auto& ctx, std::uint32_t point) {
        CAPTURE(point);
        const auto simulation = point % Cfg::NumSimulations;
        const double ofWaves =
            isAveraged
                ? TestFace::averageNormalStress(simulation) + TestFace::averagePressure(simulation)
                : TestFace::normalStress(point) + TestFace::pressure(point);
        const double expected =
            TestFace::initialNormalStress(point) + TestFace::initialPressure(point) + ofWaves;
        REQUIRE(expected < 0);
        CHECK(ctx.normalStressBuffer[point] ==
              doctest::Approx(expected).epsilon(Tolerance).scale(1e8));
        CHECK(ctx.strengthBuffer[point] ==
              doctest::Approx(-face.cohesion[0][point] - face.mu[0][point] * expected)
                  .epsilon(Tolerance)
                  .scale(1e8));
        ++checked;
      });
  CHECK(checked == TestFace::NumPoints * Cfg::NumSimulations);
}

} // namespace stressaverage

TEST_CASE_TEMPLATE_DEFINE("The strength with the average of the normal stress over a face" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthWithAverageNormalStress) {
  using dr::friction_law::common::RangeType;
  for (const bool isRequested : {false, true}) {
    stressaverage::checkStrength<Cfg, RangeType::CPU>(isRequested);
#if !defined(SEISSOL_KERNELS_SYCL) && !defined(__INTEL_LLVM_COMPILER)
    // The threads of a face meet at barriers, which take the work item of the device in SYCL. And
    // icx 2024.2 reads from wrong addresses where it vectorizes the average of a thread on the
    // host: it takes two indices of 32 bits for one of 64.
    stressaverage::checkStrength<Cfg, RangeType::GPU>(isRequested);
#endif
  }
}

TEST_CASE_TEMPLATE_DEFINE("The averages of the basis functions over the sides of a cell" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          AverageBasisFunctionsOfSides) {
  // held against another rule, which is exact for the basis functions as well
  constexpr std::size_t Size = Cfg::ConvergenceOrder + 1;
  std::vector<std::array<double, 2>> points(Size * Size);
  std::vector<double> weights(Size * Size);
  quadrature::triangleQuadrature(points.data(), weights.data(), Size);
  constexpr double Tolerance = 100 * static_cast<double>(std::numeric_limits<Real<Cfg>>::epsilon());

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    CAPTURE(side);
    const geometry::ReferenceFaceMap faceMap(side);
    std::vector<double> expected(basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder));
    for (std::size_t i = 0; i < points.size(); ++i) {
      const auto position =
          faceMap.faceToCell(geometry::ReferenceFaceMap::FaceVectorT(points[i][0], points[i][1]));
      const basis_function::SampledBasisFunctions<double> sampler(
          Cfg::ConvergenceOrder, position[0], position[1], position[2]);
      for (std::size_t j = 0; j < expected.size(); ++j) {
        // the reference face has the area 1/2
        expected[j] += 2 * weights[i] * sampler.data()[j];
      }
    }
    const auto& averages = dr::getAverageBasisFunctions<Cfg>(side);
    REQUIRE(averages.size() == expected.size());
    for (std::size_t j = 0; j < expected.size(); ++j) {
      CAPTURE(j);
      CHECK(averages[j] == doctest::Approx(expected[j]).epsilon(Tolerance));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(StrengthWithAverageNormalStress, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(AverageBasisFunctionsOfSides, DynamicRuptureConfigs);

} // namespace seissol::unit_test
