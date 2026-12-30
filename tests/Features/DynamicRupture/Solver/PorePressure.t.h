// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_POREPRESSURE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_POREPRESSURE_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/AlignedAllocator.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/Dilatancy.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/DrainedDilatancy.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/ThermalPressurization.h"
#include "TestConfigs.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace porepressure {

/// a value at each point of a face
template <typename Cfg>
struct FacePoints {
  Real<Cfg> values[dr::misc::NumPaddedPoints<Cfg>]{};
};

/// the values of several faces, stored as in a layer: one face after the other, the first one
/// aligned
template <typename Cfg>
using LayerPoints = std::vector<FacePoints<Cfg>, AlignedAllocator<FacePoints<Cfg>, Alignment>>;

template <typename Cfg>
auto* pointsOf(LayerPoints<Cfg>& faces) {
  static_assert(sizeof(FacePoints<Cfg>) == sizeof(faces.front().values));
  return &faces.front().values;
}

/// Two faces in a layer of their own whose shear zones are filled with a fluid; their points have
/// different material.
template <typename Cfg>
struct Faces {
  using real = Real<Cfg>;
  static constexpr std::size_t Count = 2;
  static constexpr std::size_t NumPoints = dr::misc::NumPaddedPoints<Cfg>;

  std::uint32_t numWavenumbers;
  dr::friction_law::tp::GridPoints<real> gridPoints;
  dr::friction_law::tp::InverseFourierCoefficients<real> inverseFourierCoefficients;
  dr::friction_law::tp::GaussianHeatSource<real> heatSource;

  LayerPoints<Cfg> temperature;
  LayerPoints<Cfg> pressure;
  LayerPoints<Cfg> theta;
  LayerPoints<Cfg> pressureSpectrum;
  LayerPoints<Cfg> halfWidthShearZone;
  LayerPoints<Cfg> hydraulicDiffusivity;
  LayerPoints<Cfg> porosity;
  LayerPoints<Cfg> dilatancyCoefficient;
  LayerPoints<Cfg> dilatancySlipScale;
  LayerPoints<Cfg> drainageTime;

  dr::friction_law::FrictionLawData<Cfg> data;
  dr::friction_law::FrictionLawArgs<Cfg> args;

  explicit Faces(std::uint32_t numWavenumbers)
      : numWavenumbers(numWavenumbers), gridPoints(numWavenumbers),
        inverseFourierCoefficients(numWavenumbers), heatSource(numWavenumbers), temperature(Count),
        pressure(Count), theta(Count * numWavenumbers), pressureSpectrum(Count * numWavenumbers),
        halfWidthShearZone(Count), hydraulicDiffusivity(Count), porosity(Count),
        dilatancyCoefficient(Count), dilatancySlipScale(Count), drainageTime(Count) {
    data.drParameters.tpGridPoints = numWavenumbers;
    data.drParameters.thermalDiffusivity = 1e-6;
    data.drParameters.heatCapacity = 2.7e6;
    data.drParameters.undrainedTPResponse = 1e5;
    data.drParameters.initialTemperature = 483.15;
    data.drParameters.initialPressure = -8e7;
    data.drParameters.dilatancyStorage = 1e-10;
    data.drParameters.dilatancyReferenceSlipRate = 1e-6;
    for (std::size_t face = 0; face < Count; ++face) {
      for (std::size_t point = 0; point < NumPoints; ++point) {
        halfWidthShearZone[face].values[point] = 0.01 * (1 + 0.1 * point);
        // from the diffusivity of the temperature, with which the two decay alike, upwards
        hydraulicDiffusivity[face].values[point] =
            data.drParameters.thermalDiffusivity * static_cast<real>(1 + 25 * point);
        // from no dilatancy on
        dilatancyCoefficient[face].values[point] = 5e-5 * (point % 4);
        dilatancySlipScale[face].values[point] = 1e-3 * (1 + point);
        // from a rock that no fluid flows through to one that hardly holds it up
        drainageTime[face].values[point] = point % 5 == 0
                                               ? std::numeric_limits<real>::infinity()
                                               : static_cast<real>(std::pow(10.0, -(point % 5)));
      }
    }
    data.temperature = pointsOf<Cfg>(temperature);
    data.pressure = pointsOf<Cfg>(pressure);
    data.theta = pointsOf<Cfg>(theta);
    data.pressureSpectrum = pointsOf<Cfg>(pressureSpectrum);
    data.halfWidthShearZone = pointsOf<Cfg>(halfWidthShearZone);
    data.hydraulicDiffusivity = pointsOf<Cfg>(hydraulicDiffusivity);
    data.porosity = pointsOf<Cfg>(porosity);
    data.dilatancyCoefficient = pointsOf<Cfg>(dilatancyCoefficient);
    data.dilatancySlipScale = pointsOf<Cfg>(dilatancySlipScale);
    data.drainageTime = pointsOf<Cfg>(drainageTime);

    args.data = &data;
    args.tpGridPoints = gridPoints.data().data();
    args.tpInverseFourierCoefficients = inverseFourierCoefficients.data().data();
    args.heatSource = heatSource.data().data();
    for (std::size_t i = 0; i < dr::misc::TimeSteps<Cfg>; ++i) {
      args.deltaT[i] = 5e-4 * (1 + i);
    }
  }

  Faces(const Faces&) = delete;
  Faces(Faces&&) = delete;
  auto operator=(const Faces&) -> Faces& = delete;
  auto operator=(Faces&&) -> Faces& = delete;
  ~Faces() = default;

  /// tau V, up to 100 MPa m/s
  [[nodiscard]] real shearHeating(std::uint32_t step, std::uint32_t point) const {
    return static_cast<real>(1e8) / static_cast<real>(1 + (step + 3 * point) % 7);
  }

  /// the slip rate, from 10 m/s down to 1e-7 m/s
  [[nodiscard]] real slipRate(std::uint32_t step, std::uint32_t point) const {
    return static_cast<real>(std::pow(10.0, 1.0 - (2 * step + point) % 9));
  }
};

/// The pressures that the opening of the pores of Faces takes away are of this size (Pa).
constexpr double PoreSuction = 2e7;

/// the mean of exp(-s) over [0, x]
inline long double meanDecay(long double x) { return x > 0 ? -std::expm1(-x) / x : 1.0L; }

/// A point of these faces in more digits: the spectra of the thermal pressurization advance by the
/// integrals of tp::SpectralStep.
template <typename Cfg>
struct Point {
  using Wide = long double;
  std::vector<Wide> theta;
  std::vector<Wide> pressureSpectrum;
  Wide temperature{0};
  Wide pressure{0};
  Wide porosity{0};

  /// Lets the pores open at the slip rate `slipRate`; the pressure falls by the result if no fluid
  /// flows.
  Wide dilate(
      const Faces<Cfg>& faces, std::size_t face, std::uint32_t point, Wide dt, Wide slipRate) {
    const auto& parameters = faces.data.drParameters;
    const Wide coefficient = faces.dilatancyCoefficient[face].values[point];
    const Wide slipScale = faces.dilatancySlipScale[face].values[point];
    const Wide steady = coefficient * std::log(slipRate / parameters.dilatancyReferenceSlipRate);
    const Wide change = (porosity - steady) * std::expm1(-slipRate * dt / slipScale);
    porosity += change;
    return change / parameters.dilatancyStorage;
  }

  /// The step of the drainage; without a flow, the pressure falls by `drop` meanwhile.
  void drain(const Faces<Cfg>& faces, std::size_t face, std::uint32_t point, Wide dt, Wide drop) {
    const Wide times = dt / faces.drainageTime[face].values[point];
    pressure = pressure * std::exp(-times) + drop * meanDecay(times);
  }

  /// The step of the thermal pressurization with the shear heating `tauV`; without a flow, the
  /// pressure in the middle of the shear zone falls by `drop` meanwhile.
  void advance(const Faces<Cfg>& faces,
               std::size_t face,
               std::uint32_t point,
               Wide dt,
               Wide tauV,
               Wide drop) {
    theta.resize(faces.numWavenumbers);
    pressureSpectrum.resize(faces.numWavenumbers);
    const auto& parameters = faces.data.drParameters;
    const Wide lambda = parameters.undrainedTPResponse;
    const Wide halfWidth = faces.halfWidthShearZone[face].values[point];
    const Wide hydraulicDiffusivity = faces.hydraulicDiffusivity[face].values[point];
    temperature = parameters.initialTemperature;
    pressure = parameters.initialPressure;
    for (std::size_t i = 0; i < faces.numWavenumbers; ++i) {
      const Wide wavenumber = faces.gridPoints[i] / halfWidth;
      const Wide a = parameters.thermalDiffusivity * wavenumber * wavenumber;
      const Wide h = hydraulicDiffusivity * wavenumber * wavenumber;
      const Wide rate = tauV / parameters.heatCapacity * faces.heatSource[i] - a * theta[i];
      const Wide both = h == a ? dt : -std::expm1(-(h - a) * dt) / (h - a);
      theta[i] += rate * -std::expm1(-a * dt) / a;
      pressureSpectrum[i] =
          pressureSpectrum[i] * std::exp(-h * dt) + lambda * rate * std::exp(-a * dt) * both -
          drop * halfWidth * std::exp(-0.5L * faces.gridPoints[i] * faces.gridPoints[i]) *
              meanDecay(h * dt);
      const Wide weight = faces.inverseFourierCoefficients[i] / halfWidth;
      temperature += weight * theta[i];
      pressure -= weight * pressureSpectrum[i];
    }
  }
};

/// Runs `body(ctx)` for the ranges of the face `face`: all points at once, or one after the other
/// as the threads of a device.
template <dr::friction_law::common::RangeType Type, typename Cfg, typename BodyT>
void forEachRange(const Faces<Cfg>& faces, std::size_t face, const BodyT& body) {
  constexpr std::uint32_t Ranges =
      Type == dr::friction_law::common::RangeType::CPU ? 1 : Faces<Cfg>::NumPoints;
  for (std::uint32_t range = 0; range < Ranges; ++range) {
    dr::friction_law::FrictionLawContext<Cfg, Type> ctx{};
    ctx.ltsFace = face;
    ctx.pointIndex = range;
    ctx.data = &faces.data;
    ctx.args = &faces.args;
    body(ctx);
  }
}

/// The thermal pressurization against the sum over the wavenumbers in more digits.
template <typename Cfg, dr::friction_law::common::RangeType Type, typename DilatancyT>
void checkSteps(std::uint32_t numWavenumbers) {
  using namespace dr;
  using real = Real<Cfg>;
  using Pressurization = friction_law::ThermalPressurization<Cfg, DilatancyT>;
  constexpr double Tolerance = 200 * static_cast<double>(std::numeric_limits<real>::epsilon());
  constexpr std::size_t Face = 1;
  CAPTURE(numWavenumbers);

  Faces<Cfg> faces(numWavenumbers);
  std::vector<Point<Cfg>> expected(Faces<Cfg>::NumPoints);
  // Relative to the value alone; the pores take away a part of the pressure, whose rounding
  // remains.
  const auto near = [](long double value, double suction = 0) {
    return doctest::Approx(static_cast<double>(value))
        .epsilon(Tolerance)
        .scale(DilatancyT::Active ? suction : 0);
  };

  for (std::uint32_t step = 0; step < 12; ++step) {
    CAPTURE(step);
    const std::uint32_t timeIndex = step % misc::TimeSteps<Cfg>;
    const auto shearHeating = [&](std::uint32_t point) { return faces.shearHeating(step, point); };
    const auto slipRate = [&](std::uint32_t point) { return faces.slipRate(step, point); };
    forEachRange<Type>(faces, Face, [&](auto& ctx) {
      typename Pressurization::template StepCoefficients<Type> coefficients{};
      Pressurization::prepareFluidPressure(ctx, timeIndex, coefficients);
      Pressurization::finalizeFluidPressure(ctx, shearHeating, slipRate, timeIndex, coefficients);
    });
    for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
      CAPTURE(point);
      const auto deltaT = faces.args.deltaT[timeIndex];
      const auto drop = DilatancyT::Active
                            ? expected[point].dilate(faces, Face, point, deltaT, slipRate(point))
                            : 0;
      expected[point].advance(faces, Face, point, deltaT, shearHeating(point), drop);
      CHECK(faces.temperature[Face].values[point] == near(expected[point].temperature));
      CHECK(faces.pressure[Face].values[point] == near(expected[point].pressure, PoreSuction));
      const double porosity = faces.porosity[Face].values[point];
      if constexpr (DilatancyT::Active) {
        CHECK(porosity ==
              near(expected[point].porosity,
                   PoreSuction * static_cast<double>(faces.data.drParameters.dilatancyStorage)));
      } else {
        CHECK(porosity == 0);
      }
    }
  }

  // the spectra, by which the next steps go on, and those of the other face
  for (std::uint32_t i = 0; i < numWavenumbers; ++i) {
    CAPTURE(i);
    for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
      CAPTURE(point);
      const auto index = Face * numWavenumbers + i;
      CHECK(faces.theta[index].values[point] == near(expected[point].theta[i]));
      CHECK(faces.pressureSpectrum[index].values[point] ==
            near(expected[point].pressureSpectrum[i],
                 PoreSuction * faces.halfWidthShearZone[Face].values[point]));
      CHECK(faces.theta[i].values[point] == 0);
      CHECK(faces.pressureSpectrum[i].values[point] == 0);
    }
  }
}

/// The dilatancy with a drainage against its solution in more digits.
template <typename Cfg, dr::friction_law::common::RangeType Type>
void checkDrainage() {
  using namespace dr;
  using real = Real<Cfg>;
  using Pressure = friction_law::DrainedDilatancy<Cfg>;
  constexpr double Tolerance = 200 * static_cast<double>(std::numeric_limits<real>::epsilon());
  constexpr std::size_t Face = 1;

  Faces<Cfg> faces(1);
  const double storage = faces.data.drParameters.dilatancyStorage;
  std::vector<Point<Cfg>> expected(Faces<Cfg>::NumPoints);
  for (std::uint32_t step = 0; step < 12; ++step) {
    CAPTURE(step);
    const std::uint32_t timeIndex = step % misc::TimeSteps<Cfg>;
    const auto shearHeating = [&](std::uint32_t point) { return faces.shearHeating(step, point); };
    const auto slipRate = [&](std::uint32_t point) { return faces.slipRate(step, point); };
    forEachRange<Type>(faces, Face, [&](auto& ctx) {
      typename Pressure::template StepCoefficients<Type> coefficients{};
      Pressure::prepareFluidPressure(ctx, timeIndex, coefficients);
      Pressure::finalizeFluidPressure(ctx, shearHeating, slipRate, timeIndex, coefficients);
    });
    for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
      CAPTURE(point);
      const auto deltaT = faces.args.deltaT[timeIndex];
      const auto drop = expected[point].dilate(faces, Face, point, deltaT, slipRate(point));
      expected[point].drain(faces, Face, point, deltaT, drop);
      const double porosity = faces.porosity[Face].values[point];
      const double pressure = faces.pressure[Face].values[point];
      CHECK(porosity == doctest::Approx(static_cast<double>(expected[point].porosity))
                            .epsilon(Tolerance)
                            .scale(PoreSuction * storage));
      CHECK(pressure == doctest::Approx(static_cast<double>(expected[point].pressure))
                            .epsilon(Tolerance)
                            .scale(PoreSuction));
      if (std::isinf(faces.drainageTime[Face].values[point])) {
        // no fluid comes in, and the pores that are there share what they have
        CHECK(pressure ==
              doctest::Approx(porosity / storage).epsilon(Tolerance).scale(PoreSuction));
      }
      CHECK(faces.porosity[0].values[point] == 0);
      CHECK(faces.pressure[0].values[point] == 0);
    }
  }
}

} // namespace porepressure

TEST_CASE_TEMPLATE_DEFINE("Thermal pressurization of a face" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          ThermalPressurizationOfAFace) {
  using namespace dr;
  using namespace porepressure;
  using friction_law::common::RangeType;

  SUBCASE("Against the sum over the wavenumbers in more digits") {
    // the host keeps what the first walk over a grid of the default size has computed
    for (const std::uint32_t numWavenumbers :
         {1U, misc::DefaultTpGridPoints, misc::DefaultTpGridPoints + 1, 100U}) {
      checkSteps<Cfg, RangeType::CPU, friction_law::NoDilatancy<Cfg>>(numWavenumbers);
      checkSteps<Cfg, RangeType::GPU, friction_law::NoDilatancy<Cfg>>(numWavenumbers);
    }
  }

  SUBCASE("The same while the slip opens pores") {
    for (const std::uint32_t numWavenumbers :
         {1U, misc::DefaultTpGridPoints, misc::DefaultTpGridPoints + 1}) {
      checkSteps<Cfg, RangeType::CPU, friction_law::SegallRiceDilatancy<Cfg>>(numWavenumbers);
      checkSteps<Cfg, RangeType::GPU, friction_law::SegallRiceDilatancy<Cfg>>(numWavenumbers);
    }
  }

  SUBCASE("A frozen point keeps its temperature and pressure") {
    using Pressurization = friction_law::ThermalPressurization<Cfg>;
    constexpr auto Type = RangeType::CPU;
    Faces<Cfg> faces(misc::DefaultTpGridPoints);
    forEachRange<Type>(faces, 0, [&](auto& ctx) {
      typename Pressurization::template StepCoefficients<Type> coefficients{};
      Pressurization::prepareFluidPressure(ctx, 0, coefficients);
      friction_law::PointArray<std::int32_t, Cfg, Type> frozen{};
      frozen[1] = 1;
      const auto slipRate = [&](std::uint32_t point) { return faces.slipRate(0, point); };
      Pressurization::updateFluidPressure(
          ctx,
          [&](std::uint32_t point) { return faces.shearHeating(0, point); },
          slipRate,
          coefficients,
          &frozen);
      for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
        CAPTURE(point);
        const auto tauV = faces.shearHeating(0, point);
        const auto pressure =
            Pressurization::fluidPressureOffset(coefficients, point, slipRate(point)) +
            Pressurization::fluidPressureSlope(coefficients, point) * tauV;
        if (point == 1) {
          CHECK(faces.pressure[0].values[point] == 0);
          CHECK(faces.temperature[0].values[point] == 0);
        } else {
          CHECK(faces.pressure[0].values[point] == doctest::Approx(pressure));
          CHECK(faces.temperature[0].values[point] > faces.data.drParameters.initialTemperature);
        }
      }
    });
  }
}

TEST_CASE_TEMPLATE_DEFINE("The pores of a face open, and fluid comes in from the rock" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          DrainedDilatancyOfAFace) {
  using namespace dr;
  using namespace porepressure;
  using friction_law::common::RangeType;

  SUBCASE("Against the solution in more digits") {
    checkDrainage<Cfg, RangeType::CPU>();
    checkDrainage<Cfg, RangeType::GPU>();
  }

  SUBCASE("A frozen point keeps its pressure") {
    using Pressure = friction_law::DrainedDilatancy<Cfg>;
    constexpr auto Type = RangeType::CPU;
    Faces<Cfg> faces(1);
    forEachRange<Type>(faces, 0, [&](auto& ctx) {
      typename Pressure::template StepCoefficients<Type> coefficients{};
      Pressure::prepareFluidPressure(ctx, 0, coefficients);
      friction_law::PointArray<std::int32_t, Cfg, Type> frozen{};
      frozen[1] = 1;
      const auto slipRate = [&](std::uint32_t /*point*/) { return static_cast<Real<Cfg>>(1); };
      Pressure::updateFluidPressure(ctx, slipRate, slipRate, coefficients, &frozen);
      for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
        CAPTURE(point);
        const bool changes = point != 1 && faces.dilatancyCoefficient[0].values[point] > 0;
        CHECK((faces.pressure[0].values[point] > 0) == changes);
        // that comes with the end of the step
        CHECK(faces.porosity[0].values[point] == 0);
      }
    });
  }
}

TEST_CASE_TEMPLATE_APPLY(ThermalPressurizationOfAFace, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(DrainedDilatancyOfAFace, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_POREPRESSURE_T_H_
