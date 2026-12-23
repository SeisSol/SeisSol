// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Core/Common/AlignedAllocator.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/ThermalPressurization.h"
#include "TestConfigs.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace tpsolver {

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

/// Two faces with thermal pressurization in a layer of their own, the points of which have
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

  dr::friction_law::FrictionLawData<Cfg> data;
  dr::friction_law::FrictionLawArgs<Cfg> args;

  explicit Faces(std::uint32_t numWavenumbers)
      : numWavenumbers(numWavenumbers), gridPoints(numWavenumbers),
        inverseFourierCoefficients(numWavenumbers), heatSource(numWavenumbers), temperature(Count),
        pressure(Count), theta(Count * numWavenumbers), pressureSpectrum(Count * numWavenumbers),
        halfWidthShearZone(Count), hydraulicDiffusivity(Count) {
    data.drParameters.tpGridPoints = numWavenumbers;
    data.drParameters.thermalDiffusivity = 1e-6;
    data.drParameters.heatCapacity = 2.7e6;
    data.drParameters.undrainedTPResponse = 1e5;
    data.drParameters.initialTemperature = 483.15;
    data.drParameters.initialPressure = -8e7;
    for (std::size_t face = 0; face < Count; ++face) {
      for (std::size_t point = 0; point < NumPoints; ++point) {
        halfWidthShearZone[face].values[point] = 0.01 * (1 + 0.1 * point);
        // from the diffusivity of the temperature, with which the two decay alike, upwards
        hydraulicDiffusivity[face].values[point] =
            data.drParameters.thermalDiffusivity * static_cast<real>(1 + 25 * point);
      }
    }
    data.temperature = pointsOf<Cfg>(temperature);
    data.pressure = pointsOf<Cfg>(pressure);
    data.theta = pointsOf<Cfg>(theta);
    data.pressureSpectrum = pointsOf<Cfg>(pressureSpectrum);
    data.halfWidthShearZone = pointsOf<Cfg>(halfWidthShearZone);
    data.hydraulicDiffusivity = pointsOf<Cfg>(hydraulicDiffusivity);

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
};

/// A point of these faces in more digits, whose spectra advance by the integrals of
/// tp::SpectralStep.
template <typename Cfg>
struct Point {
  using Wide = long double;
  std::vector<Wide> theta;
  std::vector<Wide> pressureSpectrum;
  Wide temperature{0};
  Wide pressure{0};

  void advance(const Faces<Cfg>& faces, std::size_t face, std::uint32_t point, Wide dt, Wide tauV) {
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
          pressureSpectrum[i] * std::exp(-h * dt) + lambda * rate * std::exp(-a * dt) * both;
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

template <typename Cfg, dr::friction_law::common::RangeType Type>
void checkSteps(std::uint32_t numWavenumbers) {
  using namespace dr;
  using real = Real<Cfg>;
  using Pressurization = friction_law::ThermalPressurization<Cfg>;
  constexpr double Tolerance = 200 * static_cast<double>(std::numeric_limits<real>::epsilon());
  constexpr std::size_t Face = 1;
  CAPTURE(numWavenumbers);

  Faces<Cfg> faces(numWavenumbers);
  std::vector<Point<Cfg>> expected(Faces<Cfg>::NumPoints);
  const auto near = [](long double value) {
    // relative to the value alone
    return doctest::Approx(static_cast<double>(value)).epsilon(Tolerance).scale(0);
  };

  for (std::uint32_t step = 0; step < 12; ++step) {
    CAPTURE(step);
    const std::uint32_t timeIndex = step % misc::TimeSteps<Cfg>;
    const auto shearHeating = [&](std::uint32_t point) { return faces.shearHeating(step, point); };
    forEachRange<Type>(faces, Face, [&](auto& ctx) {
      typename Pressurization::template StepCoefficients<Type> coefficients{};
      Pressurization::prepareFluidPressure(ctx, timeIndex, coefficients);
      Pressurization::finalizeFluidPressure(ctx, shearHeating, timeIndex, coefficients);
    });
    for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
      CAPTURE(point);
      expected[point].advance(
          faces, Face, point, faces.args.deltaT[timeIndex], shearHeating(point));
      CHECK(faces.temperature[Face].values[point] == near(expected[point].temperature));
      CHECK(faces.pressure[Face].values[point] == near(expected[point].pressure));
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
            near(expected[point].pressureSpectrum[i]));
      CHECK(faces.theta[i].values[point] == 0);
      CHECK(faces.pressureSpectrum[i].values[point] == 0);
    }
  }
}

} // namespace tpsolver

TEST_CASE_TEMPLATE_DEFINE("Thermal pressurization of a face" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          ThermalPressurizationOfAFace) {
  using namespace dr;
  using namespace tpsolver;
  using friction_law::common::RangeType;

  SUBCASE("Against the sum over the wavenumbers in more digits") {
    // the host keeps what the first walk over a grid of the default size has computed
    for (const std::uint32_t numWavenumbers :
         {1U, misc::DefaultTpGridPoints, misc::DefaultTpGridPoints + 1, 100U}) {
      checkSteps<Cfg, RangeType::CPU>(numWavenumbers);
      checkSteps<Cfg, RangeType::GPU>(numWavenumbers);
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
      Pressurization::applyShearHeating(
          ctx,
          [&](std::uint32_t point) { return faces.shearHeating(0, point); },
          coefficients,
          &frozen);
      for (std::uint32_t point = 0; point < Faces<Cfg>::NumPoints; ++point) {
        CAPTURE(point);
        const auto tauV = faces.shearHeating(0, point);
        const auto pressure = Pressurization::fluidPressureOffset(coefficients, point) +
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

TEST_CASE_TEMPLATE_APPLY(ThermalPressurizationOfAFace, DynamicRuptureConfigs);

} // namespace seissol::unit_test
