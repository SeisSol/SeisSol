// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Weakening.h"
#include "GeneratedCode/init.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <optional>

namespace seissol::dr::output {

/// The derivatives of the places on a flat face by its two reference coordinates, by columns.
using FaceJacobian = Eigen::Matrix<double, Cell::Dim, Face::Dim>;

/// The area (m^2) of a face.
inline double faceArea(const FaceJacobian& jacobian) {
  return std::sqrt((jacobian.transpose() * jacobian).determinant()) / 2;
}

/// The size (m) of a face of the area `area` (m^2): the edge of an equilateral triangle of it.
inline double faceSize(double area) { return std::sqrt(4 * area / std::numbers::sqrt3); }

/**
 * How many faces, of the size faceSize(), the cohesive zone of a rupture has to cover for cells of
 * the order `order`; docs/cohesive-zone.rst says how accurate that is, and where it comes from.
 */
constexpr double requiredFaces(std::size_t order) {
  constexpr std::size_t LowestOrder = 2;
  constexpr std::array<double, 7> Faces{3.0, 1.7, 0.9, 0.6, 0.5, 0.4, 0.35};
  return Faces[std::min(std::max(order, LowestOrder) - LowestOrder, Faces.size() - 1)];
}

/**
 * The width (m) of the cohesive zone on a face of a fault, i.e. of the strip behind the front of a
 * rupture in which the strength falls to its dynamic level.
 *
 * It is the way that the front takes in the mean time from the rupture time to the dynamic stress
 * time of a point, `ruptureTime` and `dynStressTime` (s), of which each fused simulation has one
 * per quadrature point of the face: here the simulation `simulation`. The speed of the front is
 * that of the linear function of the place which is closest to the rupture times (as least squares
 * over the face), and no more than `fastest` (m/s): where the fault fails all at once, there is no
 * front. Nothing, if the strength has not fallen at all points yet; their times are zero then.
 */
template <typename Cfg>
std::optional<double> cohesiveZoneWidth(const Real<Cfg>* ruptureTime,
                                        const Real<Cfg>* dynStressTime,
                                        std::size_t simulation,
                                        const FaceJacobian& jacobian,
                                        double fastest) {
  using Vector = Eigen::Vector<double, Face::Dim>;
  using Matrix = Eigen::Matrix<double, Face::Dim, Face::Dim>;
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);

  // the moments of the points and the times, about the first point
  const Vector origin{points(0, 0), points(0, 1)};
  const double start = ruptureTime[simulation];
  double area = 0;
  double duration = 0;
  double time = 0;
  Vector place = Vector::Zero();
  Vector placeByTime = Vector::Zero();
  Matrix placeByPlace = Matrix::Zero();
  for (std::size_t point = 0; point < misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    const double rupture = ruptureTime[point * Cfg::NumSimulations + simulation];
    const double dynamic = dynStressTime[point * Cfg::NumSimulations + simulation];
    if (rupture == 0 || dynamic == 0) {
      return std::nullopt;
    }
    const double weight = weights(point);
    const Vector offset = Vector{points(point, 0), points(point, 1)} - origin;
    area += weight;
    duration += weight * (dynamic - rupture);
    time += weight * (rupture - start);
    place += weight * offset;
    placeByTime += weight * (rupture - start) * offset;
    placeByPlace += weight * offset * offset.transpose();
  }

  // the gradient of the linear function by the reference coordinates, and its length on the face
  const Matrix spread = placeByPlace - place * place.transpose() / area;
  const Vector gradient = spread.inverse() * (placeByTime - place * time / area);
  const Matrix metric = jacobian.transpose() * jacobian;
  const double slowness = std::sqrt(gradient.dot(metric.inverse() * gradient));
  const double speed = 1 / std::max(slowness, 1 / fastest);
  return speed * duration / area;
}

/// The speed of the ruptures that expectedCohesiveZoneWidth() is for, over that of the shear waves.
constexpr double ExpectedRuptureSpeed = 0.9;

/**
 * The width (m) of the cohesive zone of a rupture that runs at ExpectedRuptureSpeed, across the
 * direction of its slip, over a fault that weakens as `weakening` says: that of a front at rest
 * (see Palmer and Rice, 1973, and Day et al., 2005), which narrows with the speed. `shearModulus`
 * (Pa) is that of the material next to the fault.
 */
inline double expectedCohesiveZoneWidth(const friction_law::Weakening& weakening,
                                        double shearModulus) {
  const double atRest = 9 * std::numbers::pi / 32 * shearModulus * weakening.slip /
                        (weakening.strength - weakening.residual);
  return atRest * std::sqrt(1 - ExpectedRuptureSpeed * ExpectedRuptureSpeed);
}

/**
 * Whether a rupture can spread over a fault that weakens as `weakening` says, under the shear
 * stress `stress` (Pa) before it: if slip releases stress there, and enough of it for the strength
 * that the rupture has to overcome. Barriers have a much higher strength; most ruptures stop where
 * the stress is short of the strength by a few times what they release.
 */
inline bool canRupture(const friction_law::Weakening& weakening, double stress) {
  constexpr double LargestStrengthExcess = 5;
  const double released = stress - weakening.residual;
  return released > 0 && weakening.strength > weakening.residual &&
         weakening.strength - stress <= LargestStrengthExcess * released;
}

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_H_
