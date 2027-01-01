// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATELAWS_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATELAWS_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Common/Executor.h"
#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/AgingLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/FastVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/SevereVelocityWeakeningLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/SlipLaw.h"
#include "DynamicRupture/FrictionLaws/CpuImpl/ThermalPressurization/NoTP.h"
#include "DynamicRupture/FrictionLaws/RateAndStateCommon.h"
#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Typedefs.h"
#include "RateAndState.t.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <random>
#include <vector>

namespace seissol::unit_test {

// What the rate-and-state laws make of a fault whose traction changes, however fast it slipped
// before: a point may well stop within a step, or be locked and lose its traction in the shadow of
// a rupture. Its slip rate then falls by tens of decades, down to the lowest one of the solve.

namespace rateandstatelaws {

using rateandstate::Face;

/// the normal stress (Pa), positive as it presses
template <typename Cfg>
constexpr double Pressing = -Face<Cfg>::NormalStress;
constexpr double SlipRate0 = 1e-6;

/// A point of a fault, how it slips before a step, and the traction in the step.
struct Point {
  double a{0.008};
  double b{0.012};
  double f0{0.6};
  double slipDistance{0.4};
  double slipRate{1e-16};
  double friction{0.4};
  /// the shear traction (relative to the normal stress)
  double traction{0.4};

  /// log(2 sinh(friction / a)), whose hyperbolic sine may be out of range
  [[nodiscard]] double logTwoSinh() const {
    return friction / a + std::log(-std::expm1(-2 * friction / a));
  }
};

// The state variable with which a point slips as it does before the step:

/// of the aging law and the slip law, a time (within what single precision holds)
inline double slowState(const Point& p) {
  const double exponent = (p.a * (p.logTwoSinh() - std::log(p.slipRate / SlipRate0)) - p.f0) / p.b;
  return p.slipDistance / SlipRate0 * std::exp(std::clamp(exponent, -50.0, 50.0));
}

/// of the law with fast velocity weakening, a friction coefficient
inline double fastState(const Point& p) {
  return p.a * (p.logTwoSinh() - std::log(p.slipRate / SlipRate0));
}

/// of the law with severe velocity weakening, a slip; as near as it comes to the friction
inline double severeState(const Point& p) {
  const double directEffect = p.a * p.slipRate / (p.slipRate + SlipRate0);
  const double weakening = std::clamp((p.f0 + directEffect - p.friction) / p.b, 0.0, 0.999);
  return p.slipDistance * weakening / (1 - weakening);
}

/// What a step finds at a point.
struct Found {
  double slipRate{0};
  /// relative to the normal stress, as Point::traction
  double strength{0};
  double state{0};
};

/// The law `Law` with the data of a Face in place of the ones of a layer
template <typename Cfg, typename Law>
class LawOnFace : public Law {
  public:
  using real = Real<Cfg>;

  LawOnFace(Face<Cfg>& face, double timestep)
      : Law(rateandstate::faceParameters<Cfg>(0)), face_(face) {
    std::fill(std::begin(this->deltaT_), std::end(this->deltaT_), static_cast<real>(timestep));
    this->impAndEta_ = &face.impAndEta;
    this->impedanceMatrices_ = &face.impedanceMatrices;
    this->mu_ = face.mu;
    this->accumulatedSlipMagnitude_ = face.accumulatedSlip;
    this->slip1_ = face.slip1;
    this->slip2_ = face.slip2;
    this->slipRateMagnitude_ = face.slipRate;
    this->slipRate1_ = face.slipRate1;
    this->slipRate2_ = face.slipRate2;
    this->traction1_ = face.traction1;
    this->traction2_ = face.traction2;
    this->a_ = face.a;
    this->b_ = face.b;
    this->f0_ = face.f0;
    this->sl0_ = face.sl0;
    this->muW_ = face.muW;
    if constexpr (requires { this->srW_; }) {
      this->srW_ = face.srW;
    }
    this->stateVariable_ = face.stateVariable;
    this->convergenceInner_ = face.convergenceInner;
    this->convergenceOuter_ = face.convergenceOuter;
    this->preHook(state_, 0);
  }

  /// One sub-step of a time step; returns the state variable after it.
  const std::array<real, dr::misc::NumPaddedPoints<Cfg>>& step() {
    dr::TractionResults<Cfg, Executor::Host> tractionResults{};
    this->updateFrictionAndSlip(
        face_.faultStresses, face_.initialStress, tractionResults, state_, strength_, 0, 0);
    return state_;
  }

  private:
  Face<Cfg>& face_;
  alignas(Alignment) std::array<real, dr::misc::NumPaddedPoints<Cfg>> state_{};
  alignas(Alignment) std::array<real, dr::misc::NumPaddedPoints<Cfg>> strength_{};
};

/// Lets the law `Law` go on for the time `timestep` (s) at the points `points` of a face, whose
/// waves take the traction `eta` (relative to the normal stress) per slip rate (s/m).
template <typename Cfg, typename Law>
std::vector<Found> step(const std::vector<Point>& points,
                        double (*stateBefore)(const Point&),
                        double eta,
                        double timestep) {
  using real = Real<Cfg>;
  static_assert(Face<Cfg>::ReferenceSlipRate == SlipRate0);
  const auto face = std::make_unique<Face<Cfg>>();
  face->impAndEta.etaS = static_cast<real>(eta * Pressing<Cfg>);
  face->impAndEta.invEtaS = static_cast<real>(1 / (eta * Pressing<Cfg>));
  for (std::size_t i = 0; i < dr::misc::NumPaddedPoints<Cfg>; ++i) {
    const auto& point = points[std::min(i, points.size() - 1)];
    face->a[0][i] = static_cast<real>(point.a);
    face->b[0][i] = static_cast<real>(point.b);
    face->f0[0][i] = static_cast<real>(point.f0);
    face->sl0[0][i] = static_cast<real>(point.slipDistance);
    face->stateVariable[0][i] = static_cast<real>(stateBefore(point));
    face->slipRate[0][i] = static_cast<real>(point.slipRate);
    face->slipRate1[0][i] = static_cast<real>(point.slipRate);
    face->initialStress.traction1[i] = static_cast<real>(point.traction * Pressing<Cfg>);
    face->faultStresses.traction1[i] = 0;
  }
  const auto law = std::make_unique<LawOnFace<Cfg, Law>>(*face, timestep);
  const auto& state = law->step();

  std::vector<Found> found(points.size());
  for (std::size_t i = 0; i < points.size(); ++i) {
    found[i].slipRate = static_cast<double>(face->slipRate[0][i]);
    found[i].strength = static_cast<double>(face->mu[0][i]);
    found[i].state = static_cast<double>(state[i]);
  }
  return found;
}

/// so many points as a face has, which keep a share of `point`'s traction, from nothing to all
template <typename Cfg>
std::vector<Point> unloaded(const Point& point) {
  std::vector<Point> points(Face<Cfg>::NumPoints, point);
  for (std::size_t i = 0; i < points.size(); ++i) {
    points[i].traction = point.friction * static_cast<double>(i) / (points.size() - 1);
  }
  return points;
}

/// Checks that the strength is what the waves leave of the traction; at the lowest slip rate, it
/// may be more.
template <typename Cfg>
void checkBalance(const Point& point, const Found& found, double eta) {
  const double tolerance = sizeof(Real<Cfg>) == sizeof(double) ? 1e-7 : 1e-4;
  const double left = point.traction - eta * found.slipRate;
  const double scale = tolerance * std::max(point.traction, found.strength);
  const bool lowest =
      found.slipRate < 2 * static_cast<double>(dr::friction_law::rs::almostZero<Real<Cfg>>());
  CHECK(std::isfinite(found.state));
  CHECK(found.slipRate > 0);
  CHECK(found.strength >= left - scale);
  CHECK((lowest || found.strength <= left + scale));
}

/// A fault that creeps so slowly that it has no time to change its state, so that the slip rate
/// follows from the friction alone, as far as it does not reach the lowest one.
template <typename Cfg, typename Law>
void checkLocked(const Point& point, double (*stateBefore)(const Point&)) {
  const auto lowest = static_cast<double>(dr::friction_law::rs::almostZero<Real<Cfg>>());
  // so short that V t / L is subnormal in single precision at the lowest slip rate
  constexpr double Timestep = 1e-5;
  constexpr double Eta = 0.04;
  const auto points = unloaded<Cfg>(point);
  const auto found = step<Cfg, Law>(points, stateBefore, Eta, Timestep);
  for (std::size_t i = 0; i < points.size(); ++i) {
    CAPTURE(points[i].traction);
    const double expected = point.slipRate * std::sinh(points[i].traction / point.a) /
                            std::sinh(point.friction / point.a);
    CHECK(found[i].slipRate == doctest::Approx(std::max(lowest, expected)).epsilon(1e-3).scale(0));
    checkBalance<Cfg>(points[i], found[i], Eta);
  }
}

/// A fault that slips at 1 m/s, and stops within the step.
template <typename Cfg, typename Law>
void checkArrested(Point point, double (*stateBefore)(const Point&)) {
  constexpr double Timestep = 1e-5;
  constexpr double Eta = 0.04;
  point.slipRate = 1;
  const auto points = unloaded<Cfg>(point);
  const auto found = step<Cfg, Law>(points, stateBefore, Eta, Timestep);
  for (std::size_t i = 0; i < points.size(); ++i) {
    CAPTURE(points[i].traction);
    CHECK(found[i].slipRate < 1);
    checkBalance<Cfg>(points[i], found[i], Eta);
  }
}

/// Faults of all kinds, far from equilibrium.
template <typename Cfg, typename Law>
void checkRandom(double (*stateBefore)(const Point&)) {
  constexpr int Faces = 50;
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261231);
  std::uniform_real_distribution<double> unit(0, 1);
  const auto between = [&](double low, double high) {
    return low + (high - low) * unit(generator);
  };
  const auto decades = [&](double low, double high) { return std::pow(10.0, between(low, high)); };
  for (int face = 0; face < Faces; ++face) {
    CAPTURE(face);
    std::vector<Point> points(Face<Cfg>::NumPoints);
    for (auto& point : points) {
      point.b = between(0.006, 0.025);
      point.a = std::max(0.004, point.b + between(-0.02, 0.03));
      point.f0 = between(0.3, 0.75);
      point.slipDistance = decades(-3, 0);
      point.slipRate = decades(-20, 1);
      point.friction = between(0.05, 0.9);
      // one half loses traction, the other half gains some
      point.traction = point.friction * (unit(generator) < 0.5 ? between(0, 1) : between(1, 2));
    }
    const double eta = decades(-2, 1.5);
    const auto found = step<Cfg, Law>(points, stateBefore, eta, decades(-5, -2));
    for (std::size_t i = 0; i < points.size(); ++i) {
      CAPTURE(i);
      checkBalance<Cfg>(points[i], found[i], eta);
    }
  }
}

} // namespace rateandstatelaws

TEST_CASE_TEMPLATE_DEFINE("DR RateAndState holds a fault that loses its shear traction" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStateUnloaded) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using namespace dr::friction_law::cpu;
    using namespace rateandstatelaws;
    using Aging = AgingLaw<Cfg, NoTP<Cfg>>;
    using Slip = SlipLaw<Cfg, NoTP<Cfg>>;
    using Fast = FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>;
    const Point point;
    // of its friction at low slip rates, nothing is left below about 1e-16 m/s
    const Point strengthening{.a = 0.04, .b = 0.014};
    SUBCASE("Locked, aging law") { checkLocked<Cfg, Aging>(point, slowState); }
    SUBCASE("Locked, slip law") { checkLocked<Cfg, Slip>(point, slowState); }
    SUBCASE("Locked, fast velocity weakening") { checkLocked<Cfg, Fast>(point, fastState); }
    SUBCASE("Locked, strengthening") { checkLocked<Cfg, Fast>(strengthening, fastState); }
    SUBCASE("Arrested, aging law") { checkArrested<Cfg, Aging>(point, slowState); }
    SUBCASE("Arrested, slip law") { checkArrested<Cfg, Slip>(point, slowState); }
    SUBCASE("Arrested, fast velocity weakening") { checkArrested<Cfg, Fast>(point, fastState); }
    SUBCASE("Arrested, strengthening") { checkArrested<Cfg, Fast>(strengthening, fastState); }
  }
}

TEST_CASE_TEMPLATE_DEFINE("DR RateAndState balances the traction of random faults" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          RateAndStateRandom) {
  if constexpr (rateandstate::IsIsotropic<Cfg>) {
    using namespace dr::friction_law::cpu;
    using namespace rateandstatelaws;
    SUBCASE("Aging law") { checkRandom<Cfg, AgingLaw<Cfg, NoTP<Cfg>>>(slowState); }
    SUBCASE("Slip law") { checkRandom<Cfg, SlipLaw<Cfg, NoTP<Cfg>>>(slowState); }
    SUBCASE("Fast velocity weakening") {
      checkRandom<Cfg, FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(fastState);
    }
    SUBCASE("Severe velocity weakening") {
      checkRandom<Cfg, SevereVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(severeState);
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(RateAndStateUnloaded, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(RateAndStateRandom, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_RATEANDSTATELAWS_T_H_
