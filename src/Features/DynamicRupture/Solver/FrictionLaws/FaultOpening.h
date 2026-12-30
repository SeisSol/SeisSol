// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FAULTOPENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FAULTOPENING_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultOpening.h"
#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cstdint>

/**
 * How a fault opens and closes while a friction law evaluates it (see opening::Gap). It takes place
 * before the law of a sub-step, and leaves it a fault as the law knows it: one that has the normal
 * velocities of the open or closing gap already, and no compression where the fault is open. So the
 * laws themselves need not know the gap, but for what the opening does to their state.
 */
namespace seissol::dr::friction_law {

/// Whether the fault of `ctx` may open.
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline bool opens(const FrictionLawContext<Cfg, Type>& ctx) {
  return ctx.data->gap != nullptr;
}

/// Turns the slip rates `rates` at the points of the range into the rates at which the two sides
/// move relative to each other, by the opening rates of the last sub-step.
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void addOpeningRate(const FrictionLawContext<Cfg, Type>& ctx,
                                              PointValues<Cfg, Type>& rates) {
  forEachPoint(ctx, [&](std::uint32_t pointIndex) {
    rates[pointIndex] =
        misc::magnitude(rates[pointIndex], ctx.data->openingRate[ctx.ltsFace][pointIndex]);
  });
}

/// What the two sides of a point do in a sub-step.
template <typename RealT>
struct OpeningSolution {
  /// the opening rate (m/s); negative while a gap closes, zero where the two sides stay together
  RealT rate{};
  /// whether there is a gap at the end of the sub-step
  bool isOpen{};
};

/// A point of a fault that feels no friction, where slip and opening do not act on each other: in
/// an isotropic medium.
template <typename RealT>
struct UncoupledPoint {
  /// the effective normal stress that it has while its two sides stay together (Pa)
  RealT stick{};
  /// the impedance along the normal of the fault (Pa s/m)
  RealT eta{};

  /// Its effective normal stress while it opens at the rate `rate`.
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE RealT normalStressAt(RealT rate) const {
    return stick - eta * rate;
  }

  /// The rate at which it opens across `gap`, or closes the gap without reaching its end.
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE RealT
      openingRate(const opening::Gap<RealT>& gap) const {
    return gap.openingRate(stick, eta);
  }
};

/**
 * A point of a fault that feels no friction in an anisotropic medium, where slip changes the normal
 * stress and an opening the shear traction,
 *
 *   sigma = stick - eta_nn V - eta_nt v ,   tau = tau_stick - eta_tn V - eta_tt v .
 *
 * It slides under all of its shear traction but the one that the bond holds, `cohesion`, whatever
 * its normal stress is.
 */
template <typename Cfg>
struct CoupledPoint {
  using real = Real<Cfg>;
  static_assert(model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic);

  const ImpedancesAndEta<Cfg>& impAndEta;
  /// eta is symmetric, with the normal direction first
  const ImpedanceMatrices<Cfg>& impedanceMatrices;
  /// the effective normal stress and the shear traction that it has while its two sides stay
  /// together and do not slide (Pa)
  real stick{};
  real traction1{};
  real traction2{};
  /// the part of the shear traction that it holds (Pa)
  real cohesion{};

  /// Its effective normal stress while it opens at the rate `rate`.
  [[nodiscard]] SEISSOL_HOSTDEVICE real normalStressAt(real rate) const {
    const real* eta = impedanceMatrices.eta;
    return stick - eta[0] * rate -
           normalStressOfSliding(
               impedanceMatrices, traction1 - eta[1] * rate, traction2 - eta[2] * rate);
  }

  /// The rate at which it opens across `gap`, or closes the gap without reaching its end.
  [[nodiscard]] SEISSOL_HOSTDEVICE real openingRate(const opening::Gap<real>& gap) const {
    const real etaNormal = impedanceMatrices.eta[0];
    // while the gap loses its pressure, and if it has lost it (see opening::Gap::openingRate)
    const real whileFalling = openingRate(etaNormal + gap.stiffness() * gap.duration,
                                          gap.bond + gap.stiffness() * gap.width);
    if (gap.pressureLoss > 0 && gap.width + whileFalling * gap.duration > gap.pressureLossWidth) {
      return openingRate(etaNormal, gap.bond + gap.pressureLoss);
    }
    return whileFalling;
  }

  private:
  /// How the sliding under the shear tractions `t1` and `t2` changes the normal stress, with the
  /// impedance of `matrices`.
  [[nodiscard]] SEISSOL_HOSTDEVICE real
      normalStressOfSliding(const ImpedanceMatrices<Cfg>& matrices, real t1, real t2) const {
    common::SlipRateSolution<Cfg> slip{};
    common::solveSlipRate<Cfg>(impAndEta,
                               matrices,
                               t1,
                               t2,
                               misc::magnitude(t1, t2),
                               FaultStrength<real>{.atRest = cohesion, .slope = 0},
                               nrd::NoDamping{},
                               slip);
    const real* eta = impedanceMatrices.eta;
    return slip.slipRate * (eta[1] * slip.direction1 + eta[2] * slip.direction2);
  }

  /**
   * The opening rate where the gap takes the normal stress `stress`, and what it takes more grows
   * with the opening rate, together with what the medium takes, by `resistance`. As the sliding
   * does not depend on the normal stress, the equations can be solved for the opening rate, which
   * leaves an equation for the slip rate v alone, with the impedance eta_tt - eta_tn eta_nt /
   * resistance.
   */
  [[nodiscard]] SEISSOL_HOSTDEVICE real openingRate(real resistance, real stress) const {
    constexpr std::uint32_t Count = 3;
    const real* eta = impedanceMatrices.eta;
    ImpedanceMatrices<Cfg> reduced{};
    for (std::uint32_t row = 1; row < Count; ++row) {
      for (std::uint32_t column = 1; column < Count; ++column) {
        reduced.eta[column * Count + row] =
            eta[column * Count + row] - eta[row] * eta[column] / resistance;
      }
    }
    const real withoutSliding = (stick - stress) / resistance;
    return withoutSliding - normalStressOfSliding(reduced,
                                                  traction1 - eta[1] * withoutSliding,
                                                  traction2 - eta[2] * withoutSliding) /
                                resistance;
  }
};

/// What `point` does in the sub-step of `gap`: its two sides touch in the end if the bond takes the
/// normal stress that this leaves. (The solution goes out through a reference, see
/// common::solveSlipRate.)
template <typename RealT, typename PointT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE void solveOpening(const opening::Gap<RealT>& gap,
                                                           const PointT& point,
                                                           OpeningSolution<RealT>& solution) {
  const RealT closing = gap.closingRate();
  solution.isOpen = point.normalStressAt(closing) > gap.bond;
  solution.rate = solution.isOpen ? std::max(point.openingRate(gap), closing) : closing;
}

/**
 * Opens and closes the fault at the points of the range of `ctx` in the sub-step `timeIndex`, which
 * begins at the time `time`, after evaluateStresses: finds the opening rates and moves the gaps
 * on, and takes what the opening changes off the stresses that the friction law gets. The bond of
 * the two sides is the one at the start of the sub-step.
 *
 * The opening rate counts for the weight of the time point in the integral over the step, as it
 * does in the state that the step imposes on both sides. So the gap is the difference of their
 * displacements, and it closes exactly when they meet.
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void
    openFault(FrictionLawContext<Cfg, Type>& ctx, std::uint32_t timeIndex, Real<Cfg> time) {
  using real = Real<Cfg>;
  constexpr bool IsCoupled = model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic;

  const auto ltsFace = ctx.ltsFace;
  const auto& data = *ctx.data;
  const real duration = ctx.args->timeWeights[timeIndex];
  const real riseTime = data.drParameters.forcedRuptureRiseTime;
  const real gapPressure = data.drParameters.gapPressure;
  FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = data.impAndEta[ltsFace];
  FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices = data.impedanceMatrices[ltsFace];

  // what is left of the bond
  forEachPoint(ctx, [&](std::uint32_t pointIndex) {
    ctx.cohesionShare[pointIndex] =
        opening::bondShare(data.accumulatedSlipMagnitude[ltsFace][pointIndex],
                           data.opening[ltsFace][pointIndex],
                           data.bondDistance[ltsFace][pointIndex]);
  });
  if (data.forcedRuptureTime != nullptr) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real broken =
          common::forcedRupture(time, data.forcedRuptureTime[ltsFace][pointIndex], riseTime);
      ctx.cohesionShare[pointIndex] =
          std::min(ctx.cohesionShare[pointIndex], static_cast<real>(1.0) - broken);
    });
  }

  forEachPoint<!IsCoupled>(ctx, [&](std::uint32_t pointIndex) {
    const opening::Gap<real> gap{
        .width = data.gap[ltsFace][pointIndex],
        .duration = duration,
        .bond = data.tensileStrength[ltsFace][pointIndex] * ctx.cohesionShare[pointIndex],
        .pressureLoss = data.gapPressureLoss[ltsFace][pointIndex],
        .pressureLossWidth = data.gapPressureLossWidth[ltsFace][pointIndex]};
    const real stick = ctx.strengthNormalStress[pointIndex] - gapPressure;

    OpeningSolution<real> solution{};
    real etaNormal{};
    if constexpr (IsCoupled) {
      const CoupledPoint<Cfg> point{
          .impAndEta = impAndEta,
          .impedanceMatrices = impedanceMatrices,
          .stick = stick,
          .traction1 =
              ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex],
          .traction2 =
              ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex],
          .cohesion = data.cohesion == nullptr
                          ? static_cast<real>(0.0)
                          : -data.cohesion[ltsFace][pointIndex] * ctx.cohesionShare[pointIndex]};
      solveOpening(gap, point, solution);
      etaNormal = impedanceMatrices.eta[0];
      ctx.faultStresses.traction1[pointIndex] -= impedanceMatrices.eta[1] * solution.rate;
      ctx.faultStresses.traction2[pointIndex] -= impedanceMatrices.eta[2] * solution.rate;
    } else {
      etaNormal = impAndEta.etaP;
      solveOpening(gap, UncoupledPoint<real>{.stick = stick, .eta = etaNormal}, solution);
    }
    ctx.faultStresses.normalStress[pointIndex] -= etaNormal * solution.rate;
    ctx.strengthNormalStress[pointIndex] =
        solution.isOpen ? opening::NoContact<real>
                        : ctx.strengthNormalStress[pointIndex] - etaNormal * solution.rate;

    const real opened = std::max(solution.rate, static_cast<real>(0.0));
    ctx.openingRate[pointIndex] = opened;
    // in contact, the cohesion is a part of the friction, whatever is left of the bond
    ctx.cohesionShare[pointIndex] =
        solution.isOpen ? ctx.cohesionShare[pointIndex] : static_cast<real>(1.0);

    data.gap[ltsFace][pointIndex] =
        solution.isOpen ? std::max(gap.width + solution.rate * duration, static_cast<real>(0.0))
                        : static_cast<real>(0.0);
    data.opening[ltsFace][pointIndex] += opened * duration;
    data.openingRate[ltsFace][pointIndex] = solution.rate;
  });
}

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FAULTOPENING_H_
