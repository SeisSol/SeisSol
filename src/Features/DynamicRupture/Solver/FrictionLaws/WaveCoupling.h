// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_WAVECOUPLING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_WAVECOUPLING_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <cstddef>
#include <cstdint>
#include <type_traits>

/**
 * What a friction law takes from the waves at the points of a range of a face, and what it hands
 * back to them, over a time step; once for the host and the device. The driver of a law calls, in
 * this order,
 *   the constructor, before the law reads anything of the step,
 *   stresses(ctx, o) for every time point o, in their order: the stresses there if the fault did
 *     not slip,
 *   impose(ctx, o) once the law has the tractions of the time point,
 *   finish(ctx) after the last one, which stores what the cells take, and the energies.
 * A law that solves for all time points at once (coupled::FrictionLawDriver, on the device) calls
 * integrate(ctx, o) after stresses(ctx, o) instead, for what the waves alone contribute, and
 * imposeIntegrated(ctx) once it has the tractions, integrated over the step.
 */
namespace seissol::dr::friction_law {

/**
 * The coupling where the fault hands its cells the traction (FaultHandsTraction): the kernel of the
 * interpolation has solved the Riemann problem of the face for a fault that does not slip
 * (tensor::faultLoad), and the traction after the solve, summed up over the step, is all that the
 * cells take (tensor::imposedTraction).
 */
template <typename Cfg, common::RangeType Type>
class TractionCoupling {
  public:
  using real = Real<Cfg>;
  using Context = FrictionLawContext<Cfg, Type>;

  SEISSOL_HOSTDEVICE TractionCoupling(const Context& ctx, real etaPDamp)
      : etaPDamp_(etaPDamp), energies_(ctx.data->drParameters.isFrictionEnergyRequired),
        acrossFaultVelocities_(ctx.data->drParameters.energiesFromAcrossFaultVelocities),
        eta_(ctx.data->impAndEta[ctx.ltsFace], ctx.data->impedanceMatrices[ctx.ltsFace]) {
    if constexpr (Ahead) {
      next_ = common::loadPointLoad<Cfg>(
          ctx.data->faultLoad[ctx.ltsFace], 0, firstPoint(ctx), energies_);
    }
  }

  SEISSOL_HOSTDEVICE void stresses(Context& ctx, std::uint32_t timeIndex) {
    if constexpr (Ahead) {
      const auto point = firstPoint(ctx);
      point_ = next_;
      if (timeIndex + 1 < misc::TimeSteps<Cfg>) {
        next_ = common::loadPointLoad<Cfg>(
            ctx.data->faultLoad[ctx.ltsFace], timeIndex + 1, point, energies_);
      }
      ctx.faultStresses.normalStress[point] = point_.normalStress * etaPDamp_;
      ctx.faultStresses.traction1[point] = point_.traction1;
      ctx.faultStresses.traction2[point] = point_.traction2;
    } else {
      const auto load =
          common::FaultLoadBlocks<Cfg>(ctx.data->faultLoad[ctx.ltsFace][0])[timeIndex];
      const auto etaPDamp = etaPDamp_;
      auto& faultStresses = ctx.faultStresses;
      forEachPoint(ctx, [&](std::uint32_t point) {
        faultStresses.normalStress[point] =
            load[common::LoadColumns::StickNormal][point] * etaPDamp;
        faultStresses.traction1[point] = load[common::LoadColumns::StickTraction1][point];
        faultStresses.traction2[point] = load[common::LoadColumns::StickTraction2][point];
      });
    }
  }

  SEISSOL_HOSTDEVICE void integrate(const Context& ctx, std::uint32_t timeIndex) {
    if (energies_) {
      const real weight = ctx.args->timeWeights[timeIndex];
      forEachPoint(ctx, [&](std::uint32_t point) {
        if constexpr (Ahead) {
          accumulateEnergies(point, point_, weight);
        } else {
          accumulateEnergies(
              point,
              common::loadPointLoad<Cfg>(ctx.data->faultLoad[ctx.ltsFace], timeIndex, point, true),
              weight);
        }
      });
    }
  }

  SEISSOL_HOSTDEVICE void impose(const Context& ctx, std::uint32_t timeIndex) {
    accumulateTractions(ctx, ctx.args->timeWeights[timeIndex]);
    integrate(ctx, timeIndex);
  }

  SEISSOL_HOSTDEVICE void imposeIntegrated(const Context& ctx) {
    accumulateTractions(ctx, static_cast<real>(1));
  }

  SEISSOL_HOSTDEVICE void finish(const Context& ctx) const {
    const misc::PointColumns<init::imposedTraction<Cfg>, real> imposed(
        ctx.data->imposedTraction[ctx.ltsFace]);
    forEachPoint(ctx, [&](std::uint32_t point) {
      imposed[0][point] = normalStress_[point];
      imposed[1][point] = traction1_[point];
      imposed[2][point] = traction2_[point];
    });

    if (energies_) {
      forEachPoint(ctx, [&](std::uint32_t point) {
        common::addFrictionEnergy<Cfg>(
            ctx.data->energyData[ctx.ltsFace],
            common::FrictionEnergy<Cfg>{.slipNormal = slipNormal_[point],
                                        .slip1 = slip1_[point],
                                        .slip2 = slip2_[point],
                                        .work = work_[point],
                                        .accumulatedSlip = accumulatedSlip_[point]},
            ctx.args->spaceWeights,
            ctx.data->godunovData[ctx.ltsFace],
            acrossFaultVelocities_,
            point);
      });
    }
  }

  private:
  /// On the device, a thread loads what the law reads of a time point ahead of the solve of the
  /// one before it, and once for the stresses and the energies: the friction kernel of a small
  /// layer runs as a chain of dependent instructions, in which every load waits for the memory.
  static constexpr bool Ahead = Type == common::RangeType::GPU;

  /// The part of the energies of a time point of the weight `weight`: none of them depends on what
  /// the friction makes of the tractions (see common::frictionPower).
  SEISSOL_HOSTDEVICE void
      accumulateEnergies(std::uint32_t point, const common::PointLoad<Cfg>& load, real weight) {
    slipNormal_[point] += weight * load.jumpNormal;
    slip1_[point] += weight * load.jump1;
    slip2_[point] += weight * load.jump2;
    work_[point] += weight * common::frictionPower(eta_, load);
    if (acrossFaultVelocities_) {
      accumulatedSlip_[point] += weight * misc::magnitude(load.jumpNormal, load.jump1, load.jump2);
    }
  }

  SEISSOL_HOSTDEVICE void accumulateTractions(const Context& ctx, real weight) {
    const auto& tractionResults = ctx.tractionResults;
    forEachPoint(ctx, [&](std::uint32_t point) {
      normalStress_[point] += weight * tractionResults.normalStress[point];
      traction1_[point] += weight * tractionResults.traction1[point];
      traction2_[point] += weight * tractionResults.traction2[point];
    });
  }

  /// a sum over the time points, per point of the range
  using Sum = PointValues<Cfg, Type>;

  real etaPDamp_;
  bool energies_;
  bool acrossFaultVelocities_;
  common::ShearEta<Cfg> eta_;

  /// what the law reads of the time point, and of the next one, loaded ahead
  common::PointLoad<Cfg> point_{};
  common::PointLoad<Cfg> next_{};

  alignas(pointAlignment<Cfg, Type>()) Sum normalStress_{};
  alignas(pointAlignment<Cfg, Type>()) Sum traction1_{};
  alignas(pointAlignment<Cfg, Type>()) Sum traction2_{};
  alignas(pointAlignment<Cfg, Type>()) Sum slipNormal_{};
  alignas(pointAlignment<Cfg, Type>()) Sum slip1_{};
  alignas(pointAlignment<Cfg, Type>()) Sum slip2_{};
  alignas(pointAlignment<Cfg, Type>()) Sum work_{};
  alignas(pointAlignment<Cfg, Type>()) Sum accumulatedSlip_{};
};

/**
 * The coupling where the fault lifts the state that it imposes on either side into the cells
 * itself: from the states of both sides at the points, with the impedances there, and back to the
 * states that the tractions impose on them.
 */
template <typename Cfg, common::RangeType Type>
class StateCoupling {
  public:
  using real = Real<Cfg>;
  using Context = FrictionLawContext<Cfg, Type>;

  SEISSOL_HOSTDEVICE StateCoupling(const Context& ctx, real etaPDamp) : etaPDamp_(etaPDamp) {
    if constexpr (Ahead) {
      impedances_ = common::loadElasticPointImpedances<Cfg>(
          ctx.data->impAndEta[ctx.ltsFace], etaPDamp, firstPoint(ctx));
      next_ = quantitiesAt(ctx, 0);
    }
  }

  SEISSOL_HOSTDEVICE void stresses(Context& ctx, std::uint32_t timeIndex) {
    if constexpr (Ahead) {
      point_ = next_;
      if (timeIndex + 1 < misc::TimeSteps<Cfg>) {
        next_ = quantitiesAt(ctx, timeIndex + 1);
      }
      common::precomputeStressFromPointValues<Cfg, Type>(
          ctx.faultStresses, impedances_, point_, firstPoint(ctx));
    } else {
      common::precomputeStressFromQInterpolated<Cfg, Type>(
          ctx.faultStresses,
          ctx.data->impAndEta[ctx.ltsFace],
          ctx.data->impedanceMatrices[ctx.ltsFace],
          ctx.data->qInterpolatedPlus[ctx.ltsFace],
          ctx.data->qInterpolatedMinus[ctx.ltsFace],
          etaPDamp_,
          timeIndex,
          firstPoint(ctx));
    }
  }

  SEISSOL_HOSTDEVICE void integrate(const Context& ctx, std::uint32_t timeIndex) {
    static_assert(Ahead, "The states of the sides are not integrated over the step.");
    quantities_.add(point_, ctx.args->timeWeights[timeIndex]);
  }

  SEISSOL_HOSTDEVICE void impose(const Context& ctx, std::uint32_t timeIndex) {
    if constexpr (Ahead) {
      accumulateTractions(ctx, ctx.args->timeWeights[timeIndex]);
      integrate(ctx, timeIndex);
    } else {
      common::postcomputeImposedStateFromNewStress<Cfg, Type>(
          imposedState_,
          ctx.faultStresses,
          ctx.tractionResults,
          ctx.data->impAndEta[ctx.ltsFace],
          ctx.data->impedanceMatrices[ctx.ltsFace],
          ctx.data->qInterpolatedPlus[ctx.ltsFace],
          ctx.data->qInterpolatedMinus[ctx.ltsFace],
          timeIndex,
          ctx.args->timeWeights[timeIndex],
          firstPoint(ctx));
    }
  }

  SEISSOL_HOSTDEVICE void imposeIntegrated(const Context& ctx) {
    static_assert(Ahead, "The states of the sides are not integrated over the step.");
    accumulateTractions(ctx, static_cast<real>(1));
  }

  SEISSOL_HOSTDEVICE void finish(const Context& ctx) {
    if constexpr (Ahead) {
      // the imposed state is linear in the quantities and the tractions of a time point, so that it
      // follows once from what they integrate to
      constexpr auto One = static_cast<real>(1);
      common::postcomputeImposedStateFromPointValues<Cfg, Type>(
          imposedState_, tractions_, impedances_, quantities_, One, firstPoint(ctx));
      if constexpr (FaultSubtractsOwnTrace<Cfg>) {
        common::subtractOwnTracesFromPointValues<Cfg, Type>(
            imposedState_, quantities_, One, firstPoint(ctx));
      }
    } else if constexpr (FaultSubtractsOwnTrace<Cfg>) {
      common::subtractOwnTraces<Cfg, Type>(imposedState_,
                                           ctx.data->qInterpolatedPlus[ctx.ltsFace],
                                           ctx.data->qInterpolatedMinus[ctx.ltsFace],
                                           ctx.args->timeWeights,
                                           firstPoint(ctx));
    }

    common::finalizeImposedState<Cfg, Type>(imposedState_,
                                            ctx.data->imposedStatePlus[ctx.ltsFace],
                                            ctx.data->imposedStateMinus[ctx.ltsFace],
                                            firstPoint(ctx));

    if (ctx.data->drParameters.isFrictionEnergyRequired) {
      common::computeFrictionEnergy<Cfg, Type>(
          ctx.data->energyData[ctx.ltsFace],
          ctx.data->qInterpolatedPlus[ctx.ltsFace],
          ctx.data->qInterpolatedMinus[ctx.ltsFace],
          ctx.data->impAndEta[ctx.ltsFace],
          ctx.data->impedanceMatrices[ctx.ltsFace],
          ctx.args->timeWeights,
          ctx.args->spaceWeights,
          ctx.data->godunovData[ctx.ltsFace],
          ctx.data->drParameters.energiesFromAcrossFaultVelocities,
          firstPoint(ctx));
    }
  }

  private:
  /// On the device, a thread loads the impedances of its point once for the step, and the
  /// interpolated quantities of a time point once for its stresses and the imposed state, ahead of
  /// the solve of the time point before it (see common::ElasticPointQuantities).
  static constexpr bool Ahead = Type == common::RangeType::GPU &&
                                (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
                                 model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic);

  SEISSOL_HOSTDEVICE static common::ElasticPointQuantities<Cfg>
      quantitiesAt(const Context& ctx, std::uint32_t timeIndex) {
    return common::loadElasticPointQuantities<Cfg>(ctx.data->qInterpolatedPlus[ctx.ltsFace],
                                                   ctx.data->qInterpolatedMinus[ctx.ltsFace],
                                                   timeIndex,
                                                   firstPoint(ctx));
  }

  SEISSOL_HOSTDEVICE void accumulateTractions(const Context& ctx, real weight) {
    const auto point = firstPoint(ctx);
    tractions_.normalStress[point] += weight * ctx.tractionResults.normalStress[point];
    tractions_.traction1[point] += weight * ctx.tractionResults.traction1[point];
    tractions_.traction2[point] += weight * ctx.tractionResults.traction2[point];
  }

  real etaPDamp_;

  common::ElasticPointImpedances<Cfg> impedances_{};
  /// the quantities of the time point, and of the next one, loaded ahead
  common::ElasticPointQuantities<Cfg> point_{};
  common::ElasticPointQuantities<Cfg> next_{};
  /// the quantities and the tractions, integrated over the step
  common::ElasticPointQuantities<Cfg> quantities_{};
  TractionResults<Cfg, Context::Exec> tractions_{};

  alignas(pointAlignment<Cfg, Type>()) ImposedState<Cfg, Context::Exec> imposedState_{};
};

/// The coupling of the configuration `Cfg`.
template <typename Cfg, common::RangeType Type>
using WaveCoupling = std::
    conditional_t<FaultHandsTraction<Cfg>, TractionCoupling<Cfg, Type>, StateCoupling<Cfg, Type>>;

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_WAVECOUPLING_H_
