// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_LANEWAVECOUPLING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_LANEWAVECOUPLING_H_

#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <cstddef>
#include <cstdint>
#include <type_traits>

/**
 * What the solve of all time points at once (CoupledTimeSolve.h) takes from the waves at a point of
 * a fault face, and what it hands back to them: the counterpart of WaveCoupling, which goes from
 * one time point to the next, for the time points on the lanes of the point. The solve calls, in
 * this order,
 *   the constructor, on every lane with the time point that it reads, next to its other loads,
 *   stresses(...): those of the time point of the lane if the fault did not slip,
 *   impose(...) with the tractions after the solve, on all lanes together: the sums over the step,
 *   store(...) on one lane of the point: what the cells take, and the energies.
 */
namespace seissol::dr::friction_law::gpu::coupled {

/// The coupling where the fault hands its cells the traction (see TractionCoupling).
template <typename Cfg>
class LaneTractionCoupling {
  public:
  using real = Real<Cfg>;

  SEISSOL_DEVICE LaneTractionCoupling(const FrictionLawData<Cfg>& data,
                                      std::size_t face,
                                      std::uint32_t point,
                                      std::uint32_t timeIndex,
                                      real etaPDamp)
      : etaPDamp_(etaPDamp), energies_(data.drParameters.isFrictionEnergyRequired),
        load_(common::loadPointLoad<Cfg>(data.faultLoad[face], timeIndex, point, energies_)) {}

  SEISSOL_DEVICE void stresses(FaultStresses<Cfg, Executor::Device>& faultStresses,
                               std::uint32_t point) const {
    faultStresses.normalStress[point] = load_.normalStress * etaPDamp_;
    faultStresses.traction1[point] = load_.traction1;
    faultStresses.traction2[point] = load_.traction2;
  }

  /// `timeWeight` is the weight of the time point of the lane in an integral over the step, 0 on
  /// the lanes beyond the time points.
  template <typename LanesT>
  SEISSOL_DEVICE void impose(const FrictionLawData<Cfg>& data,
                             std::size_t face,
                             std::uint32_t point,
                             const LanesT& lanes,
                             const TractionResults<Cfg, Executor::Device>& tractionResults,
                             real timeWeight) {
    normalStress_ = lanes.sum(timeWeight * tractionResults.normalStress[point]);
    traction1_ = lanes.sum(timeWeight * tractionResults.traction1[point]);
    traction2_ = lanes.sum(timeWeight * tractionResults.traction2[point]);
    if (energies_) {
      const common::ShearEta<Cfg> eta(data.impAndEta[face], data.impedanceMatrices[face]);
      energy_.slipNormal = lanes.sum(timeWeight * load_.jumpNormal);
      energy_.slip1 = lanes.sum(timeWeight * load_.jump1);
      energy_.slip2 = lanes.sum(timeWeight * load_.jump2);
      energy_.work = lanes.sum(timeWeight * common::frictionPower(eta, load_));
      if (data.drParameters.energiesFromAcrossFaultVelocities) {
        energy_.accumulatedSlip =
            lanes.sum(timeWeight * misc::magnitude(load_.jumpNormal, load_.jump1, load_.jump2));
      }
    }
  }

  SEISSOL_DEVICE void store(const FrictionLawData<Cfg>& data,
                            const FrictionLawArgs<Cfg>& args,
                            std::size_t face,
                            std::uint32_t point) const {
    const misc::PointColumns<init::imposedTraction<Cfg>, real> imposed(data.imposedTraction[face]);
    imposed[0][point] = normalStress_;
    imposed[1][point] = traction1_;
    imposed[2][point] = traction2_;
    if (energies_) {
      common::addFrictionEnergy<Cfg>(data.energyData[face],
                                     energy_,
                                     args.spaceWeights,
                                     data.godunovData[face],
                                     data.drParameters.energiesFromAcrossFaultVelocities,
                                     point);
    }
  }

  private:
  real etaPDamp_;
  bool energies_;
  common::PointLoad<Cfg> load_;

  // over the step, after impose()
  real normalStress_{};
  real traction1_{};
  real traction2_{};
  common::FrictionEnergy<Cfg> energy_{};
};

/// The coupling where the fault lifts the state that it imposes on either side into the cells
/// itself (see StateCoupling).
template <typename Cfg>
class LaneStateCoupling {
  public:
  using real = Real<Cfg>;

  SEISSOL_DEVICE LaneStateCoupling(const FrictionLawData<Cfg>& data,
                                   std::size_t face,
                                   std::uint32_t point,
                                   std::uint32_t timeIndex,
                                   real etaPDamp)
      : impedances_(common::loadElasticPointImpedances<Cfg>(data.impAndEta[face], etaPDamp, point)),
        quantities_(common::loadElasticPointQuantities<Cfg>(
            data.qInterpolatedPlus[face], data.qInterpolatedMinus[face], timeIndex, point)) {}

  SEISSOL_DEVICE void stresses(FaultStresses<Cfg, Executor::Device>& faultStresses,
                               std::uint32_t point) const {
    common::precomputeStressFromPointValues<Cfg, common::RangeType::GPU>(
        faultStresses, impedances_, quantities_, point);
  }

  template <typename LanesT>
  SEISSOL_DEVICE void impose(const FrictionLawData<Cfg>& /*data*/,
                             std::size_t /*face*/,
                             std::uint32_t point,
                             const LanesT& lanes,
                             const TractionResults<Cfg, Executor::Device>& tractionResults,
                             real timeWeight) {
    using namespace seissol::dr::misc::quantity_indices;
    ImposedState<Cfg, Executor::Device> ofLane{};
    common::postcomputeImposedStateFromPointValues<Cfg, common::RangeType::GPU>(
        ofLane, tractionResults, impedances_, quantities_, timeWeight, point);
    if constexpr (FaultSubtractsOwnTrace<Cfg>) {
      common::subtractOwnTracesFromPointValues<Cfg, common::RangeType::GPU>(
          ofLane, quantities_, timeWeight, point);
    }
    // the traction is the same on both sides
    for (const auto q : {N, T1, T2}) {
      imposedState_.plus[q][point] = lanes.sum(ofLane.plus[q][point]);
      imposedState_.minus[q][point] = imposedState_.plus[q][point];
    }
    for (const auto q : {U, V, W}) {
      imposedState_.plus[q][point] = lanes.sum(ofLane.plus[q][point]);
      imposedState_.minus[q][point] = lanes.sum(ofLane.minus[q][point]);
    }
  }

  SEISSOL_DEVICE void store(const FrictionLawData<Cfg>& data,
                            const FrictionLawArgs<Cfg>& args,
                            std::size_t face,
                            std::uint32_t point) const {
    common::finalizeImposedState<Cfg, common::RangeType::GPU>(
        imposedState_, data.imposedStatePlus[face], data.imposedStateMinus[face], point);
    if (data.drParameters.isFrictionEnergyRequired) {
      common::computeFrictionEnergy<Cfg, common::RangeType::GPU>(
          data.energyData[face],
          data.qInterpolatedPlus[face],
          data.qInterpolatedMinus[face],
          data.impAndEta[face],
          data.impedanceMatrices[face],
          args.timeWeights,
          args.spaceWeights,
          data.godunovData[face],
          data.drParameters.energiesFromAcrossFaultVelocities,
          point);
    }
  }

  private:
  common::ElasticPointImpedances<Cfg> impedances_;
  common::ElasticPointQuantities<Cfg> quantities_;

  // over the step, after impose()
  ImposedState<Cfg, Executor::Device> imposedState_{};
};

/// The coupling of the configuration `Cfg`.
template <typename Cfg>
using LaneWaveCoupling =
    std::conditional_t<FaultHandsTraction<Cfg>, LaneTractionCoupling<Cfg>, LaneStateCoupling<Cfg>>;

} // namespace seissol::dr::friction_law::gpu::coupled

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_LANEWAVECOUPLING_H_
