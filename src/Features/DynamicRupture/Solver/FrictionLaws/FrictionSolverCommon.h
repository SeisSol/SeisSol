// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/RoughnessDrag.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

/**
 * What the friction laws have in common, on the host and the device. The functions are defined in
 * the header, so that the kernels of the device can inline them.
 */
namespace seissol::dr::friction_law::common {

/// The bounds and the step of a loop, for the compiler to know them. Size is the distance of the
/// bounds, not the number of steps.
template <uint32_t StartT, uint32_t EndT, uint32_t StepT>
struct ForLoopRange {
  static constexpr uint32_t Start{StartT};
  static constexpr uint32_t End{EndT};
  static constexpr uint32_t Step{StepT};
  static constexpr uint32_t Size{EndT - StartT};
};

/// Which points of a face a function handles in one call: all of them (padding included) on the
/// host, the one of the calling thread on the device. Its parameter `startIndex` is the first of
/// them.
enum class RangeType { CPU, GPU };

/// The loop over the points that a function handles in one call: from 0 to
/// dr::misc::NumPaddedPoints on the host, a single point on the device.
template <typename Cfg, RangeType Type>
struct NumPoints {
  private:
  using CpuRange = ForLoopRange<0, dr::misc::NumPaddedPoints<Cfg>, 1>;
  using GpuRange = ForLoopRange<0, 1, 1>;

  public:
  using Range = std::conditional_t<Type == RangeType::CPU, CpuRange, GpuRange>;
};

/// The loop over the values of a state at the points of a face (tensor::QInterpolated) that a
/// function handles in one call: all of them on the host, those of a single point on the device.
template <typename Cfg, RangeType Type>
struct QInterpolated {
  private:
  using CpuRange = ForLoopRange<0, tensor::QInterpolated<Cfg>::size(), 1>;
  using GpuRange = ForLoopRange<0, tensor::QInterpolated<Cfg>::size(), misc::NumPaddedPoints<Cfg>>;

  public:
  using Range = std::conditional_t<Type == RangeType::CPU, CpuRange, GpuRange>;
};

/// Where the code for the points of a range runs, on the host or on the device (`Exec`); it chooses
/// between the two forms of FaultStresses and its like.
template <RangeType Type>
struct RangeExecutor;

template <>
struct RangeExecutor<RangeType::CPU> {
  static constexpr Executor Exec = Executor::Host;
};

template <>
struct RangeExecutor<RangeType::GPU> {
  static constexpr Executor Exec = Executor::Device;
};

/**
 * The stresses at the fault at a time point of the step if it did not slip, from the unknowns of
 * both sides; see equations (A2) from Pelties et al. 2014. Definitions of eta and the impedance Z
 * are found in Carsten Uphoff's dissertation, on page 47 and in equation (4.51) respectively.
 *
 * @param[out] faultStresses the stresses at the points of the range
 * @param[in] impAndEta the impedances of both sides, and eta
 * @param[in] impedanceMatrices the same as matrices, for anisotropic and poroelastic materials
 * @param[in] qInterpolatedPlus the unknowns of the plus side at the time points of the step
 * @param[in] qInterpolatedMinus the unknowns of the minus side at the time points of the step
 * @param[in] etaPDamp a factor on the normal stress, 1 to leave it as it is
 * @param[in] step the index of the time point in the step
 * @param[in] startLoopIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void precomputeStressFromQInterpolated(
    FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const ImpedancesAndEta<Cfg>& __restrict impAndEta,
    [[maybe_unused]] const ImpedanceMatrices<Cfg>& __restrict impedanceMatrices,
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    Real<Cfg> etaPDamp,
    uint32_t step,
    uint32_t startLoopIndex = 0) {
  static_assert(tensor::QInterpolated<Cfg>::Shape[multisim::BasisDim<Cfg>] ==
                    tensor::resample<Cfg>::Shape[0],
                "Different number of quadrature points?");

  const auto o = step;

  using QInterpolatedShapeT =
      const Real<Cfg>(*__restrict)[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus));
  const auto* __restrict qIMinus = (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus));

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
                model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic) {
    const auto etaP = impAndEta.etaP * etaPDamp;
    const auto etaS = impAndEta.etaS;
    const auto invZp = impAndEta.invZp;
    const auto invZs = impAndEta.invZs;
    const auto invZpNeig = impAndEta.invZpNeig;
    const auto invZsNeig = impAndEta.invZsNeig;

    using namespace dr::misc::quantity_indices;

    using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i{startLoopIndex + index};
      faultStresses.normalStress[i] =
          etaP * (qIMinus[o][U][i] - qIPlus[o][U][i] + qIPlus[o][N][i] * invZp +
                  qIMinus[o][N][i] * invZpNeig);

      faultStresses.traction1[i] =
          etaS * (qIMinus[o][V][i] - qIPlus[o][V][i] + qIPlus[o][T1][i] * invZs +
                  qIMinus[o][T1][i] * invZsNeig);

      faultStresses.traction2[i] =
          etaS * (qIMinus[o][W][i] - qIPlus[o][W][i] + qIPlus[o][T2][i] * invZs +
                  qIMinus[o][T2][i] * invZsNeig);
    }
  } else {
    // poroelastic kernel (for CPU+GPU)
    // TODO: generalize and unify with the above (probably using either templates or Yateto)
    // (the v1.1.0-1.3.1 Yateto+selector matrix based kernel was removed since GPU support was
    // missing)
    //
    // etaPDamp scales the fault-normal response only. The elastic branch does that by damping
    // etaP; here eta is not diagonal, but since res[0] = sum_k eta(0,k) * x_k, damping row 0 of
    // eta and damping res[0] are the same thing -- so it is applied at the very end. The
    // poroelastic fluid pressure res[3] is deliberately left undamped, matching the elastic
    // behaviour of only touching the normal traction.

    using namespace dr::misc::quantity_indices;

    using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      auto i{startLoopIndex + index};

      constexpr uint32_t Count =
          model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic ? 4 : 3;

      // Compute Theta from eq (4.53) in Carsten's thesis

      Real<Cfg> velDiff[Count]{};
      velDiff[0] = qIMinus[o][U][i] - qIPlus[o][U][i];
      velDiff[1] = qIMinus[o][V][i] - qIPlus[o][V][i];
      velDiff[2] = qIMinus[o][W][i] - qIPlus[o][W][i];

      Real<Cfg> strP[Count]{};
      Real<Cfg> strM[Count]{};
      const auto rowCompute = [&](auto linear, auto qindex) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          strP[j] += impedanceMatrices.impedance[linear * Count + j] * qIPlus[o][qindex][i];
          strM[j] += impedanceMatrices.impedanceNeig[linear * Count + j] * qIMinus[o][qindex][i];
        }
      };
      rowCompute(0, N);
      rowCompute(1, T1);
      rowCompute(2, T2);

      if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic) {
        velDiff[3] = qIMinus[o][FU][i] - qIPlus[o][FU][i];
        rowCompute(3, FP);
      }

      Real<Cfg> res[Count]{};
#pragma unroll
      for (std::uint32_t k = 0; k < Count; ++k) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          res[j] += impedanceMatrices.eta[k * Count + j] * (velDiff[k] + strP[k] + strM[k]);
        }
      }

      faultStresses.normalStress[i] = res[0] * etaPDamp;
      faultStresses.traction1[i] = res[1];
      faultStresses.traction2[i] = res[2];
      if constexpr (HasPoreFluid<Cfg>) {
        // the fault holds nothing back so far, see holdBackPoreFluid
        faultStresses.fluidPressure[i] = res[3];
        faultStresses.sidePressures.plus[i] = res[3];
        faultStresses.sidePressures.minus[i] = res[3];
      }
    }
  }
}

/**
 * Takes into the stresses at a fault in a porous medium that it holds back the pore fluid (see
 * FaultSkin): the pore pressures of both sides, which differ then, and the part of the normal
 * stress that follows from it. Nothing changes on a face without a skin.
 *
 * @param[in,out] faultStresses the stresses of precomputeStressFromQInterpolated, without a skin
 * @param[in] skin the skin of the face
 * @param[in] strengthPorePressure which pore pressure the strength takes
 * @param[in] qInterpolatedPlus the unknowns of the plus side at the time points of the step
 * @param[in] qInterpolatedMinus the unknowns of the minus side at the time points of the step
 * @param[in] etaPDamp the factor on the normal stress
 * @param[in] step the index of the time point in the step
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void holdBackPoreFluid(
    FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const FaultSkin<Cfg>& __restrict skin,
    misc::StrengthPorePressure strengthPorePressure,
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    Real<Cfg> etaPDamp,
    uint32_t step,
    uint32_t startIndex = 0) {
  static_assert(HasPoreFluid<Cfg>);
  using real = Real<Cfg>;
  if (!skin.exists) {
    return;
  }

  using QInterpolatedShapeT =
      const real(*__restrict)[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus))[step];
  const auto* __restrict qIMinus =
      (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus))[step];
  using namespace dr::misc::quantity_indices;
  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    const real jump = skin.template pressureJump<real>(
        i,
        {qIPlus[N][i], qIPlus[FP][i], qIPlus[U][i], qIPlus[FU][i]},
        {qIMinus[N][i], qIMinus[FP][i], qIMinus[U][i], qIMinus[FU][i]});
    const real pressureMinus = faultStresses.fluidPressure[i] - skin.pressureShare * jump;
    const real pressurePlus = pressureMinus + jump;

    faultStresses.normalStress[i] -= etaPDamp * skin.stressShare * jump;
    faultStresses.sidePressures.plus[i] = pressurePlus;
    faultStresses.sidePressures.minus[i] = pressureMinus;
    faultStresses.fluidPressure[i] =
        strengthPressure<real>(strengthPorePressure, pressurePlus, pressureMinus);
  }
}

/**
 * Seeds the post-solve tractions with the trial ("stick") state.
 *
 * At the moment this only concerns the fault-normal stress: for every impedance that is block
 * diagonal in the fault-normal direction versus the two tangential ones -- i.e. everything except
 * anisotropy -- a frictional interface with no opening leaves the normal stress at its trial value,
 * so the friction laws never touch it. Seeding it here keeps those friction laws free of
 * boilerplate and makes postcomputeImposedStateFromNewStress read a single, well-defined source.
 *
 * @param[in] faultStresses trial stresses from precomputeStressFromQInterpolated
 * @param[out] tractionResults the tractions, of which only the normal stress is set
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void initializeTractionResults(
    const FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    TractionResults<Cfg, RangeExecutor<Type>::Exec>& __restrict tractionResults,
    uint32_t startIndex = 0) {
  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    tractionResults.normalStress[i] = faultStresses.normalStress[i];
  }
}

/**
 * Adds the states that the tractions after the friction solve impose on both sides at a time point
 * of the step, times the weight of that time point; see equation (4.60) of Carsten Uphoff's
 * dissertation.
 *
 * @param[in,out] state the sums over the time points
 * @param[in] faultStresses the trial stresses, whose pore pressures friction leaves as they are
 * @param[in] tractionResults the tractions after the friction solve
 * @param[in] impAndEta the impedances of both sides
 * @param[in] impedanceMatrices the same as matrices, for anisotropic and poroelastic materials
 * @param[in] qInterpolatedPlus the unknowns of the plus side at the time points of the step
 * @param[in] qInterpolatedMinus the unknowns of the minus side at the time points of the step
 * @param[in] step the index of the time point in the step
 * @param[in] weight the weight of the time point in the integral over the step
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void postcomputeImposedStateFromNewStress(
    ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
    [[maybe_unused]] const FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const TractionResults<Cfg, RangeExecutor<Type>::Exec>& __restrict tractionResults,
    const ImpedancesAndEta<Cfg>& __restrict impAndEta,
    [[maybe_unused]] const ImpedanceMatrices<Cfg>& __restrict impedanceMatrices,
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    uint32_t step,
    Real<Cfg> weight,
    uint32_t startIndex = 0) {

  using NumPointsRange = NumPoints<Cfg, Type>::Range;

  const auto o = step;

  using QInterpolatedShapeT =
      const Real<Cfg>(*__restrict)[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
                model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic) {
    const auto invZs = impAndEta.invZs;
    const auto invZp = impAndEta.invZp;
    const auto invZsNeig = impAndEta.invZsNeig;
    const auto invZpNeig = impAndEta.invZpNeig;

    using namespace dr::misc::quantity_indices;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
         index += NumPointsRange::Step) {
      const auto i{startIndex + index};

      const auto normalStress = tractionResults.normalStress[i];
      const auto traction1 = tractionResults.traction1[i];
      const auto traction2 = tractionResults.traction2[i];

      state.minus[N][i] += weight * normalStress;
      state.minus[T1][i] += weight * traction1;
      state.minus[T2][i] += weight * traction2;
      state.minus[U][i] +=
          weight * (qIMinus[o][U][i] - invZpNeig * (normalStress - qIMinus[o][N][i]));
      state.minus[V][i] +=
          weight * (qIMinus[o][V][i] - invZsNeig * (traction1 - qIMinus[o][T1][i]));
      state.minus[W][i] +=
          weight * (qIMinus[o][W][i] - invZsNeig * (traction2 - qIMinus[o][T2][i]));

      state.plus[N][i] += weight * normalStress;
      state.plus[T1][i] += weight * traction1;
      state.plus[T2][i] += weight * traction2;
      state.plus[U][i] += weight * (qIPlus[o][U][i] + invZp * (normalStress - qIPlus[o][N][i]));
      state.plus[V][i] += weight * (qIPlus[o][V][i] + invZs * (traction1 - qIPlus[o][T1][i]));
      state.plus[W][i] += weight * (qIPlus[o][W][i] + invZs * (traction2 - qIPlus[o][T2][i]));
    }
  } else {
    // poroelastic kernel (for CPU+GPU)
    // TODO: generalize and unify with the above (probably using either templates or Yateto)
    // (the v1.1.0-1.3.1 Yateto+selector matrix based kernel was removed since GPU support was
    // missing)

    using namespace dr::misc::quantity_indices;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
         index += NumPointsRange::Step) {
      auto i{startIndex + index};

      const auto normalStress = tractionResults.normalStress[i];
      const auto traction1 = tractionResults.traction1[i];
      const auto traction2 = tractionResults.traction2[i];

      const auto handleSide = [&](auto& imposedState,
                                  const auto& qI,
                                  const auto& mZ,
                                  [[maybe_unused]] const auto& porePressure,
                                  Real<Cfg> sign) {
        constexpr std::uint32_t Count =
            model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic ? 4 : 3;

        imposedState[N][i] += weight * normalStress;
        imposedState[T1][i] += weight * traction1;
        imposedState[T2][i] += weight * traction2;

        Real<Cfg> diff[Count]{};
        diff[0] = (normalStress - qI[o][N][i]) * sign;
        diff[1] = (traction1 - qI[o][T1][i]) * sign;
        diff[2] = (traction2 - qI[o][T2][i]) * sign;

        if constexpr (HasPoreFluid<Cfg>) {
          imposedState[FP][i] += weight * porePressure[i];
          diff[3] = (porePressure[i] - qI[o][FP][i]) * sign;
        }

        const auto handleEntry = [&](auto linear, auto qindex) {
          Real<Cfg> acc = 0;
#pragma unroll
          for (std::uint32_t k = 0; k < Count; ++k) {
            acc += mZ[Count * k + linear] * diff[k];
          }
          imposedState[qindex][i] += weight * (qI[o][qindex][i] + acc);
        };

        handleEntry(0, U);
        handleEntry(1, V);
        handleEntry(2, W);
        if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic) {
          handleEntry(3, FU);
        }
      };

      if constexpr (HasPoreFluid<Cfg>) {
        const auto& pressures = faultStresses.sidePressures;
        handleSide(state.minus, qIMinus, impedanceMatrices.impedanceNeig, pressures.minus, -1);
        handleSide(state.plus, qIPlus, impedanceMatrices.impedance, pressures.plus, 1);
      } else {
        handleSide(state.minus, qIMinus, impedanceMatrices.impedanceNeig, nullptr, -1);
        handleSide(state.plus, qIPlus, impedanceMatrices.impedance, nullptr, 1);
      }
    }
  }
}

/**
 * Writes the states summed up over a step to the storage.
 *
 * @param[in] state the sums over the time points
 * @param[out] imposedStatePlus the state to impose on the plus side
 * @param[out] imposedStateMinus the state to impose on the minus side
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    finalizeImposedState(const ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
                         Real<Cfg> imposedStatePlus[tensor::QInterpolated<Cfg>::size()],
                         Real<Cfg> imposedStateMinus[tensor::QInterpolated<Cfg>::size()],
                         uint32_t startIndex = 0) {

  using NumPointsRange = NumPoints<Cfg, Type>::Range;

  using ImposedStateShapeT = Real<Cfg>(*__restrict)[misc::NumPaddedPoints<Cfg>];
  auto* __restrict imposedStateP = reinterpret_cast<ImposedStateShapeT>(imposedStatePlus);
  auto* __restrict imposedStateM = reinterpret_cast<ImposedStateShapeT>(imposedStateMinus);

  for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
       index += NumPointsRange::Step) {
    const auto i{startIndex + index};
#pragma unroll
    for (std::uint32_t q = 0; q < dr::misc::NumQuantities<Cfg>; ++q) {
      imposedStateM[q][i] = state.minus[q][i];
      imposedStateP[q][i] = state.plus[q][i];
    }
  }
}

/**
 * The initial stress in effect at the given time, in the layout of the fault stresses it is added
 * to: every stress source of the face at the fraction of it that has been applied so far.
 *
 * The initial state is the source without a rise time, so it enters the sum like any other and
 * needs no case of its own.
 *
 * @param[out] initialStress the sum of the sources at the points of the range
 * @param[in] stressSourceInFaultCS the stress of every source of this face, per point
 * @param[in] stressSourcePressure the pore pressure of every source of this face, per point
 * @param[in] stressSourceOnset the onset of every source of this face, per point
 * @param[in] stressSourceRiseTime the rise time of every source of this face, per point
 * @param[in] sourceCount the number of sources of a face
 * @param[in] fullUpdateTime the given time
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void computeInitialStress(
    FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict initialStress,
    const Real<Cfg> (*__restrict stressSourceInFaultCS)[6][misc::NumPaddedPoints<Cfg>],
    const Real<Cfg> (*__restrict stressSourcePressure)[misc::NumPaddedPoints<Cfg>],
    const Real<Cfg> (*__restrict stressSourceOnset)[misc::NumPaddedPoints<Cfg>],
    const Real<Cfg> (*__restrict stressSourceRiseTime)[misc::NumPaddedPoints<Cfg>],
    std::uint32_t sourceCount,
    Real<Cfg> fullUpdateTime,
    uint32_t startIndex = 0) {
  using Range = NumPoints<Cfg, Type>::Range;

  // the components of the stress tensor which take part in the fault-normal Riemann problem
  constexpr std::size_t NormalIndex = 0;
  constexpr std::size_t Traction1Index = 3;
  constexpr std::size_t Traction2Index = 5;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    initialStress.normalStress[i] = static_cast<Real<Cfg>>(0.0);
    initialStress.traction1[i] = static_cast<Real<Cfg>>(0.0);
    initialStress.traction2[i] = static_cast<Real<Cfg>>(0.0);
    initialStress.fluidPressure[i] = static_cast<Real<Cfg>>(0.0);
  }

  for (std::uint32_t source = 0; source < sourceCount; ++source) {
#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i{startIndex + index};
      const auto fraction = stressSourceFraction<Real<Cfg>>(
          fullUpdateTime, stressSourceRiseTime[source][i], stressSourceOnset[source][i]);
      initialStress.normalStress[i] += stressSourceInFaultCS[source][NormalIndex][i] * fraction;
      initialStress.traction1[i] += stressSourceInFaultCS[source][Traction1Index][i] * fraction;
      initialStress.traction2[i] += stressSourceInFaultCS[source][Traction2Index][i] * fraction;
      initialStress.fluidPressure[i] += stressSourcePressure[source][i] * fraction;
    }
  }
}

/**
 * Takes the drag of the roughness (see drag::RoughnessDrag) off the shear stress of the sources:
 * the friction has the rest to hold or to slip against. The drag is that of the slip which the
 * sub-steps before leave.
 *
 * @param[in,out] initialStress the sum of the sources at the points of the range
 * @param[in] stiffness how much the drag grows per slip, per point of the face
 * @param[in] limit the largest drag, per point of the face
 * @param[in] slip1 the slip along the first tangent of the face, per point
 * @param[in] slip2 the slip along the second tangent of the face, per point
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    dragSlip(FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict initialStress,
             const Real<Cfg> (&__restrict stiffness)[misc::NumPaddedPoints<Cfg>],
             const Real<Cfg> (&__restrict limit)[misc::NumPaddedPoints<Cfg>],
             const Real<Cfg> (&__restrict slip1)[misc::NumPaddedPoints<Cfg>],
             const Real<Cfg> (&__restrict slip2)[misc::NumPaddedPoints<Cfg>],
             uint32_t startIndex = 0) {
  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    const drag::RoughnessDrag<Real<Cfg>> roughness{.stiffness = stiffness[i], .limit = limit[i]};
    const auto dragPerSlip = roughness.perSlip(misc::magnitude(slip1[i], slip2[i]));
    initialStress.traction1[i] -= dragPerSlip * slip1[i];
    initialStress.traction2[i] -= dragPerSlip * slip2[i];
  }
}

/**
 * The times of a sub-step of the friction solve: the interval its time weight integrates over,
 * and the time points of the previous and of the current evaluation of the friction law.
 */
template <typename Cfg>
struct SubStepTimes {
  Real<Cfg> start{};
  Real<Cfg> end{};
  Real<Cfg> previousPoint{};
  Real<Cfg> point{};
};

/**
 * The times of the sub-step timeIndex of the step from fullUpdateTime on.
 *
 * The time points of a step lie symmetric in it, so the last one of the previous step lies as far
 * before fullUpdateTime as the first one after it. That is exact between two steps of equal
 * length, and off by the difference of their first time points after a step that a
 * synchronization point has shortened. The time is taken from the step alone: which of the two
 * actors of a cluster computes the friction of its interior faces changes from step to step, so a
 * friction solver does not see every step of the faces it computes, and a restart has nothing to
 * start from either. The first evaluation of a simulation has no previous one; it gets the start
 * of the simulation as both time points.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline SubStepTimes<Cfg> subStepTimes(
    Real<Cfg> fullUpdateTime, const Real<Cfg> deltaT[misc::TimeSteps<Cfg>], uint32_t timeIndex) {
  SubStepTimes<Cfg> times{};
  times.start = fullUpdateTime;
  for (uint32_t i = 0; i < timeIndex; ++i) {
    times.start += deltaT[i];
  }
  times.end = times.start + deltaT[timeIndex];
  // the last interval reaches to the end of the step, past its time point by the first deltaT
  times.point = timeIndex + 1 < misc::TimeSteps<Cfg> ? times.end : times.end - deltaT[0];
  times.previousPoint = timeIndex > 0 ? times.start : fullUpdateTime - deltaT[0];
  if (fullUpdateTime == static_cast<Real<Cfg>>(0.0) && timeIndex == 0) {
    times.previousPoint = fullUpdateTime;
    times.point = fullUpdateTime;
  }
  return times;
}

/**
 * The time points the slip rates of the previous and the current evaluation belong to: those of
 * the friction solve, or the ends of the sub-step interval for a law that evaluates a prescribed
 * slip rate there. The first evaluation of a simulation keeps its time points, both its start.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline SubStepTimes<Cfg> slipRateTimes(const SubStepTimes<Cfg>& times,
                                                          bool atIntervalEnds) {
  SubStepTimes<Cfg> rateTimes = times;
  if (atIntervalEnds && times.previousPoint != times.point) {
    rateTimes.previousPoint = times.start;
    rateTimes.point = times.end;
  }
  return rateTimes;
}

/**
 * The time at which a quantity crosses a threshold between two consecutive evaluations, taken
 * linearly between the times of the two.
 *
 * Taking the time of an evaluation instead puts the event on the grid of the time points of the
 * friction solve, and a rounding error that moves the crossing past one of them moves the event by
 * a whole sub-step; the rupture velocity, which differentiates the rupture time across a face,
 * turns such a jump at a single point into an offset of the whole face. Interpolated, the time
 * moves with the crossing.
 *
 * The fraction (threshold - previous) / (current - previous) lies in (0, 1] exactly when the
 * threshold lies between the two values, past the previous one; a previous value on the threshold
 * or on the side of the current one already, whichever way the value moves, gives the previous
 * time, as does an unchanged one.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg> crossingTime(Real<Cfg> previousValue,
                                                 Real<Cfg> currentValue,
                                                 Real<Cfg> threshold,
                                                 Real<Cfg> previousTime,
                                                 Real<Cfg> currentTime) {
  using RealT = Real<Cfg>;
  const RealT difference = currentValue - previousValue;
  const RealT fraction = difference != static_cast<RealT>(0.0)
                             ? (threshold - previousValue) / difference
                             : static_cast<RealT>(0.0);
  const bool between = fraction > static_cast<RealT>(0.0) && fraction <= static_cast<RealT>(1.0);
  return between ? previousTime + fraction * (currentTime - previousTime) : previousTime;
}

/// How far the forced rupture has broken a point of the fault at the time `time`: not at all until
/// `onset`, and completely from the rise time `riseTime` after it on.
template <typename RealT>
[[nodiscard]] SEISSOL_HOSTDEVICE inline RealT
    forcedRupture(RealT time, RealT onset, RealT riseTime) {
  if (riseTime == 0) {
    return static_cast<RealT>(time >= onset);
  }
  return misc::clamp((time - onset) / riseTime, static_cast<RealT>(0.0), static_cast<RealT>(1.0));
}

/**
 * Sets the rupture time of the points whose slip rate exceeds 0.001 m/s for the first time.
 *
 * The time is the one at which the slip rate crosses the threshold, interpolated between the time
 * points of the previous and the current evaluation (see crossingTime). The caller passes the
 * start of the simulation as both for the first evaluation of a simulation: a point that slips
 * from the start on then ruptures at 0, which the rupture velocity takes as not ruptured yet, as
 * it does for a nucleation patch.
 *
 * @param[in,out] ruptureTimePending whether a point has not ruptured yet
 * @param[in,out] ruptureTime the rupture times, left as they are where a point does not rupture now
 * @param[in] previousSlipRateMagnitude the slip rate of the previous evaluation, indexed from the
 * first point of the range on (unlike the others, whose index is that of the point in the face)
 * @param[in] slipRateMagnitude the slip rate of the current evaluation, indexed likewise
 * @param[in] previousTime the time point of the previous evaluation
 * @param[in] currentTime the time point of the current evaluation
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    saveRuptureFrontOutput(bool ruptureTimePending[misc::NumPaddedPoints<Cfg>],
                           Real<Cfg> ruptureTime[misc::NumPaddedPoints<Cfg>],
                           const Real<Cfg>* previousSlipRateMagnitude,
                           const Real<Cfg>* slipRateMagnitude,
                           Real<Cfg> previousTime,
                           Real<Cfg> currentTime,
                           uint32_t startIndex = 0) {

  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto pointIndex{startIndex + index};
    constexpr Real<Cfg> RuptureFrontThreshold = 0.001;
    if (ruptureTimePending[pointIndex] && slipRateMagnitude[index] > RuptureFrontThreshold) {
      ruptureTime[pointIndex] = crossingTime<Cfg>(previousSlipRateMagnitude[index],
                                                  slipRateMagnitude[index],
                                                  RuptureFrontThreshold,
                                                  previousTime,
                                                  currentTime);
      ruptureTimePending[pointIndex] = false;
    }
  }
}

/// Raises the largest slip rate so far, `peakSlipRate`, where the current one exceeds it.
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    savePeakSlipRateOutput(const Real<Cfg> slipRateMagnitude[misc::NumPaddedPoints<Cfg>],
                           Real<Cfg> peakSlipRate[misc::NumPaddedPoints<Cfg>],
                           uint32_t startIndex = 0) {

  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto pointIndex{startIndex + index};
    peakSlipRate[pointIndex] = std::max(peakSlipRate[pointIndex], slipRateMagnitude[pointIndex]);
  }
}
/**
 * Adds the slip of a point in time of the time step to the accumulated slip of the energy output:
 * the slip rate magnitude that the friction law computed for it, times its time weight. Where the
 * energy output takes the slip from the jump of the velocities across the fault instead, see
 * computeFrictionEnergy.
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    accumulateSlipForEnergy(DREnergyOutput<Cfg>& __restrict energyData,
                            const Real<Cfg> slipRateMagnitude[misc::NumPaddedPoints<Cfg>],
                            Real<Cfg> timeWeight,
                            uint32_t startIndex = 0) {

  using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto pointIndex{startIndex + index};
    energyData.accumulatedSlip[pointIndex] += timeWeight * slipRateMagnitude[pointIndex];
  }
}

/**
 * Updates the time since the slip rate fell below the threshold of the abort criteria: it grows by
 * `dt` while the slip rate is below, is zero while it is not, and infinite before the rupture. The
 * index of the slip rate `slipRateMagnitude` counts from the first point of the range on.
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    updateTimeSinceSlipRateBelowThreshold(const Real<Cfg>* slipRateMagnitude,
                                          const bool ruptureTimePending[misc::NumPaddedPoints<Cfg>],
                                          DREnergyOutput<Cfg>& __restrict energyData,
                                          const Real<Cfg> dt,
                                          const Real<Cfg> slipRateThreshold,
                                          uint32_t startIndex = 0) {

  using Range = NumPoints<Cfg, Type>::Range;
  auto* timeSinceSlipRateBelowThreshold = energyData.timeSinceSlipRateBelowThreshold;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto pointIndex{startIndex + index};
    if (not ruptureTimePending[pointIndex]) {
      if (slipRateMagnitude[index] < slipRateThreshold) {
        timeSinceSlipRateBelowThreshold[pointIndex] += dt;
      } else {
        timeSinceSlipRateBelowThreshold[pointIndex] = 0;
      }
    } else {
      timeSinceSlipRateBelowThreshold[pointIndex] = std::numeric_limits<Real<Cfg>>::infinity();
    }
  }
}

/// Adds what a whole time step contributes to the energies, from the unknowns of both sides: the
/// slip, as the jump of the velocities across the fault, the work of the friction, and, with
/// `energiesFromAcrossFaultVelocities`, the accumulated slip, which accumulateSlipForEnergy() adds
/// otherwise.
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void computeFrictionEnergy(
    DREnergyOutput<Cfg>& __restrict energyData,
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const ImpedancesAndEta<Cfg>& __restrict impAndEta,
    const Real<Cfg> timeWeights[misc::TimeSteps<Cfg>],
    const Real<Cfg> spaceWeights[seissol::kernels::NumSpaceQuadraturePoints<Cfg>],
    const DRGodunovData<Cfg>& __restrict godunovData,
    const bool energiesFromAcrossFaultVelocities,
    size_t startIndex = 0) {

  auto* slip = reinterpret_cast<Real<Cfg>(*)[misc::NumPaddedPoints<Cfg>]>(energyData.slip);
  auto* accumulatedSlip = energyData.accumulatedSlip;
  auto* frictionalEnergy = energyData.frictionalEnergy;
  const Real<Cfg> doubledSurfaceAreaN = -static_cast<Real<Cfg>>(godunovData.doubledSurfaceArea);

  using QInterpolatedShapeT =
      const Real<Cfg>(*)[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  using namespace dr::misc::quantity_indices;

  Real<Cfg> bPlus11{};
  Real<Cfg> bPlus12{};
  Real<Cfg> bPlus21{};
  Real<Cfg> bPlus22{};
  Real<Cfg> bMinus11{};
  Real<Cfg> bMinus12{};
  Real<Cfg> bMinus21{};
  Real<Cfg> bMinus22{};
  // the fault-normal column: with an anisotropic impedance the normal traction contributes to the
  // interpolated *shear* traction as well
  Real<Cfg> bPlus10{};
  Real<Cfg> bPlus20{};
  Real<Cfg> bMinus10{};
  Real<Cfg> bMinus20{};

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    constexpr auto Rows = 3;
    bPlus10 = godunovData.tractionPlusMatrix[Rows * 1 + 0];
    bPlus11 = godunovData.tractionPlusMatrix[Rows * 1 + 1];
    bPlus12 = godunovData.tractionPlusMatrix[Rows * 1 + 2];
    bPlus20 = godunovData.tractionPlusMatrix[Rows * 2 + 0];
    bPlus21 = godunovData.tractionPlusMatrix[Rows * 2 + 1];
    bPlus22 = godunovData.tractionPlusMatrix[Rows * 2 + 2];
    bMinus10 = godunovData.tractionMinusMatrix[Rows * 1 + 0];
    bMinus11 = godunovData.tractionMinusMatrix[Rows * 1 + 1];
    bMinus12 = godunovData.tractionMinusMatrix[Rows * 1 + 2];
    bMinus20 = godunovData.tractionMinusMatrix[Rows * 2 + 0];
    bMinus21 = godunovData.tractionMinusMatrix[Rows * 2 + 1];
    bMinus22 = godunovData.tractionMinusMatrix[Rows * 2 + 2];
  } else {
    bPlus10 = 0;
    bPlus11 = impAndEta.etaS * impAndEta.invZs;
    bPlus12 = 0;
    bPlus20 = 0;
    bPlus21 = 0;
    bPlus22 = impAndEta.etaS * impAndEta.invZs;
    bMinus10 = 0;
    bMinus11 = impAndEta.etaS * impAndEta.invZsNeig;
    bMinus12 = 0;
    bMinus20 = 0;
    bMinus21 = 0;
    bMinus22 = impAndEta.etaS * impAndEta.invZsNeig;
  }

  using Range = NumPoints<Cfg, Type>::Range;
  double localAccumulatedSlip[Range::Size]{};
  double localFrictionalEnergy[Range::Size]{};
  Real<Cfg> localSlip[3][Range::Size]{};

  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    localAccumulatedSlip[index] = accumulatedSlip[i];
    localFrictionalEnergy[index] = frictionalEnergy[i];
#pragma unroll
    for (uint32_t d = 0; d < 3; ++d) {
      localSlip[d][index] = slip[d][i];
    }
  }

  for (size_t o = 0; o < misc::TimeSteps<Cfg>; ++o) {
    const auto timeWeight = timeWeights[o];

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (size_t index = Range::Start; index < Range::End; index += Range::Step) {

      const size_t i{startIndex + index}; // startIndex is always 0 for CPU

      const Real<Cfg> interpolatedSlipRate1 = qIMinus[o][U][i] - qIPlus[o][U][i];
      const Real<Cfg> interpolatedSlipRate2 = qIMinus[o][V][i] - qIPlus[o][V][i];
      const Real<Cfg> interpolatedSlipRate3 = qIMinus[o][W][i] - qIPlus[o][W][i];

      // otherwise, the slip rate magnitude of the friction law (computed from slipRate1 and
      // slipRate2) at each point in time, which accumulateSlipForEnergy adds while the friction
      // law steps through them, instead of the magnitude of the differences in velocities
      // calculated above. The moment magnitude based on the latter is typically non zero at the
      // end of the earthquake (probably because it incorporates the velocity discontinuities
      // inherent of DG methods, including the contributions of fault normal velocity
      // discontinuity)
      if (energiesFromAcrossFaultVelocities) {
        const Real<Cfg> interpolatedSlipRateMagnitude =
            misc::magnitude(interpolatedSlipRate1, interpolatedSlipRate2, interpolatedSlipRate3);

        localAccumulatedSlip[index] += timeWeight * interpolatedSlipRateMagnitude;
      }

      localSlip[0][index] += timeWeight * interpolatedSlipRate1;
      localSlip[1][index] += timeWeight * interpolatedSlipRate2;
      localSlip[2][index] += timeWeight * interpolatedSlipRate3;

      const auto qIPlusN = qIPlus[o][N][i];
      const auto qIPlusT1 = qIPlus[o][T1][i];
      const auto qIPlusT2 = qIPlus[o][T2][i];
      const auto qIMinusN = qIMinus[o][N][i];
      const auto qIMinusT1 = qIMinus[o][T1][i];
      const auto qIMinusT2 = qIMinus[o][T2][i];

      // tau* = b+ tau+ + b- tau-, i.e. b+ pairs with the *plus* side -- matching the
      // computeTractionInterpolated kernel in EnergyOutput, which contracts tractionPlusMatrix
      // with QInterpolatedPlus. Only relevant for a bimaterial interface, where b+ != b-.
      const Real<Cfg> interpolatedTraction12 = bPlus10 * qIPlusN + bPlus11 * qIPlusT1 +
                                               bPlus12 * qIPlusT2 + bMinus10 * qIMinusN +
                                               bMinus11 * qIMinusT1 + bMinus12 * qIMinusT2;
      const Real<Cfg> interpolatedTraction13 = bPlus20 * qIPlusN + bPlus21 * qIPlusT1 +
                                               bPlus22 * qIPlusT2 + bMinus20 * qIMinusN +
                                               bMinus21 * qIMinusT1 + bMinus22 * qIMinusT2;

      const auto spaceWeight = spaceWeights[i / Cfg::NumSimulations];
      const auto weight = timeWeight * spaceWeight * doubledSurfaceAreaN;
      localFrictionalEnergy[index] += weight * (interpolatedTraction12 * interpolatedSlipRate2 +
                                                interpolatedTraction13 * interpolatedSlipRate3);
    }
  }

  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    accumulatedSlip[i] = localAccumulatedSlip[index];
    frictionalEnergy[i] = localFrictionalEnergy[index];
#pragma unroll
    for (uint32_t d = 0; d < 3; ++d) {
      slip[d][i] = localSlip[d][index];
    }
  }
}

/// Adds what a whole time step contributes to the work of the normal stress on the opening of the
/// fault, from the unknowns of both sides as computeFrictionEnergy takes them for the friction.
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void computeOpeningEnergy(
    double openingEnergy[misc::NumPaddedPoints<Cfg>],
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const ImpedancesAndEta<Cfg>& __restrict impAndEta,
    const Real<Cfg> timeWeights[misc::TimeSteps<Cfg>],
    const Real<Cfg> spaceWeights[seissol::kernels::NumSpaceQuadraturePoints<Cfg>],
    const DRGodunovData<Cfg>& __restrict godunovData,
    size_t startIndex = 0) {
  using QInterpolatedShapeT =
      const Real<Cfg>(*)[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  using namespace dr::misc::quantity_indices;

  // the normal traction of the waves from the tractions of both sides; those along the fault
  // contribute only with an anisotropic impedance
  constexpr std::uint32_t Count = 3;
  Real<Cfg> bPlus[Count]{};
  Real<Cfg> bMinus[Count]{};
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
#pragma unroll
    for (std::uint32_t d = 0; d < Count; ++d) {
      bPlus[d] = godunovData.tractionPlusMatrix[d];
      bMinus[d] = godunovData.tractionMinusMatrix[d];
    }
  } else {
    bPlus[0] = impAndEta.etaP * impAndEta.invZp;
    bMinus[0] = impAndEta.etaP * impAndEta.invZpNeig;
  }

  using Range = NumPoints<Cfg, Type>::Range;
  for (size_t o = 0; o < misc::TimeSteps<Cfg>; ++o) {
    const Real<Cfg> weight =
        -static_cast<Real<Cfg>>(godunovData.doubledSurfaceArea) * timeWeights[o];
#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (size_t index = Range::Start; index < Range::End; index += Range::Step) {
      const size_t i{startIndex + index};
      const Real<Cfg> normalStress = bPlus[0] * qIPlus[o][N][i] + bPlus[1] * qIPlus[o][T1][i] +
                                     bPlus[2] * qIPlus[o][T2][i] + bMinus[0] * qIMinus[o][N][i] +
                                     bMinus[1] * qIMinus[o][T1][i] + bMinus[2] * qIMinus[o][T2][i];
      const Real<Cfg> openingRate = qIMinus[o][U][i] - qIPlus[o][U][i];
      openingEnergy[i] +=
          weight * spaceWeights[i / Cfg::NumSimulations] * (normalStress * openingRate);
    }
  }
}

/**
  Anisotropy projection handling.
  Has no effect for isotropy.

  Returns the impedance n^T * eta * n along the unit shear direction n = (t1, t2) / tmag.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEta(const ImpedancesAndEta<Cfg>& impAndEta,
               [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
               [[maybe_unused]] Real<Cfg> t1,
               [[maybe_unused]] Real<Cfg> t2,
               [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the anisotropic block is always 3x3 (no fluid pressure component)
    constexpr std::uint32_t Count = 3;

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    return impedanceMatrices.eta[Count * 1 + 1] * n1 * n1 +
           impedanceMatrices.eta[Count * 1 + 2] * n1 * n2 +
           impedanceMatrices.eta[Count * 2 + 1] * n2 * n1 +
           impedanceMatrices.eta[Count * 2 + 2] * n2 * n2;
  } else {
    return impAndEta.etaS;
  }
}

/// The reciprocal of projectEta, which the storage has for isotropy.
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectInvEta(const ImpedancesAndEta<Cfg>& impAndEta,
                  [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                  [[maybe_unused]] Real<Cfg> t1,
                  [[maybe_unused]] Real<Cfg> t2,
                  [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    return static_cast<Real<Cfg>>(1.0) /
           projectEta<Cfg>(impAndEta, impedanceMatrices, t1, t2, tmag);
  } else {
    return impAndEta.invEtaS;
  }
}

/**
  Anisotropy normal/shear coupling handling.
  Has no effect for isotropy.

  Returns the coefficient

    c = (eta * n)_n = eta_ns * n1 + eta_nd * n2

  for the unit shear direction n = (t1, t2) / tmag. With it, the fault-normal stress after the
  friction solve is

    sigma(V) = sigma_stick - V * c,

  i.e. shear slip changes the normal stress whenever eta is not block diagonal in the fault-normal
  direction. c is identically zero for every isotropic material, so the whole correction disappears
  there.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                     [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                     [[maybe_unused]] Real<Cfg> t1,
                     [[maybe_unused]] Real<Cfg> t2,
                     [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the anisotropic block is always 3x3 (no fluid pressure component)
    constexpr std::uint32_t Count = 3;

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    // eta is a dense, column-major tensor: eta[col * Count + row]
    return impedanceMatrices.eta[Count * 1 + 0] * n1 + impedanceMatrices.eta[Count * 2 + 0] * n2;
  } else {
    return static_cast<Real<Cfg>>(0.0);
  }
}

/**
  Anisotropy direction handling.
  Has no effect for isotropy.

  Returns a 2-element vector
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline std::pair<Real<Cfg>, Real<Cfg>>
    matmulEta(const ImpedancesAndEta<Cfg>& impAndEta,
              [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
              Real<Cfg> v1,
              Real<Cfg> v2) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the anisotropic block is always 3x3 (no fluid pressure component)
    constexpr std::uint32_t Count = 3;

    // eta is a dense, column-major tensor: eta[col * Count + row]
    const Real<Cfg> w1 =
        impedanceMatrices.eta[Count * 1 + 1] * v1 + impedanceMatrices.eta[Count * 2 + 1] * v2;

    const Real<Cfg> w2 =
        impedanceMatrices.eta[Count * 1 + 2] * v1 + impedanceMatrices.eta[Count * 2 + 2] * v2;

    return {w1, w2};
  } else {
    return {impAndEta.etaS * v1, impAndEta.etaS * v2};
  }
}

/**
  Anisotropy normal/shear coupling, for a known slip rate vector.
  Has no effect for isotropy.

  Returns the fault-normal component of eta * (0, v1, v2), i.e.

    (eta * v)_n = eta_ns * v1 + eta_nd * v2,

  so that the fault-normal traction after the solve is sigma = sigma_stick - (eta * v)_n. This is
  the counterpart of projectEtaNormal for the case where the slip rate vector -- and not just its
  direction -- is known.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    matmulEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                    [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                    [[maybe_unused]] Real<Cfg> v1,
                    [[maybe_unused]] Real<Cfg> v2) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the anisotropic block is always 3x3 (no fluid pressure component)
    constexpr std::uint32_t Count = 3;

    // eta is a dense, column-major tensor: eta[col * Count + row]
    return impedanceMatrices.eta[Count * 1 + 0] * v1 + impedanceMatrices.eta[Count * 2 + 0] * v2;
  } else {
    return static_cast<Real<Cfg>>(0.0);
  }
}

/**
  Anisotropy: updates the slip direction.
  Has no effect for isotropy.

  With a non-isotropic shear impedance block, the slip rate and the trial traction are no longer
  collinear. The exact condition is

    tau0 = (S * I + V * eta_ss) n ,   |n| = 1

  hence n = normalize((S * I + V * eta_ss)^-1 tau0). The 2x2 inverse is written out through the
  adjugate; its determinant cancels when normalising, so it is never formed and there is no
  singularity unless S and V both vanish. For eta_ss = eta * I this returns tau0 / |tau0| exactly,
  i.e. the isotropic case is untouched.

  Sweeping n -> V -> n twice reaches machine precision; a single sweep already brings the relative
  error of |V| from ~1e-4 down to ~1e-8.

  `strength` is the fault strength S belonging to the current slip rate magnitude V, `slipRate`. It
  can always be recovered as S = n^T tau0 - V * eta_proj, without evaluating the friction law again.
  `t1`, `t2` and `tmag` are the trial (stick) shear traction tau0 and its magnitude.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline std::pair<Real<Cfg>, Real<Cfg>>
    updateSlipDirection([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                        [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                        [[maybe_unused]] Real<Cfg> strength,
                        [[maybe_unused]] Real<Cfg> slipRate,
                        Real<Cfg> t1,
                        Real<Cfg> t2,
                        Real<Cfg> tmag) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the anisotropic block is always 3x3 (no fluid pressure component)
    constexpr std::uint32_t Count = 3;

    // the very same 2x2 block, in the same convention, that matmulEta and projectEta use
    const Real<Cfg> e11 = impedanceMatrices.eta[Count * 1 + 1];
    const Real<Cfg> e12 = impedanceMatrices.eta[Count * 1 + 2];
    const Real<Cfg> e21 = impedanceMatrices.eta[Count * 2 + 1];
    const Real<Cfg> e22 = impedanceMatrices.eta[Count * 2 + 2];

    // adjugate of (S * I + V * eta_ss), applied to tau0
    const Real<Cfg> u1 = (strength + slipRate * e22) * t1 - slipRate * e12 * t2;
    const Real<Cfg> u2 = -slipRate * e21 * t1 + (strength + slipRate * e11) * t2;

    const Real<Cfg> inv = misc::inverseMagnitude(misc::magnitude(u1, u2));
    if (inv > 0) {
      return {u1 * inv, u2 * inv};
    }
  }

  const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
  const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);
  return {n1, n2};
}

/**
 * Slip rate magnitude and slip direction, and what comes with them.
 */
template <typename Cfg>
struct SlipRateSolution {
  Real<Cfg> slipRate{};
  Real<Cfg> direction1{};
  Real<Cfg> direction2{};
  /// the trial traction along the converged slip direction; where the fault slips, the strength,
  /// the traction eta V of the radiated waves and that of the damping, if there is one, add up to
  /// it
  Real<Cfg> projectedTraction{};
  /// the radiation damping along the slip, together with the strengthening by the normal traction:
  /// eta + slope * (eta n)_n
  Real<Cfg> etaEff{};
  /// the strength at the slip rate
  Real<Cfg> strength{};
};

/**
 * Solves
 *
 *   tau0 = ((S(V) + D(V)) I + V eta_ss) n ,   |n| = 1
 *
 * for the slip rate V and the slip direction n, where S is the strength `strength` of the fault
 * (FaultStrength or PressurizedStrength) and D the traction of the nonlinear radiation damping
 * `damping` (nrd::Damping, or nrd::NoDamping for none). With an anisotropic impedance the slip is
 * not parallel to the trial traction, and the strength follows the fault-normal traction, which in
 * turn follows the slip rate. Sweeping n -> V -> n twice resolves both: the scalar equation for V
 * that is left for a given direction is solved to rounding, in closed form without damping, so only
 * the direction has to be iterated, and the first sweep alone reproduces the isotropic formula.
 *
 * Every projection is a no-op for an isotropic impedance, where n is the direction of tau0 and the
 * result without damping and pressurization reduces to V = (|tau0| - S) / eta.
 *
 * The solution goes out through a reference, not as the return value: where NVHPC (24.9 and 26.9
 * alike) does not inline this function into the `omp simd` loop of the CPU friction law, it
 * compiles a call that returns a struct with default member initializers in memory as if the call
 * never wrote the struct -- it drops the call, and what the loop computes from the struct comes out
 * as zero or NaN.
 */
template <typename Cfg, typename StrengthT, typename DampingT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE void
    solveSlipRate(const ImpedancesAndEta<Cfg>& impAndEta,
                  const ImpedanceMatrices<Cfg>& impedanceMatrices,
                  Real<Cfg> traction1,
                  Real<Cfg> traction2,
                  Real<Cfg> tractionMagnitude,
                  const StrengthT& strength,
                  const DampingT& damping,
                  SlipRateSolution<Cfg>& solution) {
  const Real<Cfg> invAbsolute = misc::inverseMagnitude(tractionMagnitude);
  // Only an anisotropic material changes them below, which the check does not see in the others.
  // NOLINTBEGIN(misc-const-correctness)
  Real<Cfg> n1 = traction1 * invAbsolute;
  Real<Cfg> n2 = traction2 * invAbsolute;
  Real<Cfg> projectedTraction = tractionMagnitude;
  Real<Cfg> eta = projectEta(impAndEta, impedanceMatrices, traction1, traction2, tractionMagnitude);
  Real<Cfg> etaNormal =
      projectEtaNormal(impAndEta, impedanceMatrices, traction1, traction2, tractionMagnitude);
  // NOLINTEND(misc-const-correctness)
  Real<Cfg> slipRate{};
  Real<Cfg> etaEff{};

  // the slip rate along (n1, n2)
  const auto solveAlongDirection = [&] {
    etaEff = eta + strength.slope * etaNormal;
    // a pathologically large coupling must never flip the sign of the divisor
    if (!(etaEff > 0)) {
      etaNormal = 0;
      etaEff = eta;
    }
    slipRate = strength.slipRate(damping, eta, etaNormal, projectedTraction);
  };
  solveAlongDirection();

  // The second sweep. It can only move the direction where the shear block of eta is not a multiple
  // of the identity, so the first one is the exact closed form for every other material. (Written
  // as a loop, the sweeps would keep GCC from vectorizing the loop over the points around them.)
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the strength and the traction of the damping, which act along the slip alike
    const Real<Cfg> localStrength = projectedTraction - slipRate * eta;
    const auto [d1, d2] = updateSlipDirection(impAndEta,
                                              impedanceMatrices,
                                              localStrength,
                                              slipRate,
                                              traction1,
                                              traction2,
                                              tractionMagnitude);
    n1 = d1;
    n2 = d2;
    projectedTraction = n1 * traction1 + n2 * traction2;
    eta = projectEta(impAndEta, impedanceMatrices, n1, n2, static_cast<Real<Cfg>>(1.0));
    etaNormal = projectEtaNormal(impAndEta, impedanceMatrices, n1, n2, static_cast<Real<Cfg>>(1.0));
    solveAlongDirection();
  }

  solution = {slipRate, n1, n2, projectedTraction, etaEff, strength.at(slipRate, etaNormal)};
}

} // namespace seissol::dr::friction_law::common

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_
