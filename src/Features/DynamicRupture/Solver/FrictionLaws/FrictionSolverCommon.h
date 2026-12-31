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
#include "Core/Common/MaterialType.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"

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

  // what either side reads, a block per time point (see misc::PointColumnBlocks)
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIPlus(
      qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIMinus(
      qInterpolatedMinus[0]);

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
                model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic) {
    using namespace dr::misc::quantity_indices;

    using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i{startLoopIndex + index};
      // read inside the loop, since a material varying along the face gives a different Riemann
      // problem at every point of it
      const auto etaP = impAndEta.etaP(i) * etaPDamp;
      const auto etaS = impAndEta.etaS(i);
      const auto invZp = impAndEta.invZp(i);
      const auto invZs = impAndEta.invZs(i);
      const auto invZpNeig = impAndEta.invZpNeig(i);
      const auto invZsNeig = impAndEta.invZsNeig(i);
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

      constexpr uint32_t Count = TractionCount<Cfg>;

      // Compute Theta from eq (4.53) in Carsten's thesis

      Real<Cfg> velDiff[Count]{};
      velDiff[0] = qIMinus[o][U][i] - qIPlus[o][U][i];
      velDiff[1] = qIMinus[o][V][i] - qIPlus[o][V][i];
      velDiff[2] = qIMinus[o][W][i] - qIPlus[o][W][i];

      Real<Cfg> strP[Count]{};
      Real<Cfg> strM[Count]{};
      const auto* __restrict impedance = impedanceMatrices.impedance.at(i);
      const auto* __restrict impedanceNeig = impedanceMatrices.impedanceNeig.at(i);
      const auto* __restrict eta = impedanceMatrices.eta.at(i);
      const auto rowCompute = [&](auto linear, auto qindex) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          strP[j] += impedance[linear * Count + j] * qIPlus[o][qindex][i];
          strM[j] += impedanceNeig[linear * Count + j] * qIMinus[o][qindex][i];
        }
      };
      rowCompute(0, N);
      rowCompute(1, T1);
      rowCompute(2, T2);

      if constexpr (PorousFault<Cfg>) {
        velDiff[3] = qIMinus[o][FU][i] - qIPlus[o][FU][i];
        rowCompute(3, FP);
      }

      Real<Cfg> res[Count]{};
#pragma unroll
      for (std::uint32_t k = 0; k < Count; ++k) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          res[j] += eta[k * Count + j] * (velDiff[k] + strP[k] + strM[k]);
        }
      }

      faultStresses.normalStress[i] = res[0] * etaPDamp;
      faultStresses.traction1[i] = res[1];
      faultStresses.traction2[i] = res[2];
      if constexpr (PorousFault<Cfg>) {
        faultStresses.fluidPressure[i] = res[3];
      }
    }
  }
}

/**
 * Seeds the post-solve tractions with the trial ("stick") state.
 *
 * This concerns the fault-normal stress and the pore pressure: for every impedance that is block
 * diagonal in the fault-normal direction versus the two tangential ones -- i.e. everything except
 * anisotropy -- a frictional interface with no opening leaves both at their trial values, so a
 * friction law without such a coupling never touches them. Seeding them here keeps those friction
 * laws free of boilerplate and makes postcomputeImposedStateFromNewStress read a single,
 * well-defined source.
 *
 * @param[in] faultStresses trial stresses from precomputeStressFromQInterpolated
 * @param[out] tractionResults the tractions, of which only these two are set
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
    if constexpr (PorousFault<Cfg>) {
      tractionResults.fluidPressure[i] = faultStresses.fluidPressure[i];
    }
  }
}

/**
 * Adds the states that the tractions after the friction solve impose on both sides at a time point
 * of the step, times the weight of that time point; see equation (4.60) of Carsten Uphoff's
 * dissertation.
 *
 * @param[in,out] state the sums over the time points
 * @param[in] faultStresses the trial stresses, whose pore pressure friction leaves as it is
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

  // what either side reads, a block per time point (see misc::PointColumnBlocks)
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIPlus(
      qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIMinus(
      qInterpolatedMinus[0]);

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
                model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic) {
    using namespace dr::misc::quantity_indices;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
         index += NumPointsRange::Step) {
      const auto i{startIndex + index};
      const auto invZs = impAndEta.invZs(i);
      const auto invZp = impAndEta.invZp(i);
      const auto invZsNeig = impAndEta.invZsNeig(i);
      const auto invZpNeig = impAndEta.invZpNeig(i);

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
      const auto fluidPressure = tractionResults.fluidPressure[i];

      const auto handleSide =
          [&](auto& imposedState, const auto& qI, const auto& mZ, Real<Cfg> sign) {
            constexpr std::uint32_t Count = TractionCount<Cfg>;

            imposedState[N][i] += weight * normalStress;
            imposedState[T1][i] += weight * traction1;
            imposedState[T2][i] += weight * traction2;

            Real<Cfg> diff[Count]{};
            diff[0] = (normalStress - qI[o][N][i]) * sign;
            diff[1] = (traction1 - qI[o][T1][i]) * sign;
            diff[2] = (traction2 - qI[o][T2][i]) * sign;

            if constexpr (PorousFault<Cfg>) {
              imposedState[FP][i] += weight * fluidPressure;
              diff[3] = (fluidPressure - qI[o][FP][i]) * sign;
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
            if constexpr (PorousFault<Cfg>) {
              handleEntry(3, FU);
            }
          };

      handleSide(state.minus, qIMinus, impedanceMatrices.impedanceNeig.at(i), -1);
      handleSide(state.plus, qIPlus, impedanceMatrices.impedance.at(i), 1);
    }
  }
}

/**
 * The interpolated quantities of the point of a device thread at a sub-step that the stresses and
 * the imposed state of an elastic or viscoelastic material read (precomputeStressFromPointValues,
 * postcomputeImposedStateFromPointValues): loaded once for both, and ahead of the sub-step that
 * needs them, instead of twice and only when needed -- the friction kernel of a small layer runs as
 * a chain of dependent instructions, in which every load waits for the memory.
 */
template <typename Cfg>
struct ElasticPointQuantities {
  Real<Cfg> uPlus{}, vPlus{}, wPlus{}, nPlus{}, t1Plus{}, t2Plus{};
  Real<Cfg> uMinus{}, vMinus{}, wMinus{}, nMinus{}, t1Minus{}, t2Minus{};

  /// adds those of a time point of the weight `weight`
  SEISSOL_HOSTDEVICE void add(const ElasticPointQuantities& other, Real<Cfg> weight) {
    uPlus += weight * other.uPlus;
    vPlus += weight * other.vPlus;
    wPlus += weight * other.wPlus;
    nPlus += weight * other.nPlus;
    t1Plus += weight * other.t1Plus;
    t2Plus += weight * other.t2Plus;
    uMinus += weight * other.uMinus;
    vMinus += weight * other.vMinus;
    wMinus += weight * other.wMinus;
    nMinus += weight * other.nMinus;
    t1Minus += weight * other.t1Minus;
    t2Minus += weight * other.t2Minus;
  }
};

/// the impedances of the point of a device thread, constant over a step (etaP damped)
template <typename Cfg>
struct ElasticPointImpedances {
  Real<Cfg> etaP{}, etaS{}, invZp{}, invZs{}, invZpNeig{}, invZsNeig{};
};

template <typename Cfg>
SEISSOL_HOSTDEVICE inline ElasticPointQuantities<Cfg> loadElasticPointQuantities(
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    uint32_t step,
    uint32_t i) {
  // the columns of the time point; the storage of a time point may be larger than its columns
  using ColumnsT = const Real<Cfg>(*__restrict)[misc::NumPaddedPoints<Cfg>];
  const auto* __restrict qIPlus = reinterpret_cast<ColumnsT>(qInterpolatedPlus[step]);
  const auto* __restrict qIMinus = reinterpret_cast<ColumnsT>(qInterpolatedMinus[step]);
  using namespace dr::misc::quantity_indices;
  ElasticPointQuantities<Cfg> q{};
  q.uPlus = qIPlus[U][i];
  q.vPlus = qIPlus[V][i];
  q.wPlus = qIPlus[W][i];
  q.nPlus = qIPlus[N][i];
  q.t1Plus = qIPlus[T1][i];
  q.t2Plus = qIPlus[T2][i];
  q.uMinus = qIMinus[U][i];
  q.vMinus = qIMinus[V][i];
  q.wMinus = qIMinus[W][i];
  q.nMinus = qIMinus[N][i];
  q.t1Minus = qIMinus[T1][i];
  q.t2Minus = qIMinus[T2][i];
  return q;
}

template <typename Cfg>
SEISSOL_HOSTDEVICE inline ElasticPointImpedances<Cfg> loadElasticPointImpedances(
    const ImpedancesAndEta<Cfg>& __restrict impAndEta, Real<Cfg> etaPDamp, uint32_t i) {
  ElasticPointImpedances<Cfg> z{};
  z.etaP = impAndEta.etaP(i) * etaPDamp;
  z.etaS = impAndEta.etaS(i);
  z.invZp = impAndEta.invZp(i);
  z.invZs = impAndEta.invZs(i);
  z.invZpNeig = impAndEta.invZpNeig(i);
  z.invZsNeig = impAndEta.invZsNeig(i);
  return z;
}

/// precomputeStressFromQInterpolated for an elastic or viscoelastic material, from loaded values
/// (the same arithmetic, so the same results)
template <typename Cfg, RangeType Type>
SEISSOL_HOSTDEVICE inline void precomputeStressFromPointValues(
    FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const ElasticPointImpedances<Cfg>& z,
    const ElasticPointQuantities<Cfg>& q,
    uint32_t i) {
  faultStresses.normalStress[i] =
      z.etaP * (q.uMinus - q.uPlus + q.nPlus * z.invZp + q.nMinus * z.invZpNeig);
  faultStresses.traction1[i] =
      z.etaS * (q.vMinus - q.vPlus + q.t1Plus * z.invZs + q.t1Minus * z.invZsNeig);
  faultStresses.traction2[i] =
      z.etaS * (q.wMinus - q.wPlus + q.t2Plus * z.invZs + q.t2Minus * z.invZsNeig);
}

/// postcomputeImposedStateFromNewStress for an elastic or viscoelastic material, from loaded
/// values: those of a time point of the weight `weight`, or all of them integrated over the step
/// (and the weight 1)
template <typename Cfg, RangeType Type>
SEISSOL_HOSTDEVICE inline void postcomputeImposedStateFromPointValues(
    ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
    const TractionResults<Cfg, RangeExecutor<Type>::Exec>& __restrict tractionResults,
    const ElasticPointImpedances<Cfg>& z,
    const ElasticPointQuantities<Cfg>& q,
    Real<Cfg> weight,
    uint32_t i) {
  using namespace dr::misc::quantity_indices;
  const auto normalStress = tractionResults.normalStress[i];
  const auto traction1 = tractionResults.traction1[i];
  const auto traction2 = tractionResults.traction2[i];

  state.minus[N][i] += weight * normalStress;
  state.minus[T1][i] += weight * traction1;
  state.minus[T2][i] += weight * traction2;
  state.minus[U][i] += weight * (q.uMinus - z.invZpNeig * (normalStress - q.nMinus));
  state.minus[V][i] += weight * (q.vMinus - z.invZsNeig * (traction1 - q.t1Minus));
  state.minus[W][i] += weight * (q.wMinus - z.invZsNeig * (traction2 - q.t2Minus));

  state.plus[N][i] += weight * normalStress;
  state.plus[T1][i] += weight * traction1;
  state.plus[T2][i] += weight * traction2;
  state.plus[U][i] += weight * (q.uPlus + z.invZp * (normalStress - q.nPlus));
  state.plus[V][i] += weight * (q.vPlus + z.invZs * (traction1 - q.t1Plus));
  state.plus[W][i] += weight * (q.wPlus + z.invZs * (traction2 - q.t2Plus));
}

/**
 * Turns the imposed state of both sides into what the lift of a side takes where the fault has the
 * subtraction of the side's own normal flux on itself (see FaultSubtractsOwnTrace), at its points:
 * the velocity becomes its jump against the own trace of the side, the two integrated in time with
 * the same weights. The stress stays the imposed one: the cells of such a fault take the momentum
 * rows, which read it, in the weak form, which wants the flux of the imposed state alone, and the
 * rows that read the velocity in the strong one (see kernels::CurvedSplit).
 *
 * @param[in,out] state the sums over the time points
 * @param[in] qInterpolatedPlus the unknowns of the plus side at the time points of the step
 * @param[in] qInterpolatedMinus the unknowns of the minus side at the time points of the step
 * @param[in] timeWeights the weight of every time point in the integral over the step
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void subtractOwnTraces(
    ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
    const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()],
    const Real<Cfg> timeWeights[misc::TimeSteps<Cfg>],
    uint32_t startIndex = 0) {
  using NumPointsRange = NumPoints<Cfg, Type>::Range;

  // what either side reads, a block per time point (see misc::PointColumnBlocks)
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIPlus(
      qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIMinus(
      qInterpolatedMinus[0]);

  for (std::uint32_t q = 0; q < misc::NumQuantities<Cfg>; ++q) {
    if (!misc::isVelocity(q)) {
      continue;
    }
    for (std::uint32_t o = 0; o < misc::TimeSteps<Cfg>; ++o) {
      const auto weight = timeWeights[o];
      for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
           index += NumPointsRange::Step) {
        const auto i{startIndex + index};
        state.plus[q][i] -= weight * qIPlus[o][q][i];
        state.minus[q][i] -= weight * qIMinus[o][q][i];
      }
    }
  }
}

/// subtractOwnTraces from loaded values: those of a time point of the weight `weight`, or all of
/// them integrated over the step (and the weight 1)
template <typename Cfg, RangeType Type>
SEISSOL_HOSTDEVICE inline void
    subtractOwnTracesFromPointValues(ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
                                     const ElasticPointQuantities<Cfg>& q,
                                     Real<Cfg> weight,
                                     uint32_t i) {
  using namespace dr::misc::quantity_indices;
  state.minus[U][i] -= weight * q.uMinus;
  state.minus[V][i] -= weight * q.vMinus;
  state.minus[W][i] -= weight * q.wMinus;
  state.plus[U][i] -= weight * q.uPlus;
  state.plus[V][i] -= weight * q.vPlus;
  state.plus[W][i] -= weight * q.wPlus;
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

  // the columns of what the lift reads (see misc::PointColumns)
  const misc::PointColumns<init::QInterpolated<Cfg>, Real<Cfg>> imposedStateP(imposedStatePlus);
  const misc::PointColumns<init::QInterpolated<Cfg>, Real<Cfg>> imposedStateM(imposedStateMinus);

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
 * @param[in] slipRateMagnitude the slip rate of the current evaluation
 * @param[in] previousTime the time point of the previous evaluation
 * @param[in] currentTime the time point of the current evaluation
 * @param[in] startIndex the first point of the range
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    saveRuptureFrontOutput(bool ruptureTimePending[misc::NumPaddedPoints<Cfg>],
                           Real<Cfg> ruptureTime[misc::NumPaddedPoints<Cfg>],
                           const Real<Cfg>* previousSlipRateMagnitude,
                           const Real<Cfg> slipRateMagnitude[misc::NumPaddedPoints<Cfg>],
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
    if (ruptureTimePending[pointIndex] && slipRateMagnitude[pointIndex] > RuptureFrontThreshold) {
      ruptureTime[pointIndex] = crossingTime<Cfg>(previousSlipRateMagnitude[index],
                                                  slipRateMagnitude[pointIndex],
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
 * `dt` while the slip rate is below, is zero while it is not, and infinite before the rupture.
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void updateTimeSinceSlipRateBelowThreshold(
    const Real<Cfg> slipRateMagnitude[misc::NumPaddedPoints<Cfg>],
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
      if (slipRateMagnitude[pointIndex] < slipRateThreshold) {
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
    [[maybe_unused]] const ImpedanceMatrices<Cfg>& __restrict impedanceMatrices,
    const Real<Cfg> timeWeights[misc::TimeSteps<Cfg>],
    const Real<Cfg> spaceWeights[seissol::kernels::NumSpaceQuadraturePoints<Cfg>],
    const DRGodunovData<Cfg>& __restrict godunovData,
    const bool energiesFromAcrossFaultVelocities,
    size_t startIndex = 0) {

  const misc::PointColumns<init::slipInterpolated<Cfg>, Real<Cfg>> slip(energyData.slip);
  auto* accumulatedSlip = energyData.accumulatedSlip;
  auto* frictionalEnergy = energyData.frictionalEnergy;
  const Real<Cfg> doubledSurfaceAreaN = -static_cast<Real<Cfg>>(godunovData.doubledSurfaceArea);

  // what either side reads, a block per time point (see misc::PointColumnBlocks)
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIPlus(
      qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIMinus(
      qInterpolatedMinus[0]);

  using namespace dr::misc::quantity_indices;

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

      Real<Cfg> bPlus11{};
      Real<Cfg> bPlus12{};
      Real<Cfg> bPlus21{};
      Real<Cfg> bPlus22{};
      Real<Cfg> bMinus11{};
      Real<Cfg> bMinus12{};
      Real<Cfg> bMinus21{};
      Real<Cfg> bMinus22{};
      // the fault-normal column: with an anisotropic impedance the normal traction contributes to
      // the interpolated *shear* traction as well
      Real<Cfg> bPlus10{};
      Real<Cfg> bPlus20{};
      Real<Cfg> bMinus10{};
      Real<Cfg> bMinus20{};

      if constexpr (CoupledImpedance<Cfg>) {
        // the weights of this point: they follow its impedances, which vary along the face
        // wherever the material does
        constexpr auto Rows = TractionCount<Cfg>;
        const auto* __restrict tractionPlus = impedanceMatrices.tractionPlus.at(i);
        const auto* __restrict tractionMinus = impedanceMatrices.tractionMinus.at(i);
        bPlus10 = tractionPlus[Rows * 1 + 0];
        bPlus11 = tractionPlus[Rows * 1 + 1];
        bPlus12 = tractionPlus[Rows * 1 + 2];
        bPlus20 = tractionPlus[Rows * 2 + 0];
        bPlus21 = tractionPlus[Rows * 2 + 1];
        bPlus22 = tractionPlus[Rows * 2 + 2];
        bMinus10 = tractionMinus[Rows * 1 + 0];
        bMinus11 = tractionMinus[Rows * 1 + 1];
        bMinus12 = tractionMinus[Rows * 1 + 2];
        bMinus20 = tractionMinus[Rows * 2 + 0];
        bMinus21 = tractionMinus[Rows * 2 + 1];
        bMinus22 = tractionMinus[Rows * 2 + 2];
      } else {
        bPlus10 = 0;
        bPlus11 = impAndEta.etaS(i) * impAndEta.invZs(i);
        bPlus12 = 0;
        bPlus20 = 0;
        bPlus21 = 0;
        bPlus22 = impAndEta.etaS(i) * impAndEta.invZs(i);
        bMinus10 = 0;
        bMinus11 = impAndEta.etaS(i) * impAndEta.invZsNeig(i);
        bMinus12 = 0;
        bMinus20 = 0;
        bMinus21 = 0;
        bMinus22 = impAndEta.etaS(i) * impAndEta.invZsNeig(i);
      }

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

      // tau* = b+ tau+ + b- tau-, i.e. b+ pairs with the *plus* side -- matching the static work
      // of the energy output, which contracts tractionPlusMatrix with QInterpolatedPlus, per
      // point where the weights vary along the face and with the computeTractionInterpolated
      // kernel where they do not. Only relevant for a bimaterial interface, where b+ != b-.
      // The pore pressure is the fourth traction a side brings along in a porous medium.
      const auto withPressure = [&](Real<Cfg> traction,
                                    [[maybe_unused]] std::uint32_t component) -> Real<Cfg> {
        if constexpr (PorousFault<Cfg>) {
          constexpr auto Rows = TractionCount<Cfg>;
          return traction +
                 impedanceMatrices.tractionPlus.at(i)[Rows * component + 3] * qIPlus[o][FP][i] +
                 impedanceMatrices.tractionMinus.at(i)[Rows * component + 3] * qIMinus[o][FP][i];
        } else {
          return traction;
        }
      };
      const Real<Cfg> interpolatedTraction12 =
          withPressure(bPlus10 * qIPlusN + bPlus11 * qIPlusT1 + bPlus12 * qIPlusT2 +
                           bMinus10 * qIMinusN + bMinus11 * qIMinusT1 + bMinus12 * qIMinusT2,
                       1);
      const Real<Cfg> interpolatedTraction13 =
          withPressure(bPlus20 * qIPlusN + bPlus21 * qIPlusT1 + bPlus22 * qIPlusT2 +
                           bMinus20 * qIMinusN + bMinus21 * qIMinusT1 + bMinus22 * qIMinusT2,
                       2);

      const auto spaceWeight = spaceWeights[i / Cfg::NumSimulations];
      // a face that may be curved weighs every point with its own surface Jacobian
      const auto surfaceJacobianN = [&]() -> Real<Cfg> {
        if constexpr (Curvilinear<Cfg>) {
          return -godunovData.surfaceJacobians[i / Cfg::NumSimulations];
        } else {
          return doubledSurfaceAreaN;
        }
      }();
      const auto weight = timeWeight * spaceWeight * surfaceJacobianN;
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

/// The columns of what a friction law reads of the waves at a point in time where the fault hands
/// its cells the traction (tensor::faultLoad), in the coordinates of the fault: the traction there
/// if the fault did not slip, and the velocity of the minus side less the one of the plus side.
struct LoadColumns {
  static constexpr std::size_t StickNormal = 0;
  static constexpr std::size_t StickTraction1 = 1;
  static constexpr std::size_t StickTraction2 = 2;
  static constexpr std::size_t JumpNormal = 3;
  static constexpr std::size_t Jump1 = 4;
  static constexpr std::size_t Jump2 = 5;
};

/// These columns of a face, a block per time point.
template <typename Cfg>
using FaultLoadBlocks = misc::PointColumnBlocks<init::faultLoad<Cfg>, const Real<Cfg>>;

/// What a friction law reads of the waves at a point in space and time (see LoadColumns).
template <typename Cfg>
struct PointLoad {
  Real<Cfg> normalStress{};
  Real<Cfg> traction1{};
  Real<Cfg> traction2{};
  Real<Cfg> jumpNormal{};
  Real<Cfg> jump1{};
  Real<Cfg> jump2{};
};

/// The values of the point `point` at the time point `step` of the step, from those of its face,
/// `faultLoad`; the jump of the velocity only with `withJump`.
template <typename Cfg>
SEISSOL_HOSTDEVICE inline PointLoad<Cfg>
    loadPointLoad(const Real<Cfg> (&faultLoad)[misc::TimeSteps<Cfg>][FaultLoadLayout<Cfg>::Load],
                  std::uint32_t step,
                  std::uint32_t point,
                  bool withJump) {
  const auto columns = FaultLoadBlocks<Cfg>(faultLoad[0])[step];
  PointLoad<Cfg> load{};
  load.normalStress = columns[LoadColumns::StickNormal][point];
  load.traction1 = columns[LoadColumns::StickTraction1][point];
  load.traction2 = columns[LoadColumns::StickTraction2][point];
  if (withJump) {
    load.jumpNormal = columns[LoadColumns::JumpNormal][point];
    load.jump1 = columns[LoadColumns::Jump1][point];
    load.jump2 = columns[LoadColumns::Jump2][point];
  }
  return load;
}

/// What a jump of the velocity takes off the two shear tractions of a face whose points all have
/// the same impedances: the shear rows of eta times the jump.
template <typename Cfg, bool Coupled = CoupledImpedance<Cfg>>
struct ShearEta {
  Real<Cfg> etaS{};

  SEISSOL_HOSTDEVICE ShearEta(const ImpedancesAndEta<Cfg>& impAndEta,
                              const ImpedanceMatrices<Cfg>& /*impedanceMatrices*/)
      : etaS(impAndEta.etaS(0)) {}

  SEISSOL_HOSTDEVICE std::pair<Real<Cfg>, Real<Cfg>>
      operator()(Real<Cfg> /*jumpNormal*/, Real<Cfg> jump1, Real<Cfg> jump2) const {
    return {etaS * jump1, etaS * jump2};
  }
};

template <typename Cfg>
struct ShearEta<Cfg, true> {
  Real<Cfg> row1[3]{};
  Real<Cfg> row2[3]{};

  SEISSOL_HOSTDEVICE ShearEta(const ImpedancesAndEta<Cfg>& /*impAndEta*/,
                              const ImpedanceMatrices<Cfg>& impedanceMatrices) {
    // eta is a dense, column-major tensor: eta[col * Count + row]
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto* eta = impedanceMatrices.eta.at(0);
#pragma unroll
    for (std::uint32_t col = 0; col < 3; ++col) {
      row1[col] = eta[Count * col + 1];
      row2[col] = eta[Count * col + 2];
    }
  }

  SEISSOL_HOSTDEVICE std::pair<Real<Cfg>, Real<Cfg>>
      operator()(Real<Cfg> jumpNormal, Real<Cfg> jump1, Real<Cfg> jump2) const {
    return {row1[0] * jumpNormal + row1[1] * jump1 + row1[2] * jump2,
            row2[0] * jumpNormal + row2[1] * jump1 + row2[2] * jump2};
  }
};

/// The power of the friction at a point in space and time, per area: that of the average of the
/// tractions of both sides, tau* = b+ tau+ + b- tau- (see computeFrictionEnergy). It is what the
/// traction of a fault that does not slip has besides the part of the jump of the velocity.
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg> frictionPower(const ShearEta<Cfg>& eta,
                                                  const PointLoad<Cfg>& load) {
  const auto ofJump = eta(load.jumpNormal, load.jump1, load.jump2);
  return (load.traction1 - ofJump.first) * load.jump1 +
         (load.traction2 - ofJump.second) * load.jump2;
}

/// What a step adds to the energies of a point (see DREnergyOutput): its slip, the work of the
/// friction per area, and, with energiesFromAcrossFaultVelocities, the accumulated slip.
template <typename Cfg>
struct FrictionEnergy {
  Real<Cfg> slipNormal{};
  Real<Cfg> slip1{};
  Real<Cfg> slip2{};
  Real<Cfg> work{};
  Real<Cfg> accumulatedSlip{};
};

/// Adds the energies of a step, `ofStep`, to those of the point `point` of a face.
template <typename Cfg>
SEISSOL_HOSTDEVICE inline void
    addFrictionEnergy(DREnergyOutput<Cfg>& __restrict energyData,
                      const FrictionEnergy<Cfg>& ofStep,
                      const Real<Cfg> spaceWeights[seissol::kernels::NumSpaceQuadraturePoints<Cfg>],
                      const DRGodunovData<Cfg>& __restrict godunovData,
                      bool energiesFromAcrossFaultVelocities,
                      std::uint32_t point) {
  const misc::PointColumns<init::slipInterpolated<Cfg>, Real<Cfg>> slip(energyData.slip);
  const Real<Cfg> weight = -spaceWeights[point / Cfg::NumSimulations] *
                           static_cast<Real<Cfg>>(godunovData.doubledSurfaceArea);
  // (all loads before the stores, which the compiler cannot tell apart)
  const Real<Cfg> slipNormal = slip[0][point] + ofStep.slipNormal;
  const Real<Cfg> slip1 = slip[1][point] + ofStep.slip1;
  const Real<Cfg> slip2 = slip[2][point] + ofStep.slip2;
  const double frictionalEnergy = energyData.frictionalEnergy[point] + weight * ofStep.work;
  if (energiesFromAcrossFaultVelocities) {
    energyData.accumulatedSlip[point] += ofStep.accumulatedSlip;
  }
  slip[0][point] = slipNormal;
  slip[1][point] = slip1;
  slip[2][point] = slip2;
  energyData.frictionalEnergy[point] = frictionalEnergy;
}

/**
  Projection of eta onto the slip direction n = (t1, t2) / tmag, the shear block taken as a
  quadratic form. The scalar eta_s wherever the impedance does not couple the modes of a face.

  Returns the impedance n^T * eta * n along the unit shear direction n = (t1, t2) / tmag.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEta(const ImpedancesAndEta<Cfg>& impAndEta,
               [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
               std::size_t point,
               [[maybe_unused]] Real<Cfg> t1,
               [[maybe_unused]] Real<Cfg> t2,
               [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    return impedanceMatrices.eta.at(point)[Count * 1 + 1] * n1 * n1 +
           impedanceMatrices.eta.at(point)[Count * 1 + 2] * n1 * n2 +
           impedanceMatrices.eta.at(point)[Count * 2 + 1] * n2 * n1 +
           impedanceMatrices.eta.at(point)[Count * 2 + 2] * n2 * n2;
  } else {
    return impAndEta.etaS(point);
  }
}

/// The reciprocal of projectEta, which the storage has for the scalar eta_s.
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectInvEta(const ImpedancesAndEta<Cfg>& impAndEta,
                  [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                  std::size_t point,
                  [[maybe_unused]] Real<Cfg> t1,
                  [[maybe_unused]] Real<Cfg> t2,
                  [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    return static_cast<Real<Cfg>>(1.0) /
           projectEta<Cfg>(impAndEta, impedanceMatrices, point, t1, t2, tmag);
  } else {
    return impAndEta.invEtaS(point);
  }
}

/**
  Normal/shear coupling of the impedance.

  Returns the coefficient

    c = (eta * n)_n = eta_ns * n1 + eta_nd * n2

  for the unit shear direction n = (t1, t2) / tmag. With it, the normal stress that the friction
  acts on is after the friction solve

    sigma(V) = sigma_stick - V * c,

  i.e. shear slip changes the normal stress whenever eta is not block diagonal in the fault-normal
  direction. In a porous medium, the friction acts on the effective normal stress, the total one
  plus the pore pressure p, and slip changes both: c = (eta * n)_n + (eta * n)_p there. c is zero
  where the solids on both sides are isotropic, so the whole correction disappears.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                     [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                     std::size_t point,
                     [[maybe_unused]] Real<Cfg> t1,
                     [[maybe_unused]] Real<Cfg> t2,
                     [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    // eta is a dense, column-major tensor: eta[col * Count + row]
    const auto* eta = impedanceMatrices.eta.at(point);
    if constexpr (PorousFault<Cfg>) {
      return (eta[Count * 1 + 0] + eta[Count * 1 + 3]) * n1 +
             (eta[Count * 2 + 0] + eta[Count * 2 + 3]) * n2;
    } else {
      return eta[Count * 1 + 0] * n1 + eta[Count * 2 + 0] * n2;
    }
  } else {
    return static_cast<Real<Cfg>>(0.0);
  }
}

/**
  The shear block of eta times the slip rate (v1, v2): what the slip takes off the two shear
  tractions.

  Returns a 2-element vector
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline std::pair<Real<Cfg>, Real<Cfg>>
    matmulEta(const ImpedancesAndEta<Cfg>& impAndEta,
              [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
              std::size_t point,
              Real<Cfg> v1,
              Real<Cfg> v2) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;

    // eta is a dense, column-major tensor: eta[col * Count + row]
    const Real<Cfg> w1 = impedanceMatrices.eta.at(point)[Count * 1 + 1] * v1 +
                         impedanceMatrices.eta.at(point)[Count * 2 + 1] * v2;

    const Real<Cfg> w2 = impedanceMatrices.eta.at(point)[Count * 1 + 2] * v1 +
                         impedanceMatrices.eta.at(point)[Count * 2 + 2] * v2;

    return {w1, w2};
  } else {
    return {impAndEta.etaS(point) * v1, impAndEta.etaS(point) * v2};
  }
}

/**
  Normal/shear coupling of the impedance, for a known slip rate vector.

  Returns the fault-normal component of eta * (0, v1, v2), i.e.

    (eta * v)_n = eta_ns * v1 + eta_nd * v2,

  so that the fault-normal traction after the solve is sigma = sigma_stick - (eta * v)_n. It is the
  total one: the change of the pore pressure of a porous medium is matmulEtaPressure. This is the
  counterpart of projectEtaNormal for the case where the slip rate vector -- and not just its
  direction -- is known.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    matmulEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                    [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                    std::size_t point,
                    [[maybe_unused]] Real<Cfg> v1,
                    [[maybe_unused]] Real<Cfg> v2) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;

    // eta is a dense, column-major tensor: eta[col * Count + row]
    return impedanceMatrices.eta.at(point)[Count * 1 + 0] * v1 +
           impedanceMatrices.eta.at(point)[Count * 2 + 0] * v2;
  } else {
    return static_cast<Real<Cfg>>(0.0);
  }
}

/**
  The same for the pore pressure of a porous medium: the pressure component of eta * (0, v1, v2, 0),
  which the slip takes off the pore pressure. Zero where the solids on both sides are isotropic.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    matmulEtaPressure(const ImpedanceMatrices<Cfg>& impedanceMatrices,
                      std::size_t point,
                      Real<Cfg> v1,
                      Real<Cfg> v2) {
  static_assert(PorousFault<Cfg>);
  constexpr std::uint32_t Count = TractionCount<Cfg>;
  return impedanceMatrices.eta.at(point)[Count * 1 + 3] * v1 +
         impedanceMatrices.eta.at(point)[Count * 2 + 3] * v2;
}

/**
  Updates the slip direction, where the impedance couples the modes of a face.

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
                        std::size_t point,
                        [[maybe_unused]] Real<Cfg> strength,
                        [[maybe_unused]] Real<Cfg> slipRate,
                        Real<Cfg> t1,
                        Real<Cfg> t2,
                        Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;

    // the very same 2x2 block, in the same convention, that matmulEta and projectEta use
    const Real<Cfg> e11 = impedanceMatrices.eta.at(point)[Count * 1 + 1];
    const Real<Cfg> e12 = impedanceMatrices.eta.at(point)[Count * 1 + 2];
    const Real<Cfg> e21 = impedanceMatrices.eta.at(point)[Count * 2 + 1];
    const Real<Cfg> e22 = impedanceMatrices.eta.at(point)[Count * 2 + 2];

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
 * Slip rate magnitude and slip direction of a strength that is affine in the normal stress that the
 * friction acts on.
 */
template <typename Cfg>
struct SlipRateSolution {
  Real<Cfg> slipRate{};
  Real<Cfg> direction1{};
  Real<Cfg> direction2{};
  /// the trial traction along the converged slip direction; equals strength + etaEff * slipRate
  Real<Cfg> projectedTraction{};
  /// the divisor the slip rate was obtained with, eta + slope * c, c of projectEtaNormal
  Real<Cfg> etaEff{};
  /// the strength at the slip rate
  Real<Cfg> strength{};
};

/**
 * Solves
 *
 *   tau0 = (S I + V eta_ss) n ,   S = strength + strengthSlope * V * c(n) ,   |n| = 1
 *
 * for the slip rate V and the slip direction n, with c(n) of projectEtaNormal. Where the impedance
 * couples the modes of a face (CoupledImpedance), the slip is not parallel to the trial traction,
 * and the strength follows the normal stress, which in turn follows the slip rate. Sweeping
 * n -> V -> n twice resolves both: the strength being affine in the normal stress keeps the closed
 * form for V exact, so only the direction has to be iterated, and the first sweep alone reproduces
 * the isotropic formula.
 *
 * Every projection is a no-op for an isotropic impedance, where n is the direction of tau0 and the
 * result reduces to V = (|tau0| - strength) / eta.
 *
 * The solution goes out through a reference, not as the return value: NVHPC (24.9 and 26.9 alike)
 * does not inline this function into the `omp simd` loop of the CPU friction law, and in such a
 * loop, it compiles a call that returns a struct with default member initializers in memory as if
 * the call never wrote the struct -- it drops the call, and what the loop computes from the struct
 * comes out as zero or NaN.
 */
template <typename Cfg>
SEISSOL_HOSTDEVICE inline void solveSlipRate(const ImpedancesAndEta<Cfg>& impAndEta,
                                             const ImpedanceMatrices<Cfg>& impedanceMatrices,
                                             std::size_t point,
                                             Real<Cfg> traction1,
                                             Real<Cfg> traction2,
                                             Real<Cfg> tractionMagnitude,
                                             Real<Cfg> strength,
                                             Real<Cfg> strengthSlope,
                                             SlipRateSolution<Cfg>& solution) {
  const Real<Cfg> invAbsolute = misc::inverseMagnitude(tractionMagnitude);
  // Only a coupled impedance changes them below, which the check does not see in the others.
  // NOLINTBEGIN(misc-const-correctness)
  Real<Cfg> n1 = traction1 * invAbsolute;
  Real<Cfg> n2 = traction2 * invAbsolute;
  Real<Cfg> projectedTraction = tractionMagnitude;
  Real<Cfg> eta =
      projectEta(impAndEta, impedanceMatrices, point, traction1, traction2, tractionMagnitude);
  Real<Cfg> etaNormal = projectEtaNormal(
      impAndEta, impedanceMatrices, point, traction1, traction2, tractionMagnitude);
  // NOLINTEND(misc-const-correctness)
  Real<Cfg> slipRate{};
  Real<Cfg> etaEff{};

  // the slip rate along (n1, n2): S(V) = S0 + slope * c * V is exact, so the closed form survives
  const auto solveAlongDirection = [&] {
    etaEff = eta + strengthSlope * etaNormal;
    // a pathologically large coupling must never flip the sign of the divisor
    if (!(etaEff > 0)) {
      etaNormal = 0;
      etaEff = eta;
    }
    slipRate = std::max(static_cast<Real<Cfg>>(0.0), (projectedTraction - strength) / etaEff);
  };
  solveAlongDirection();

  // The second sweep. It can only move the direction where the shear block of eta is not a multiple
  // of the identity, so the first one is the exact closed form for every other material. (Written
  // as a loop, the sweeps would keep GCC from vectorizing the loop over the points around them.)
  if constexpr (CoupledImpedance<Cfg>) {
    const Real<Cfg> localStrength = projectedTraction - slipRate * eta;
    const auto [d1, d2] = updateSlipDirection(impAndEta,
                                              impedanceMatrices,
                                              point,
                                              localStrength,
                                              slipRate,
                                              traction1,
                                              traction2,
                                              tractionMagnitude);
    n1 = d1;
    n2 = d2;
    projectedTraction = n1 * traction1 + n2 * traction2;
    eta = projectEta(impAndEta, impedanceMatrices, point, n1, n2, static_cast<Real<Cfg>>(1.0));
    etaNormal =
        projectEtaNormal(impAndEta, impedanceMatrices, point, n1, n2, static_cast<Real<Cfg>>(1.0));
    solveAlongDirection();
  }

  solution = {
      slipRate, n1, n2, projectedTraction, etaEff, strength + strengthSlope * etaNormal * slipRate};
}

} // namespace seissol::dr::friction_law::common

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_
