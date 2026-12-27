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
 * @param[in] nodalImpedanceParams what the impedance of a point needs from the material of the two
 * sides, where it belongs to the point (NodalImpedance): there, it is formed here from the state at
 * the point, and kept with the stresses for the rest of the timestep (FaultImpedances)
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
    [[maybe_unused]] const NodalImpedanceParameters<Cfg>& __restrict nodalImpedanceParams,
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
    using QI = dr::misc::TransportIndices<Cfg>;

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
          etaP * (qIMinus[o][QI::U][i] - qIPlus[o][QI::U][i] + qIPlus[o][QI::N][i] * invZp +
                  qIMinus[o][QI::N][i] * invZpNeig);

      faultStresses.traction1[i] =
          etaS * (qIMinus[o][QI::V][i] - qIPlus[o][QI::V][i] + qIPlus[o][QI::T1][i] * invZs +
                  qIMinus[o][QI::T1][i] * invZsNeig);

      faultStresses.traction2[i] =
          etaS * (qIMinus[o][QI::W][i] - qIPlus[o][QI::W][i] + qIPlus[o][QI::T2][i] * invZs +
                  qIMinus[o][QI::T2][i] * invZsNeig);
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

    using QI = dr::misc::TransportIndices<Cfg>;

    using Range = NumPoints<Cfg, Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      auto i{startLoopIndex + index};

      constexpr uint32_t Count = TractionCount<Cfg>;

      // Compute Theta from eq (4.53) in Carsten's thesis

      Real<Cfg> velDiff[Count]{};
      velDiff[0] = qIMinus[o][QI::U][i] - qIPlus[o][QI::U][i];
      velDiff[1] = qIMinus[o][QI::V][i] - qIPlus[o][QI::V][i];
      velDiff[2] = qIMinus[o][QI::W][i] - qIPlus[o][QI::W][i];

      Real<Cfg> strP[Count]{};
      Real<Cfg> strM[Count]{};
      const Real<Cfg>* __restrict impedance = impedanceMatrices.impedance.at(i);
      const Real<Cfg>* __restrict impedanceNeig = impedanceMatrices.impedanceNeig.at(i);
      const Real<Cfg>* __restrict eta = impedanceMatrices.eta.at(i);
      // Where the impedance belongs to the point, it is formed here from the state of both sides,
      // and kept with the stresses, so that the way back, the slip and the energy of the timestep
      // read the same matrices.
      [[maybe_unused]] Real<Cfg> nodalPlus[9];
      [[maybe_unused]] Real<Cfg> nodalMinus[9];
      [[maybe_unused]] Real<Cfg> nodalEta[9];
      [[maybe_unused]] Real<Cfg> nodalLateral[9];
      if constexpr (NodalImpedance<Cfg>) {
        const auto strain = [&](const auto& side, Real<Cfg>* into) {
          into[0] = side[o][QI::EXX][i];
          into[1] = side[o][QI::EYY][i];
          into[2] = side[o][QI::EZZ][i];
          into[3] = side[o][QI::EXY][i];
          into[4] = side[o][QI::EYZ][i];
          into[5] = side[o][QI::EXZ][i];
        };
        Real<Cfg> strainPlus[6];
        Real<Cfg> strainMinus[6];
        strain(qIPlus, strainPlus);
        strain(qIMinus, strainMinus);
        model::damage::nodalAdmittance(nodalImpedanceParams.at(i),
                                       qIPlus[o][QI::ALPHA][i],
                                       qIPlus[o][QI::BREAKAGE][i],
                                       strainPlus,
                                       qIMinus[o][QI::ALPHA][i],
                                       qIMinus[o][QI::BREAKAGE][i],
                                       strainMinus,
                                       nodalPlus,
                                       nodalMinus,
                                       nodalEta,
                                       nodalLateral);
#pragma unroll
        for (std::uint32_t k = 0; k < 9; ++k) {
          faultStresses.admittance[k][i] = nodalPlus[k];
          faultStresses.admittanceNeig[k][i] = nodalMinus[k];
          faultStresses.eta[k][i] = nodalEta[k];
          faultStresses.lateralStress[k][i] = nodalLateral[k];
        }
        impedance = nodalPlus;
        impedanceNeig = nodalMinus;
        eta = nodalEta;
      }
      const auto rowCompute = [&](auto linear, auto qindex) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          strP[j] += impedance[linear * Count + j] * qIPlus[o][qindex][i];
          strM[j] += impedanceNeig[linear * Count + j] * qIMinus[o][qindex][i];
        }
      };
      rowCompute(0, QI::N);
      rowCompute(1, QI::T1);
      rowCompute(2, QI::T2);

      if constexpr (PorousFault<Cfg>) {
        velDiff[3] = qIMinus[o][QI::FU][i] - qIPlus[o][QI::FU][i];
        rowCompute(3, QI::FP);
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
    using QI = dr::misc::TransportIndices<Cfg>;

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

      state.minus[QI::N][i] += weight * normalStress;
      state.minus[QI::T1][i] += weight * traction1;
      state.minus[QI::T2][i] += weight * traction2;
      state.minus[QI::U][i] +=
          weight * (qIMinus[o][QI::U][i] - invZpNeig * (normalStress - qIMinus[o][QI::N][i]));
      state.minus[QI::V][i] +=
          weight * (qIMinus[o][QI::V][i] - invZsNeig * (traction1 - qIMinus[o][QI::T1][i]));
      state.minus[QI::W][i] +=
          weight * (qIMinus[o][QI::W][i] - invZsNeig * (traction2 - qIMinus[o][QI::T2][i]));

      state.plus[QI::N][i] += weight * normalStress;
      state.plus[QI::T1][i] += weight * traction1;
      state.plus[QI::T2][i] += weight * traction2;
      state.plus[QI::U][i] +=
          weight * (qIPlus[o][QI::U][i] + invZp * (normalStress - qIPlus[o][QI::N][i]));
      state.plus[QI::V][i] +=
          weight * (qIPlus[o][QI::V][i] + invZs * (traction1 - qIPlus[o][QI::T1][i]));
      state.plus[QI::W][i] +=
          weight * (qIPlus[o][QI::W][i] + invZs * (traction2 - qIPlus[o][QI::T2][i]));
    }
  } else {
    // poroelastic kernel (for CPU+GPU)
    // TODO: generalize and unify with the above (probably using either templates or Yateto)
    // (the v1.1.0-1.3.1 Yateto+selector matrix based kernel was removed since GPU support was
    // missing)

    using QI = dr::misc::TransportIndices<Cfg>;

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

            imposedState[QI::N][i] += weight * normalStress;
            imposedState[QI::T1][i] += weight * traction1;
            imposedState[QI::T2][i] += weight * traction2;

            Real<Cfg> diff[Count]{};
            diff[0] = (normalStress - qI[o][QI::N][i]) * sign;
            diff[1] = (traction1 - qI[o][QI::T1][i]) * sign;
            diff[2] = (traction2 - qI[o][QI::T2][i]) * sign;

            if constexpr (PorousFault<Cfg>) {
              imposedState[QI::FP][i] += weight * fluidPressure;
              diff[3] = (fluidPressure - qI[o][QI::FP][i]) * sign;
            }

            const auto handleEntry = [&](auto linear, auto qindex) {
              Real<Cfg> acc = 0;
#pragma unroll
              for (std::uint32_t k = 0; k < Count; ++k) {
                acc += mZ[Count * k + linear] * diff[k];
              }
              imposedState[qindex][i] += weight * (qI[o][qindex][i] + acc);
            };

            handleEntry(0, QI::U);
            handleEntry(1, QI::V);
            handleEntry(2, QI::W);
            if constexpr (PorousFault<Cfg>) {
              handleEntry(3, QI::FU);
            }
          };

      if constexpr (NodalImpedance<Cfg>) {
        // the admittances the precomputation of this timestep formed at the point from the state
        // there; a friction law has no way back to that state
        Real<Cfg> nodalPlus[9];
        Real<Cfg> nodalMinus[9];
#pragma unroll
        for (std::uint32_t k = 0; k < 9; ++k) {
          nodalPlus[k] = faultStresses.admittance[k][i];
          nodalMinus[k] = faultStresses.admittanceNeig[k][i];
        }
        handleSide(state.minus, qIMinus, nodalMinus, -1);
        handleSide(state.plus, qIPlus, nodalPlus, 1);
      } else {
        handleSide(state.minus, qIMinus, impedanceMatrices.impedanceNeig.at(i), -1);
        handleSide(state.plus, qIPlus, impedanceMatrices.impedance.at(i), 1);
      }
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
  using QI = dr::misc::TransportIndices<Cfg>;
  ElasticPointQuantities<Cfg> q{};
  q.uPlus = qIPlus[QI::U][i];
  q.vPlus = qIPlus[QI::V][i];
  q.wPlus = qIPlus[QI::W][i];
  q.nPlus = qIPlus[QI::N][i];
  q.t1Plus = qIPlus[QI::T1][i];
  q.t2Plus = qIPlus[QI::T2][i];
  q.uMinus = qIMinus[QI::U][i];
  q.vMinus = qIMinus[QI::V][i];
  q.wMinus = qIMinus[QI::W][i];
  q.nMinus = qIMinus[QI::N][i];
  q.t1Minus = qIMinus[QI::T1][i];
  q.t2Minus = qIMinus[QI::T2][i];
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

/// postcomputeImposedStateFromNewStress for an elastic or viscoelastic material, from loaded values
/// (the same arithmetic, so the same results)
template <typename Cfg, RangeType Type>
SEISSOL_HOSTDEVICE inline void postcomputeImposedStateFromPointValues(
    ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
    const TractionResults<Cfg, RangeExecutor<Type>::Exec>& __restrict tractionResults,
    const ElasticPointImpedances<Cfg>& z,
    const ElasticPointQuantities<Cfg>& q,
    Real<Cfg> weight,
    uint32_t i) {
  using QI = dr::misc::TransportIndices<Cfg>;
  const auto normalStress = tractionResults.normalStress[i];
  const auto traction1 = tractionResults.traction1[i];
  const auto traction2 = tractionResults.traction2[i];

  state.minus[QI::N][i] += weight * normalStress;
  state.minus[QI::T1][i] += weight * traction1;
  state.minus[QI::T2][i] += weight * traction2;
  state.minus[QI::U][i] += weight * (q.uMinus - z.invZpNeig * (normalStress - q.nMinus));
  state.minus[QI::V][i] += weight * (q.vMinus - z.invZsNeig * (traction1 - q.t1Minus));
  state.minus[QI::W][i] += weight * (q.wMinus - z.invZsNeig * (traction2 - q.t2Minus));

  state.plus[QI::N][i] += weight * normalStress;
  state.plus[QI::T1][i] += weight * traction1;
  state.plus[QI::T2][i] += weight * traction2;
  state.plus[QI::U][i] += weight * (q.uPlus + z.invZp * (normalStress - q.nPlus));
  state.plus[QI::V][i] += weight * (q.vPlus + z.invZs * (traction1 - q.t1Plus));
  state.plus[QI::W][i] += weight * (q.wPlus + z.invZs * (traction2 - q.t2Plus));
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
    if (!misc::isVelocity<Cfg>(q)) {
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

/// subtractOwnTraces for one time point, of the weight `weight`, from loaded values
template <typename Cfg, RangeType Type>
SEISSOL_HOSTDEVICE inline void
    subtractOwnTracesFromPointValues(ImposedState<Cfg, RangeExecutor<Type>::Exec>& __restrict state,
                                     const ElasticPointQuantities<Cfg>& q,
                                     Real<Cfg> weight,
                                     uint32_t i) {
  using QI = dr::misc::TransportIndices<Cfg>;
  state.minus[QI::U][i] -= weight * q.uMinus;
  state.minus[QI::V][i] -= weight * q.vMinus;
  state.minus[QI::W][i] -= weight * q.wMinus;
  state.plus[QI::U][i] -= weight * q.uPlus;
  state.plus[QI::V][i] -= weight * q.vPlus;
  state.plus[QI::W][i] -= weight * q.wPlus;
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

  using QI = dr::misc::TransportIndices<Cfg>;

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

      if constexpr (FullFaultImpedance<Cfg>) {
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

      const Real<Cfg> interpolatedSlipRate1 = qIMinus[o][QI::U][i] - qIPlus[o][QI::U][i];
      const Real<Cfg> interpolatedSlipRate2 = qIMinus[o][QI::V][i] - qIPlus[o][QI::V][i];
      const Real<Cfg> interpolatedSlipRate3 = qIMinus[o][QI::W][i] - qIPlus[o][QI::W][i];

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

      const auto qIPlusN = qIPlus[o][QI::N][i];
      const auto qIPlusT1 = qIPlus[o][QI::T1][i];
      const auto qIPlusT2 = qIPlus[o][QI::T2][i];
      const auto qIMinusN = qIMinus[o][QI::N][i];
      const auto qIMinusT1 = qIMinus[o][QI::T1][i];
      const auto qIMinusT2 = qIMinus[o][QI::T2][i];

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
                 impedanceMatrices.tractionPlus.at(i)[Rows * component + 3] * qIPlus[o][QI::FP][i] +
                 impedanceMatrices.tractionMinus.at(i)[Rows * component + 3] *
                     qIMinus[o][QI::FP][i];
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
        if constexpr (MayBeCurved<Cfg>) {
          return -godunovData.surfaceJacobians[i / Cfg::NumSimulations];
        } else {
          return doubledSurfaceAreaN;
        }
      }();
      const auto weight = timeWeight * spaceWeight * surfaceJacobianN;
      // where the impedance belongs to the point, accumulateNodalFrictionalWork has added the work
      // of each timestep with the matrices of the point (see there)
      if constexpr (!NodalImpedance<Cfg>) {
        localFrictionalEnergy[index] += weight * (interpolatedTraction12 * interpolatedSlipRate2 +
                                                  interpolatedTraction13 * interpolatedSlipRate3);
      }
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

/**
 * Adds the work the fault traction does along the slip of the timestep `step` to the frictional
 * energy, where the impedance belongs to the point (NodalImpedance). The traction is the one both
 * sides interpolate, weighted the way their Riemann problem weighs them: tau* = eta (Y+ tau+ + Y-
 * tau-), with the matrices the precomputation of this timestep formed at the point -- which is why
 * this runs inside the loop over the timesteps, while those matrices are there. Elsewhere,
 * computeFrictionEnergy adds the work from the weights of the face, and this does nothing. As
 * there, the work is that of the traction without the initial stress of the fault: of the
 * perturbation of the background of the sides (`nodalImpedanceParams`), which the stress they
 * transport carries unless the boundaries hold it (model::damage::transportedBackgroundTraction).
 */
template <typename Cfg, RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void accumulateNodalFrictionalWork(
    [[maybe_unused]] DREnergyOutput<Cfg>& __restrict energyData,
    [[maybe_unused]] const FaultStresses<Cfg, RangeExecutor<Type>::Exec>& __restrict faultStresses,
    [[maybe_unused]] const NodalImpedanceParameters<Cfg>& __restrict nodalImpedanceParams,
    [[maybe_unused]] const Real<Cfg> qInterpolatedPlus[misc::TimeSteps<Cfg>]
                                                      [tensor::QInterpolated<Cfg>::size()],
    [[maybe_unused]] const Real<Cfg> qInterpolatedMinus[misc::TimeSteps<Cfg>]
                                                       [tensor::QInterpolated<Cfg>::size()],
    [[maybe_unused]] Real<Cfg> timeWeight,
    [[maybe_unused]] const Real<Cfg> spaceWeights[seissol::kernels::NumSpaceQuadraturePoints<Cfg>],
    [[maybe_unused]] const DRGodunovData<Cfg>& __restrict godunovData,
    [[maybe_unused]] uint32_t step,
    [[maybe_unused]] size_t startIndex = 0) {
  if constexpr (NodalImpedance<Cfg>) {
    using QI = dr::misc::TransportIndices<Cfg>;
    // what either side reads, a block per time point (see misc::PointColumnBlocks)
    const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIPlus(
        qInterpolatedPlus[0]);
    const misc::PointColumnBlocks<init::QInterpolated<Cfg>, const Real<Cfg>> qIMinus(
        qInterpolatedMinus[0]);
    const auto o = step;
    const Real<Cfg> doubledSurfaceAreaN = -static_cast<Real<Cfg>>(godunovData.doubledSurfaceArea);

    using Range = NumPoints<Cfg, Type>::Range;
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i{startIndex + index};
      Real<Cfg> admittancePlus[9];
      Real<Cfg> admittanceMinus[9];
      Real<Cfg> eta[9];
#pragma unroll
      for (std::uint32_t k = 0; k < 9; ++k) {
        admittancePlus[k] = faultStresses.admittance[k][i];
        admittanceMinus[k] = faultStresses.admittanceNeig[k][i];
        eta[k] = faultStresses.eta[k][i];
      }
      const Real<Cfg> tractionPlus[3] = {
          qIPlus[o][QI::N][i], qIPlus[o][QI::T1][i], qIPlus[o][QI::T2][i]};
      const Real<Cfg> tractionMinus[3] = {
          qIMinus[o][QI::N][i], qIMinus[o][QI::T1][i], qIMinus[o][QI::T2][i]};
      Real<Cfg> traction[3];
      model::damage::interpolatedTraction(
          admittancePlus, admittanceMinus, eta, tractionPlus, tractionMinus, traction);
      Real<Cfg> background[3];
      model::damage::transportedBackgroundTraction(nodalImpedanceParams.at(i), background);

      const Real<Cfg> slipRate2 = qIMinus[o][QI::V][i] - qIPlus[o][QI::V][i];
      const Real<Cfg> slipRate3 = qIMinus[o][QI::W][i] - qIPlus[o][QI::W][i];
      // a face that may be curved weighs every point with its own surface Jacobian
      const Real<Cfg> surfaceJacobianN = [&]() -> Real<Cfg> {
        if constexpr (MayBeCurved<Cfg>) {
          return -godunovData.surfaceJacobians[i / Cfg::NumSimulations];
        } else {
          return doubledSurfaceAreaN;
        }
      }();
      const auto weight = timeWeight * spaceWeights[i / Cfg::NumSimulations] * surfaceJacobianN;
      energyData.frictionalEnergy[i] += weight * ((traction[1] - background[1]) * slipRate2 +
                                                  (traction[2] - background[2]) * slipRate3);
    }
  }
}

/**
  Entry `entry` of the eta of the point `point` of a fault face, where the impedance couples the
  modes of the face (CoupledImpedance): dense and column major, eta[col * TractionCount + row]. An
  anisotropic face and one of a porous medium keep their own (ImpedanceMatrices, per point where the
  material varies along the face); where the impedance belongs to the node (NodalImpedance), the
  precomputation of the timestep formed it from the state there and keeps it with the stresses,
  since a friction law has no way back to that state.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    etaEntry([[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
             [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
             std::size_t point,
             std::uint32_t entry) {
  if constexpr (NodalImpedance<Cfg>) {
    return faultStresses.eta[entry][point];
  } else {
    return impedanceMatrices.eta.at(point)[entry];
  }
}

/**
  Projection of eta onto the slip direction n = (t1, t2) / tmag, the shear block taken as a
  quadratic form. The scalar eta_s wherever the impedance does not couple the modes of a face.

  Returns the impedance n^T * eta * n along the unit shear direction n = (t1, t2) / tmag.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEta(const ImpedancesAndEta<Cfg>& impAndEta,
               [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
               [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
               std::size_t point,
               [[maybe_unused]] Real<Cfg> t1,
               [[maybe_unused]] Real<Cfg> t2,
               [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry<Cfg>(impedanceMatrices, faultStresses, point, entry);
    };

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    return eta(Count * 1 + 1) * n1 * n1 + eta(Count * 1 + 2) * n1 * n2 +
           eta(Count * 2 + 1) * n2 * n1 + eta(Count * 2 + 2) * n2 * n2;
  } else {
    return impAndEta.etaS(point);
  }
}

/// The reciprocal of projectEta, which the storage has for the scalar eta_s.
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectInvEta(const ImpedancesAndEta<Cfg>& impAndEta,
                  [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                  [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
                  std::size_t point,
                  [[maybe_unused]] Real<Cfg> t1,
                  [[maybe_unused]] Real<Cfg> t2,
                  [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    return static_cast<Real<Cfg>>(1.0) /
           projectEta<Cfg>(impAndEta, impedanceMatrices, faultStresses, point, t1, t2, tmag);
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
  plus the pore pressure p, and slip changes both: c = (eta * n)_n + (eta * n)_p there. c is
  identically zero wherever the impedance does not couple the modes of a face, so the whole
  correction disappears there.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    projectEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                     [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                     [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
                     std::size_t point,
                     [[maybe_unused]] Real<Cfg> t1,
                     [[maybe_unused]] Real<Cfg> t2,
                     [[maybe_unused]] Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry<Cfg>(impedanceMatrices, faultStresses, point, entry);
    };

    const Real<Cfg> n1 = (tmag > 0) ? (t1 / tmag) : static_cast<Real<Cfg>>(1.0);
    const Real<Cfg> n2 = (tmag > 0) ? (t2 / tmag) : static_cast<Real<Cfg>>(0.0);

    // eta is a dense, column-major tensor: eta[col * Count + row]
    if constexpr (PorousFault<Cfg>) {
      return (eta(Count * 1 + 0) + eta(Count * 1 + 3)) * n1 +
             (eta(Count * 2 + 0) + eta(Count * 2 + 3)) * n2;
    } else {
      return eta(Count * 1 + 0) * n1 + eta(Count * 2 + 0) * n2;
    }
  } else {
    return static_cast<Real<Cfg>>(0.0);
  }
}

/**
  The shear block of eta times the slip rate (v1, v2): what the slip takes off the two shear
  tractions. eta_s * v wherever the impedance does not couple the modes of a face.

  Returns a 2-element vector
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline std::pair<Real<Cfg>, Real<Cfg>>
    matmulEta(const ImpedancesAndEta<Cfg>& impAndEta,
              [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
              [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
              std::size_t point,
              Real<Cfg> v1,
              Real<Cfg> v2) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry<Cfg>(impedanceMatrices, faultStresses, point, entry);
    };

    // eta is a dense, column-major tensor: eta[col * Count + row]
    const Real<Cfg> w1 = eta(Count * 1 + 1) * v1 + eta(Count * 2 + 1) * v2;

    const Real<Cfg> w2 = eta(Count * 1 + 2) * v1 + eta(Count * 2 + 2) * v2;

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
  direction -- is known. Zero wherever the impedance does not couple the modes of a face.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline Real<Cfg>
    matmulEtaNormal([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                    [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                    [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
                    std::size_t point,
                    [[maybe_unused]] Real<Cfg> v1,
                    [[maybe_unused]] Real<Cfg> v2) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry<Cfg>(impedanceMatrices, faultStresses, point, entry);
    };

    // eta is a dense, column-major tensor: eta[col * Count + row]
    return eta(Count * 1 + 0) * v1 + eta(Count * 2 + 0) * v2;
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

  With a shear impedance block that is not a multiple of the identity, the slip rate and the trial
  traction are no longer collinear. The exact condition is

    tau0 = (S * I + V * eta_ss) n ,   |n| = 1

  hence n = normalize((S * I + V * eta_ss)^-1 tau0). The 2x2 inverse is written out through the
  adjugate; its determinant cancels when normalising, so it is never formed and there is no
  singularity unless S and V both vanish. For eta_ss = eta * I this returns tau0 / |tau0| exactly,
  and that is all it returns wherever the impedance does not couple the modes of a face.

  Sweeping n -> V -> n twice reaches machine precision; a single sweep already brings the relative
  error of |V| from ~1e-4 down to ~1e-8.

  `strength` is the fault strength S belonging to the current slip rate magnitude V, `slipRate`. It
  can always be recovered as S = n^T tau0 - V * eta_proj, without evaluating the friction law again.
  `t1`, `t2` and `tmag` are the trial (stick) shear traction tau0 and its magnitude.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline std::pair<Real<Cfg>, Real<Cfg>>
    updateSlipDirection([[maybe_unused]] const ImpedancesAndEta<Cfg>& impAndEta,
                        [[maybe_unused]] const ImpedanceMatrices<Cfg>& impedanceMatrices,
                        [[maybe_unused]] const FaultStresses<Cfg, Exec>& faultStresses,
                        std::size_t point,
                        [[maybe_unused]] Real<Cfg> strength,
                        [[maybe_unused]] Real<Cfg> slipRate,
                        Real<Cfg> t1,
                        Real<Cfg> t2,
                        Real<Cfg> tmag) {
  if constexpr (CoupledImpedance<Cfg>) {
    constexpr std::uint32_t Count = TractionCount<Cfg>;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry<Cfg>(impedanceMatrices, faultStresses, point, entry);
    };

    // the shear block, e_rc in row r and column c: the array is column major, so e12, the row of
    // the first shear component and the column of the second, sits at Count * 2 + 1
    const Real<Cfg> e11 = eta(Count * 1 + 1);
    const Real<Cfg> e12 = eta(Count * 2 + 1);
    const Real<Cfg> e21 = eta(Count * 1 + 2);
    const Real<Cfg> e22 = eta(Count * 2 + 2);

    // adjugate of (S * I + V * eta_ss), applied to tau0
    const Real<Cfg> u1 = (strength + slipRate * e22) * t1 - slipRate * e12 * t2;
    const Real<Cfg> u2 = -slipRate * e21 * t1 + (strength + slipRate * e11) * t2;

    const Real<Cfg> umag = misc::magnitude(u1, u2);
    if (umag > 0) {
      const Real<Cfg> inv = static_cast<Real<Cfg>>(1.0) / umag;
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
 * result reduces to V = (|tau0| - strength) / eta. Where the impedance belongs to the node, eta is
 * the one faultStresses keeps at the point (see etaEntry).
 *
 * The solution goes out through a reference, not as the return value: NVHPC (24.9 and 26.9 alike)
 * does not inline this function into the `omp simd` loop of the CPU friction law, and in such a
 * loop, it compiles a call that returns a struct with default member initializers in memory as if
 * the call never wrote the struct -- it drops the call, and what the loop computes from the struct
 * comes out as zero or NaN.
 */
template <typename Cfg, Executor Exec>
SEISSOL_HOSTDEVICE inline void solveSlipRate(const ImpedancesAndEta<Cfg>& impAndEta,
                                             const ImpedanceMatrices<Cfg>& impedanceMatrices,
                                             const FaultStresses<Cfg, Exec>& faultStresses,
                                             std::size_t point,
                                             Real<Cfg> traction1,
                                             Real<Cfg> traction2,
                                             Real<Cfg> tractionMagnitude,
                                             Real<Cfg> strength,
                                             Real<Cfg> strengthSlope,
                                             SlipRateSolution<Cfg>& solution) {
  const Real<Cfg> invAbsolute = (tractionMagnitude > 0)
                                    ? static_cast<Real<Cfg>>(1.0) / tractionMagnitude
                                    : static_cast<Real<Cfg>>(0.0);
  // Only a coupled impedance changes them below, which the check does not see in the others.
  // NOLINTBEGIN(misc-const-correctness)
  Real<Cfg> n1 = traction1 * invAbsolute;
  Real<Cfg> n2 = traction2 * invAbsolute;
  Real<Cfg> projectedTraction = tractionMagnitude;
  Real<Cfg> eta = projectEta(
      impAndEta, impedanceMatrices, faultStresses, point, traction1, traction2, tractionMagnitude);
  Real<Cfg> etaNormal = projectEtaNormal(
      impAndEta, impedanceMatrices, faultStresses, point, traction1, traction2, tractionMagnitude);
  // NOLINTEND(misc-const-correctness)
  Real<Cfg> slipRate{};
  Real<Cfg> etaEff{};

  // the slip rate along (n1, n2): S(V) = S0 + slope * c * V is exact, so the closed form survives
  const auto solveAlongDirection = [&] {
    etaEff = eta + strengthSlope * etaNormal;
    // a pathologically large coupling must never flip the sign of the divisor
    etaEff = (etaEff > 0) ? etaEff : eta;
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
                                              faultStresses,
                                              point,
                                              localStrength,
                                              slipRate,
                                              traction1,
                                              traction2,
                                              tractionMagnitude);
    n1 = d1;
    n2 = d2;
    projectedTraction = n1 * traction1 + n2 * traction2;
    eta = projectEta(
        impAndEta, impedanceMatrices, faultStresses, point, n1, n2, static_cast<Real<Cfg>>(1.0));
    etaNormal = projectEtaNormal(
        impAndEta, impedanceMatrices, faultStresses, point, n1, n2, static_cast<Real<Cfg>>(1.0));
    solveAlongDirection();
  }

  solution = {slipRate, n1, n2, projectedTraction, etaEff};
}

} // namespace seissol::dr::friction_law::common

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_
