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
#include "Core/Common/MultipleSimulations.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"

#include <cmath>
#include <limits>
#include <type_traits>

/**
 * Contains common functions required both for CPU and GPU impl.
 * of Dynamic Rupture solvers. The functions placed in
 * this class definition (of the header file) result
 * in the function inlining required for GPU impl.
 */
namespace seissol::dr::friction_law::common {

template <uint32_t StartT, uint32_t EndT, uint32_t StepT>
struct ForLoopRange {
  static constexpr uint32_t Start{StartT};
  static constexpr uint32_t End{EndT};
  static constexpr uint32_t Step{StepT};
  static constexpr uint32_t Size{EndT - StartT};
};

enum class RangeType { CPU, GPU };

template <RangeType Type>
struct NumPoints {
  private:
  using CpuRange = ForLoopRange<0, dr::misc::NumPaddedPoints, 1>;
  using GpuRange = ForLoopRange<0, 1, 1>;

  public:
  // Range::Start is 0, and Range::End is seissol::misc::NumPaddedPoints for CPU
  using Range = std::conditional_t<Type == RangeType::CPU, CpuRange, GpuRange>;
};

template <RangeType Type>
struct QInterpolated {
  private:
  using CpuRange = ForLoopRange<0, tensor::QInterpolated::size(), 1>;
  using GpuRange = ForLoopRange<0, tensor::QInterpolated::size(), misc::NumPaddedPoints>;

  public:
  using Range = std::conditional_t<Type == RangeType::CPU, CpuRange, GpuRange>;
};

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

template <Executor Executor>
struct VariableIndexing;

template <>
struct VariableIndexing<Executor::Host> {
  static constexpr real& index(real (&data)[misc::NumPaddedPoints], int i) { return data[i]; }

  static constexpr real index(const real (&data)[misc::NumPaddedPoints], int i) { return data[i]; }

  static constexpr real& index(real*& data, int i) { return data[i]; }

  static constexpr real index(const real*& data, int i) { return data[i]; }
};

template <>
struct VariableIndexing<Executor::Device> {
  static constexpr real& index(real& data, int /*i*/) { return data; }

  static constexpr real index(const real& data, int /*i*/) { return data; }
};

/**
 * Calculate traction and normal stress at the interface of a face.
 * Using equations (A2) from Pelties et al. 2014
 * Definiton of eta and impedance Z are found in Carsten Uphoff's dissertation on page 47 and in
 * equation (4.51) respectively.
 * Only handles a single timestep
 *
 * @param[out] faultStresses contains normalStress, traction1, traction2
 *             at the 2d face quadrature nodes evaluated at the selected time
 *             quadrature point
 * @param[in] impAndEta contains eta and impedance values
 * @param[in] impedanceMatrices contains impedance and eta values, in the poroelastic case, these
 * are non-diagonal matrices
 * @param[in] qInterpolatedPlus a plus side dofs interpolated at time sub-intervals
 * @param[in] qInterpolatedMinus a minus side dofs interpolated at time sub-intervals
 * @param[in] step the timestep to handle
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void precomputeStressFromQInterpolated(
    FaultStresses<RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const ImpedancesAndEta& __restrict impAndEta,
    [[maybe_unused]] const ImpedanceMatrices& __restrict impedanceMatrices,
    [[maybe_unused]] const NodalImpedanceParameters* __restrict nodalImpedanceParams,
    const real qInterpolatedPlus[misc::TimeSteps][tensor::QInterpolated::size()],
    const real qInterpolatedMinus[misc::TimeSteps][tensor::QInterpolated::size()],
    real etaPDamp,
    uint32_t step,
    uint32_t startLoopIndex = 0) {
  static_assert(tensor::QInterpolated::Shape[seissol::multisim::BasisFunctionDimension] ==
                    tensor::resample::Shape[0],
                "Different number of quadrature points?");

  const auto o = step;

  using QInterpolatedShapeT = const real(*__restrict)[misc::NumQuantities][misc::NumPaddedPoints];
  const auto* __restrict qIPlus = (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus));
  const auto* __restrict qIMinus = (reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus));

  if constexpr (model::MaterialT::Type == model::MaterialType::Elastic ||
                model::MaterialT::Type == model::MaterialType::Viscoelastic) {
    using Indexing = VariableIndexing<RangeExecutor<Type>::Exec>;

    using namespace dr::misc::quantity_indices;

    using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      auto i{startLoopIndex + index};

      const auto invZp = impAndEta.invZp;
      const auto invZs = impAndEta.invZs;
      const auto invZpNeig = impAndEta.invZpNeig;
      const auto invZsNeig = impAndEta.invZsNeig;
      const auto etaS = impAndEta.etaS;
      const auto etaP = impAndEta.etaP * etaPDamp;

      Indexing::index(faultStresses.normalStress, i) =
          etaP * (qIMinus[o][U][i] - qIPlus[o][U][i] + qIPlus[o][N][i] * invZp +
                  qIMinus[o][N][i] * invZpNeig);

      Indexing::index(faultStresses.traction1, i) =
          etaS * (qIMinus[o][V][i] - qIPlus[o][V][i] + qIPlus[o][T1][i] * invZs +
                  qIMinus[o][T1][i] * invZsNeig);

      Indexing::index(faultStresses.traction2, i) =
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

    using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      auto i{startLoopIndex + index};

      constexpr uint32_t Count = model::MaterialT::Type == model::MaterialType::Poroelastic ? 4 : 3;

      // Compute Theta from eq (4.53) in Carsten's thesis

      real velDiff[Count]{};
      velDiff[0] = qIMinus[o][U][i] - qIPlus[o][U][i];
      velDiff[1] = qIMinus[o][V][i] - qIPlus[o][V][i];
      velDiff[2] = qIMinus[o][W][i] - qIPlus[o][W][i];

      // The three matrices the Riemann problem reads. Where the moduli belong
      // to the material they were assembled once for the whole face; where
      // they follow the state they belong to this node and this instant, and
      // are kept with the stresses so that the way back and the energy read
      // the same ones.
      const real* __restrict admittance = impedanceMatrices.impedance;
      const real* __restrict admittanceNeig = impedanceMatrices.impedanceNeig;
      const real* __restrict etaMatrix = impedanceMatrices.eta;
      [[maybe_unused]] real nodalPlus[9];
      [[maybe_unused]] real nodalMinus[9];
      [[maybe_unused]] real nodalEta[9];
      [[maybe_unused]] real nodalLateral[9];
      if constexpr (model::MaterialT::Type == model::MaterialType::Damage) {
        const auto gather = [&](const auto* side, real* into) {
          into[0] = side[o][EXX][i];
          into[1] = side[o][EYY][i];
          into[2] = side[o][EZZ][i];
          into[3] = side[o][EXY][i];
          into[4] = side[o][EYZ][i];
          into[5] = side[o][EXZ][i];
        };
        real strainPlus[6];
        real strainMinus[6];
        gather(qIPlus, strainPlus);
        gather(qIMinus, strainMinus);
        dr::nodalAdmittance(*nodalImpedanceParams,
                            qIPlus[o][ALPHA][i],
                            qIPlus[o][BREAKAGE][i],
                            strainPlus,
                            qIMinus[o][ALPHA][i],
                            qIMinus[o][BREAKAGE][i],
                            strainMinus,
                            nodalPlus,
                            nodalMinus,
                            nodalEta,
                            nodalLateral);
        for (std::uint32_t k = 0; k < 9; ++k) {
          VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.admittance[k], i) =
              nodalPlus[k];
          VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.admittanceNeig[k], i) =
              nodalMinus[k];
          VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.eta[k], i) = nodalEta[k];
          VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.lateralStress[k], i) =
              nodalLateral[k];
        }
        admittance = nodalPlus;
        admittanceNeig = nodalMinus;
        etaMatrix = nodalEta;
      }

      real strP[Count]{};
      real strM[Count]{};
      const auto rowCompute = [&](auto linear, auto qindex) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          strP[j] += admittance[linear * Count + j] * qIPlus[o][qindex][i];
          strM[j] += admittanceNeig[linear * Count + j] * qIMinus[o][qindex][i];
        }
      };
      rowCompute(0, N);
      rowCompute(1, T1);
      rowCompute(2, T2);

      if constexpr (model::MaterialT::Type == model::MaterialType::Poroelastic) {
        velDiff[3] = qIMinus[o][FU][i] - qIPlus[o][FU][i];
        rowCompute(3, FP);
      }

      real res[Count]{};
#pragma unroll
      for (std::uint32_t k = 0; k < Count; ++k) {
#pragma unroll
        for (std::uint32_t j = 0; j < Count; ++j) {
          res[j] += etaMatrix[k * Count + j] * (velDiff[k] + strP[k] + strM[k]);
        }
      }

      VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.normalStress, i) =
          res[0] * etaPDamp;
      VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.traction1, i) = res[1];
      VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.traction2, i) = res[2];
      if constexpr (model::MaterialT::Type == model::MaterialType::Poroelastic) {
        VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.fluidPressure, i) = res[3];
      }
    }
  }
}

/**
 * Seeds the post-solve tractions with the trial ("stick") state.
 *
 * At the moment this only concerns the fault-normal stress: for every impedance that is block
 * diagonal in the fault-normal direction versus the two tangential ones -- i.e. wherever
 * CoupledImpedance does not hold -- a frictional interface with no opening leaves the normal stress
 * at its trial value, so the friction laws never touch it. Seeding it here keeps those friction
 * laws free of boilerplate and makes postcomputeImposedStateFromNewStress read a single,
 * well-defined source.
 *
 * @param[in] faultStresses trial stresses from precomputeStressFromQInterpolated
 * @param[out] tractionResults
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void initializeTractionResults(
    const FaultStresses<RangeExecutor<Type>::Exec>& __restrict faultStresses,
    TractionResults<RangeExecutor<Type>::Exec>& __restrict tractionResults,
    uint32_t startIndex = 0) {
  using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    VariableIndexing<RangeExecutor<Type>::Exec>::index(tractionResults.normalStress, i) =
        VariableIndexing<RangeExecutor<Type>::Exec>::index(faultStresses.normalStress, i);
  }
}

/**
 * Integrate over all Time points with the time weights and calculate the traction for each side
 * according to Carsten Uphoff Thesis: EQ.: 4.60
 *
 * @param[inout] state
 * @param[in] faultStresses
 * @param[in] tractionResults
 * @param[in] impAndEta
 * @param[in] impedancenceMatrices
 * @param[in] qInterpolatedPlus
 * @param[in] qInterpolatedMinus
 * @param[in] step
 * @param[in] weight
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void postcomputeImposedStateFromNewStress(
    ImposedState<RangeExecutor<Type>::Exec>& __restrict state,
    [[maybe_unused]] const FaultStresses<RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const TractionResults<RangeExecutor<Type>::Exec>& __restrict tractionResults,
    const ImpedancesAndEta& __restrict impAndEta,
    [[maybe_unused]] const ImpedanceMatrices& __restrict impedanceMatrices,
    const real qInterpolatedPlus[misc::TimeSteps][tensor::QInterpolated::size()],
    const real qInterpolatedMinus[misc::TimeSteps][tensor::QInterpolated::size()],
    uint32_t step,
    real weight,
    uint32_t startIndex = 0) {

  using NumPointsRange = typename NumPoints<Type>::Range;

  const auto o = step;

  using Acc = VariableIndexing<RangeExecutor<Type>::Exec>;

  using QInterpolatedShapeT = const real(*__restrict)[misc::NumQuantities][misc::NumPaddedPoints];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  if constexpr (model::MaterialT::Type == model::MaterialType::Elastic ||
                model::MaterialT::Type == model::MaterialType::Viscoelastic) {
    using namespace dr::misc::quantity_indices;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
         index += NumPointsRange::Step) {
      auto i{startIndex + index};

      const auto invZp = impAndEta.invZp;
      const auto invZs = impAndEta.invZs;
      const auto invZpNeig = impAndEta.invZpNeig;
      const auto invZsNeig = impAndEta.invZsNeig;

      const auto normalStress = Acc::index(tractionResults.normalStress, i);
      const auto traction1 = Acc::index(tractionResults.traction1, i);
      const auto traction2 = Acc::index(tractionResults.traction2, i);

      Acc::index(state.minus[N], i) += weight * normalStress;
      Acc::index(state.minus[T1], i) += weight * traction1;
      Acc::index(state.minus[T2], i) += weight * traction2;
      Acc::index(state.minus[U], i) +=
          weight * (qIMinus[o][U][i] - invZpNeig * (normalStress - qIMinus[o][N][i]));
      Acc::index(state.minus[V], i) +=
          weight * (qIMinus[o][V][i] - invZsNeig * (traction1 - qIMinus[o][T1][i]));
      Acc::index(state.minus[W], i) +=
          weight * (qIMinus[o][W][i] - invZsNeig * (traction2 - qIMinus[o][T2][i]));

      Acc::index(state.plus[N], i) += weight * normalStress;
      Acc::index(state.plus[T1], i) += weight * traction1;
      Acc::index(state.plus[T2], i) += weight * traction2;
      Acc::index(state.plus[U], i) +=
          weight * (qIPlus[o][U][i] + invZp * (normalStress - qIPlus[o][N][i]));
      Acc::index(state.plus[V], i) +=
          weight * (qIPlus[o][V][i] + invZs * (traction1 - qIPlus[o][T1][i]));
      Acc::index(state.plus[W], i) +=
          weight * (qIPlus[o][W][i] + invZs * (traction2 - qIPlus[o][T2][i]));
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

      const auto normalStress = Acc::index(tractionResults.normalStress, i);
      const auto traction1 = Acc::index(tractionResults.traction1, i);
      const auto traction2 = Acc::index(tractionResults.traction2, i);
      const auto fluidPressure = Acc::index(faultStresses.fluidPressure, i);

      const auto handleSide = [&](auto& imposedState, const auto& qI, const auto& mZ, real sign) {
        constexpr std::uint32_t Count =
            model::MaterialT::Type == model::MaterialType::Poroelastic ? 4 : 3;

        Acc::index(imposedState[N], i) += weight * normalStress;
        Acc::index(imposedState[T1], i) += weight * traction1;
        Acc::index(imposedState[T2], i) += weight * traction2;

        real diff[Count]{};
        diff[0] = (normalStress - qI[o][N][i]) * sign;
        diff[1] = (traction1 - qI[o][T1][i]) * sign;
        diff[2] = (traction2 - qI[o][T2][i]) * sign;

        if constexpr (model::MaterialT::Type == model::MaterialType::Poroelastic) {
          Acc::index(imposedState[FP], i) += weight * fluidPressure;
          diff[3] = (fluidPressure - qI[o][FP][i]) * sign;
        }

        const auto handleEntry = [&](auto linear, auto qindex) {
          real acc = 0;
#pragma unroll
          for (std::uint32_t k = 0; k < Count; ++k) {
            acc += mZ[Count * k + linear] * diff[k];
          }
          Acc::index(imposedState[qindex], i) += weight * (qI[o][qindex][i] + acc);
        };

        handleEntry(0, U);
        handleEntry(1, V);
        handleEntry(2, W);
        if constexpr (model::MaterialT::Type == model::MaterialType::Poroelastic) {
          handleEntry(3, FU);
        }
      };

      // Where the impedance belongs to a node it was formed in the
      // precomputation and kept with the stresses; a friction law has no way
      // back to the state it came from.
      if constexpr (model::MaterialT::Type == model::MaterialType::Damage) {
        real nodalPlus[9];
        real nodalMinus[9];
        for (std::uint32_t k = 0; k < 9; ++k) {
          nodalPlus[k] = Acc::index(faultStresses.admittance[k], i);
          nodalMinus[k] = Acc::index(faultStresses.admittanceNeig[k], i);
        }
        handleSide(state.minus, qIMinus, nodalMinus, -1);
        handleSide(state.plus, qIPlus, nodalPlus, 1);
      } else {
        handleSide(state.minus, qIMinus, impedanceMatrices.impedanceNeig, -1);
        handleSide(state.plus, qIPlus, impedanceMatrices.impedance, 1);
      }
    }
  }
}

/**
 * Store the imposed state to memory. (and potentially run some last accumulation steps)
 *
 * @param[in] state
 * @param[out] imposedStatePlus
 * @param[out] imposedStateMinus
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    finalizeImposedState(const ImposedState<RangeExecutor<Type>::Exec>& __restrict state,
                         real imposedStatePlus[tensor::QInterpolated::size()],
                         real imposedStateMinus[tensor::QInterpolated::size()],
                         uint32_t startIndex = 0) {

  using NumPointsRange = typename NumPoints<Type>::Range;

  using ImposedStateShapeT = real(*__restrict)[misc::NumPaddedPoints];
  auto* __restrict imposedStateP = reinterpret_cast<ImposedStateShapeT>(imposedStatePlus);
  auto* __restrict imposedStateM = reinterpret_cast<ImposedStateShapeT>(imposedStateMinus);

  for (auto index = NumPointsRange::Start; index < NumPointsRange::End;
       index += NumPointsRange::Step) {
    auto i{startIndex + index};
#pragma unroll
    for (std::uint32_t q = 0; q < dr::misc::NumQuantities; ++q) {
      imposedStateM[q][i] = VariableIndexing<RangeExecutor<Type>::Exec>::index(state.minus[q], i);
      imposedStateP[q][i] = VariableIndexing<RangeExecutor<Type>::Exec>::index(state.plus[q], i);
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
 * @param[out] initialStress
 * @param[in] stressSourceInFaultCS the stress of every source of this face
 * @param[in] stressSourcePressure
 * @param[in] stressSourceOnset the onset of every source of this face, per point
 * @param[in] stressSourceRiseTime the rise time of every source of this face, per point
 * @param[in] sourceCount
 * @param[in] fullUpdateTime
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    computeInitialStress(FaultStresses<RangeExecutor<Type>::Exec>& __restrict initialStress,
                         const real (*__restrict stressSourceInFaultCS)[6][misc::NumPaddedPoints],
                         const real (*__restrict stressSourcePressure)[misc::NumPaddedPoints],
                         const real (*__restrict stressSourceOnset)[misc::NumPaddedPoints],
                         const real (*__restrict stressSourceRiseTime)[misc::NumPaddedPoints],
                         std::uint32_t sourceCount,
                         real fullUpdateTime,
                         uint32_t startIndex = 0) {
  constexpr auto Exec = RangeExecutor<Type>::Exec;
  using Range = typename NumPoints<Type>::Range;

  // the components of the stress tensor which take part in the fault-normal Riemann problem
  constexpr std::size_t NormalIndex = 0;
  constexpr std::size_t Traction1Index = 3;
  constexpr std::size_t Traction2Index = 5;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    const auto i{startIndex + index};
    VariableIndexing<Exec>::index(initialStress.normalStress, i) = static_cast<real>(0.0);
    VariableIndexing<Exec>::index(initialStress.traction1, i) = static_cast<real>(0.0);
    VariableIndexing<Exec>::index(initialStress.traction2, i) = static_cast<real>(0.0);
    VariableIndexing<Exec>::index(initialStress.fluidPressure, i) = static_cast<real>(0.0);
  }

  for (std::uint32_t source = 0; source < sourceCount; ++source) {
#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i{startIndex + index};
      const real fraction = stressSourceFraction(
          fullUpdateTime, stressSourceRiseTime[source][i], stressSourceOnset[source][i]);
      VariableIndexing<Exec>::index(initialStress.normalStress, i) +=
          stressSourceInFaultCS[source][NormalIndex][i] * fraction;
      VariableIndexing<Exec>::index(initialStress.traction1, i) +=
          stressSourceInFaultCS[source][Traction1Index][i] * fraction;
      VariableIndexing<Exec>::index(initialStress.traction2, i) +=
          stressSourceInFaultCS[source][Traction2Index][i] * fraction;
      VariableIndexing<Exec>::index(initialStress.fluidPressure, i) +=
          stressSourcePressure[source][i] * fraction;
    }
  }
}

/**
 * output rupture front, saves update time of the rupture front
 * rupture front is the first registered change in slip rates that exceeds 0.001
 *
 * param[in,out] ruptureTimePending
 * param[out] ruptureTime
 * param[in] slipRateMagnitude
 * param[in] fullUpdateTime
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    // See https://github.com/llvm/llvm-project/issues/60163
    // NOLINTNEXTLINE
    saveRuptureFrontOutput(bool ruptureTimePending[misc::NumPaddedPoints],
                           // See https://github.com/llvm/llvm-project/issues/60163
                           // NOLINTNEXTLINE
                           real ruptureTime[misc::NumPaddedPoints],
                           const real slipRateMagnitude[misc::NumPaddedPoints],
                           real fullUpdateTime,
                           uint32_t startIndex = 0) {

  using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    auto pointIndex{startIndex + index};
    constexpr real RuptureFrontThreshold = 0.001;
    if (ruptureTimePending[pointIndex] && slipRateMagnitude[pointIndex] > RuptureFrontThreshold) {
      ruptureTime[pointIndex] = fullUpdateTime;
      ruptureTimePending[pointIndex] = false;
    }
  }
}

/**
 * Save the maximal computed slip rate magnitude in peakSlipRate
 *
 * param[in] slipRateMagnitude
 * param[in, out] peakSlipRate
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    savePeakSlipRateOutput(const real slipRateMagnitude[misc::NumPaddedPoints],
                           // See https://github.com/llvm/llvm-project/issues/60163
                           // NOLINTNEXTLINE
                           real peakSlipRate[misc::NumPaddedPoints],
                           uint32_t startIndex = 0) {

  using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    auto pointIndex{startIndex + index};
    peakSlipRate[pointIndex] = std::max(peakSlipRate[pointIndex], slipRateMagnitude[pointIndex]);
  }
}
/**
 * update timeSinceSlipRateBelowThreshold (used in Abort Criteria)
 *
 * param[in] slipRateMagnitude
 * param[in] ruptureTimePending
 * param[in, out] timeSinceSlipRateBelowThreshold
 * param[in] dt
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    updateTimeSinceSlipRateBelowThreshold(const real slipRateMagnitude[misc::NumPaddedPoints],
                                          const bool ruptureTimePending[misc::NumPaddedPoints],
                                          // See https://github.com/llvm/llvm-project/issues/60163
                                          // NOLINTNEXTLINE
                                          DREnergyOutput& __restrict energyData,
                                          const real dt,
                                          const real slipRateThreshold,
                                          uint32_t startIndex = 0) {

  using Range = typename NumPoints<Type>::Range;
  auto* timeSinceSlipRateBelowThreshold = energyData.timeSinceSlipRateBelowThreshold;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    auto pointIndex{startIndex + index};
    if (not ruptureTimePending[pointIndex]) {
      if (slipRateMagnitude[pointIndex] < slipRateThreshold) {
        timeSinceSlipRateBelowThreshold[pointIndex] += dt;
      } else {
        timeSinceSlipRateBelowThreshold[pointIndex] = 0;
      }
    } else {
      timeSinceSlipRateBelowThreshold[pointIndex] = std::numeric_limits<real>::infinity();
    }
  }
}
/**
 * Adds the work the fault traction does along the slip of one timestep to the frictional energy.
 *
 * The traction is the one both sides interpolate, weighted the way the Riemann problem weighs
 * them: tau* = b+ tau+ + b- tau-, b+- = eta Y+-. Where the impedance belongs to the face, the
 * weights are its own. Where it belongs to the node, they come from the matrices the
 * precomputation of this timestep kept with the stresses -- which is why this runs inside the loop
 * over the timesteps, while those matrices are there.
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void computeFrictionEnergy(
    DREnergyOutput& __restrict energyData,
    [[maybe_unused]] const FaultStresses<RangeExecutor<Type>::Exec>& __restrict faultStresses,
    const real qInterpolatedPlus[misc::TimeSteps][tensor::QInterpolated::size()],
    const real qInterpolatedMinus[misc::TimeSteps][tensor::QInterpolated::size()],
    const ImpedancesAndEta& __restrict impAndEta,
    real timeWeight,
    const real spaceWeights[seissol::kernels::NumSpaceQuadraturePoints],
    const DRGodunovData& __restrict godunovData,
    uint32_t step,
    size_t startIndex = 0) {

  auto* frictionalEnergy = energyData.frictionalEnergy;
  const real doubledSurfaceAreaN = -static_cast<real>(godunovData.doubledSurfaceArea);
  const auto o = step;

  using QInterpolatedShapeT = const real(*)[misc::NumQuantities][misc::NumPaddedPoints];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  using namespace dr::misc::quantity_indices;

  real bPlus11{};
  real bPlus12{};
  real bPlus21{};
  real bPlus22{};
  real bMinus11{};
  real bMinus12{};
  real bMinus21{};
  real bMinus22{};
  // the fault-normal column: with an anisotropic impedance the normal traction contributes to the
  // interpolated *shear* traction as well
  real bPlus10{};
  real bPlus20{};
  real bMinus10{};
  real bMinus20{};

  if constexpr (model::MaterialT::Type == model::MaterialType::Anisotropic) {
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

  using Range = typename NumPoints<Type>::Range;

#ifndef ACL_DEVICE
#pragma omp simd
#endif
  for (size_t index = Range::Start; index < Range::End; index += Range::Step) {

    const size_t i{startIndex + index}; // startIndex is always 0 for CPU

    const real interpolatedSlipRate2 = qIMinus[o][V][i] - qIPlus[o][V][i];
    const real interpolatedSlipRate3 = qIMinus[o][W][i] - qIPlus[o][W][i];

    const auto qIPlusN = qIPlus[o][N][i];
    const auto qIPlusT1 = qIPlus[o][T1][i];
    const auto qIPlusT2 = qIPlus[o][T2][i];
    const auto qIMinusN = qIMinus[o][N][i];
    const auto qIMinusT1 = qIMinus[o][T1][i];
    const auto qIMinusT2 = qIMinus[o][T2][i];

    real interpolatedTraction12{};
    real interpolatedTraction13{};
    if constexpr (NodalImpedance) {
      using Indexing = VariableIndexing<RangeExecutor<Type>::Exec>;
      real admittancePlus[9];
      real admittanceMinus[9];
      real eta[9];
#pragma unroll
      for (std::uint32_t k = 0; k < 9; ++k) {
        admittancePlus[k] = Indexing::index(faultStresses.admittance[k], i);
        admittanceMinus[k] = Indexing::index(faultStresses.admittanceNeig[k], i);
        eta[k] = Indexing::index(faultStresses.eta[k], i);
      }
      const real tractionPlus[3] = {qIPlusN, qIPlusT1, qIPlusT2};
      const real tractionMinus[3] = {qIMinusN, qIMinusT1, qIMinusT2};
      real traction[3];
      interpolatedTraction(
          admittancePlus, admittanceMinus, eta, tractionPlus, tractionMinus, traction);
      interpolatedTraction12 = traction[1];
      interpolatedTraction13 = traction[2];
    } else {
      // tau* = b+ tau+ + b- tau-, i.e. b+ pairs with the *plus* side -- matching the
      // computeTractionInterpolated kernel in EnergyOutput, which contracts tractionPlusMatrix
      // with QInterpolatedPlus. Only relevant for a bimaterial interface, where b+ != b-.
      interpolatedTraction12 = bPlus10 * qIPlusN + bPlus11 * qIPlusT1 + bPlus12 * qIPlusT2 +
                               bMinus10 * qIMinusN + bMinus11 * qIMinusT1 + bMinus12 * qIMinusT2;
      interpolatedTraction13 = bPlus20 * qIPlusN + bPlus21 * qIPlusT1 + bPlus22 * qIPlusT2 +
                               bMinus20 * qIMinusN + bMinus21 * qIMinusT1 + bMinus22 * qIMinusT2;
    }

    const auto spaceWeight = spaceWeights[i / multisim::NumSimulations];
    const auto weight = timeWeight * spaceWeight * doubledSurfaceAreaN;
    frictionalEnergy[i] += weight * (interpolatedTraction12 * interpolatedSlipRate2 +
                                     interpolatedTraction13 * interpolatedSlipRate3);
  }
}

/**
 * Accumulates the slip of a whole step, as a vector and as a magnitude, for the energy output.
 */
template <RangeType Type = RangeType::CPU>
SEISSOL_HOSTDEVICE inline void
    accumulateSlip(DREnergyOutput& __restrict energyData,
                   const real qInterpolatedPlus[misc::TimeSteps][tensor::QInterpolated::size()],
                   const real qInterpolatedMinus[misc::TimeSteps][tensor::QInterpolated::size()],
                   const real timeWeights[misc::TimeSteps],
                   const real slipRateMagnitude[misc::NumPaddedPoints],
                   const bool energiesFromAcrossFaultVelocities,
                   size_t startIndex = 0) {

  auto* slip = reinterpret_cast<real(*)[misc::NumPaddedPoints]>(energyData.slip);
  auto* accumulatedSlip = energyData.accumulatedSlip;

  using QInterpolatedShapeT = const real(*)[misc::NumQuantities][misc::NumPaddedPoints];
  const auto* __restrict qIPlus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedPlus);
  const auto* __restrict qIMinus = reinterpret_cast<QInterpolatedShapeT>(qInterpolatedMinus);

  using namespace dr::misc::quantity_indices;

  using Range = typename NumPoints<Type>::Range;
  real localAccumulatedSlip[Range::Size]{};
  real localSlip[3][Range::Size]{};

  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    auto i{startIndex + index};
    localAccumulatedSlip[index] = accumulatedSlip[i];
#pragma unroll
    for (uint32_t d = 0; d < 3; ++d) {
      localSlip[d][index] = slip[d][i];
    }
  }

  for (size_t o = 0; o < misc::TimeSteps; ++o) {
    const auto timeWeight = timeWeights[o];

#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (size_t index = Range::Start; index < Range::End; index += Range::Step) {

      const size_t i{startIndex + index}; // startIndex is always 0 for CPU

      const real interpolatedSlipRate1 = qIMinus[o][U][i] - qIPlus[o][U][i];
      const real interpolatedSlipRate2 = qIMinus[o][V][i] - qIPlus[o][V][i];
      const real interpolatedSlipRate3 = qIMinus[o][W][i] - qIPlus[o][W][i];

      if (energiesFromAcrossFaultVelocities) {
        const real interpolatedSlipRateMagnitude =
            misc::magnitude(interpolatedSlipRate1, interpolatedSlipRate2, interpolatedSlipRate3);

        localAccumulatedSlip[index] += timeWeight * interpolatedSlipRateMagnitude;
      } else {
        // we use slipRateMagnitude (computed from slipRate1 and slipRate2 in the friction law)
        // instead of computing the slip rate magnitude from the differences in velocities
        // calculated above (magnitude of the vector (slipRateMagnitudei)). The moment magnitude
        // based on (slipRateMagnitudei) is typically non zero at the end of the earthquake
        // (probably because it incorporates the velocity discontinuities inherent of DG methods,
        // including the contributions of fault normal velocity discontinuity)
        localAccumulatedSlip[index] += timeWeight * slipRateMagnitude[i];
      }

      localSlip[0][index] += timeWeight * interpolatedSlipRate1;
      localSlip[1][index] += timeWeight * interpolatedSlipRate2;
      localSlip[2][index] += timeWeight * interpolatedSlipRate3;
    }
  }

  for (auto index = Range::Start; index < Range::End; index += Range::Step) {
    auto i{startIndex + index};
    accumulatedSlip[i] = localAccumulatedSlip[index];
#pragma unroll
    for (uint32_t d = 0; d < 3; ++d) {
      slip[d][i] = localSlip[d][index];
    }
  }
}

/**
  Entry `entry` of eta -- dense and column major, eta[col * 3 + row] -- wherever the material keeps
  it. An anisotropic face assembled its own once; where the impedance belongs to the node it was
  formed in the precomputation, from the state that was there, and kept with the stresses, since a
  friction law has no way back to that state. Only read where the impedance couples the modes of a
  face, and the matrix is 3x3 there: no such material carries a fluid pressure.
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline real etaEntry([[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
                                        [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
                                        [[maybe_unused]] uint32_t index,
                                        std::uint32_t entry) {
  if constexpr (NodalImpedance) {
    return VariableIndexing<Exec>::index(faultStresses.eta[entry], index);
  } else {
    return impedanceMatrices.eta[entry];
  }
}

/**
  Projection of eta onto the slip direction n = (t1, t2) / tmag, the shear block taken as a
  quadratic form. The scalar eta_s wherever the impedance does not couple the modes of a face.

  Returns {etaProj, invEtaProj}
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline std::pair<real, real>
    projectEta(const ImpedancesAndEta& impAndEta,
               [[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
               [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
               [[maybe_unused]] uint32_t index,
               [[maybe_unused]] real t1,
               [[maybe_unused]] real t2,
               [[maybe_unused]] real tmag) {
  if constexpr (CoupledImpedance) {
    constexpr std::uint32_t Count = 3;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry(impedanceMatrices, faultStresses, index, entry);
    };

    const real n1 = (tmag > 0) ? (t1 / tmag) : static_cast<real>(1.0);
    const real n2 = (tmag > 0) ? (t2 / tmag) : static_cast<real>(0.0);

    const real etaProj = eta(Count * 1 + 1) * n1 * n1 + eta(Count * 1 + 2) * n1 * n2 +
                         eta(Count * 2 + 1) * n2 * n1 + eta(Count * 2 + 2) * n2 * n2;

    return {etaProj, static_cast<real>(1.0) / etaProj};
  } else {
    return {impAndEta.etaS, impAndEta.invEtaS};
  }
}

/**
  Normal/shear coupling of the impedance.

  Returns the coefficient

    c = (eta * n)_n = eta_ns * n1 + eta_nd * n2

  for the unit shear direction n = (t1, t2) / tmag. With it, the fault-normal stress after the
  friction solve is

    sigma(V) = sigma_stick - V * c,

  i.e. shear slip changes the normal stress whenever eta is not block diagonal in the fault-normal
  direction. c is identically zero wherever the impedance does not couple the modes of a face, so
  the whole correction disappears there.
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline real
    projectEtaNormal([[maybe_unused]] const ImpedancesAndEta& impAndEta,
                     [[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
                     [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
                     [[maybe_unused]] uint32_t index,
                     [[maybe_unused]] real t1,
                     [[maybe_unused]] real t2,
                     [[maybe_unused]] real tmag) {
  if constexpr (CoupledImpedance) {
    constexpr std::uint32_t Count = 3;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry(impedanceMatrices, faultStresses, index, entry);
    };

    const real n1 = (tmag > 0) ? (t1 / tmag) : static_cast<real>(1.0);
    const real n2 = (tmag > 0) ? (t2 / tmag) : static_cast<real>(0.0);

    return eta(Count * 1 + 0) * n1 + eta(Count * 2 + 0) * n2;
  } else {
    return static_cast<real>(0.0);
  }
}

/**
  The shear components of eta * (0, v1, v2), the traction a slip rate takes off the trial one.
  eta_s * v wherever the impedance does not couple the modes of a face.

  Returns a 2-element vector
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline std::pair<real, real>
    matmulEta(const ImpedancesAndEta& impAndEta,
              [[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
              [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
              [[maybe_unused]] uint32_t index,
              real v1,
              real v2) {
  if constexpr (CoupledImpedance) {
    constexpr std::uint32_t Count = 3;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry(impedanceMatrices, faultStresses, index, entry);
    };

    const real w1 = eta(Count * 1 + 1) * v1 + eta(Count * 2 + 1) * v2;
    const real w2 = eta(Count * 1 + 2) * v1 + eta(Count * 2 + 2) * v2;

    return {w1, w2};
  } else {
    return {impAndEta.etaS * v1, impAndEta.etaS * v2};
  }
}

/**
  Normal/shear coupling of the impedance, for a known slip rate vector.

  Returns the fault-normal component of eta * (0, v1, v2), i.e.

    (eta * v)_n = eta_ns * v1 + eta_nd * v2,

  so that the fault-normal traction after the solve is sigma = sigma_stick - (eta * v)_n. This is
  the counterpart of projectEtaNormal for the case where the slip rate vector -- and not just its
  direction -- is known. Zero wherever the impedance does not couple the modes of a face.
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline real
    matmulEtaNormal([[maybe_unused]] const ImpedancesAndEta& impAndEta,
                    [[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
                    [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
                    [[maybe_unused]] uint32_t index,
                    [[maybe_unused]] real v1,
                    [[maybe_unused]] real v2) {
  if constexpr (CoupledImpedance) {
    constexpr std::uint32_t Count = 3;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry(impedanceMatrices, faultStresses, index, entry);
    };

    return eta(Count * 1 + 0) * v1 + eta(Count * 2 + 0) * v2;
  } else {
    return static_cast<real>(0.0);
  }
}

/**
  Updates the slip direction.

  With a shear impedance block that is not a multiple of the identity, the slip rate and the trial
  traction are no longer collinear. The exact condition is

    tau0 = (S * I + V * eta_ss) n ,   |n| = 1

  hence n = normalize((S * I + V * eta_ss)^-1 tau0). The 2x2 inverse is written out through the
  adjugate; its determinant cancels when normalising, so it is never formed and there is no
  singularity unless S and V both vanish. For eta_ss = eta * I this returns tau0 / |tau0| exactly,
  and that is all it returns wherever the impedance does not couple the modes of a face.

  Sweeping n -> V -> n twice reaches machine precision; a single sweep already brings the relative
  error of |V| from ~1e-4 down to ~1e-8.

  @param[in] strength the fault strength belonging to the current slip rate. Note that it can
                      always be recovered as S = n^T tau0 - V * eta_proj, without evaluating the
                      friction law again.
  @param[in] slipRate the current slip rate magnitude V
  @param[in] t1, t2, tmag the trial (stick) shear traction and its magnitude
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline std::pair<real, real>
    updateSlipDirection([[maybe_unused]] const ImpedancesAndEta& impAndEta,
                        [[maybe_unused]] const ImpedanceMatrices& impedanceMatrices,
                        [[maybe_unused]] const FaultStresses<Exec>& faultStresses,
                        [[maybe_unused]] uint32_t index,
                        [[maybe_unused]] real strength,
                        [[maybe_unused]] real slipRate,
                        real t1,
                        real t2,
                        real tmag) {
  if constexpr (CoupledImpedance) {
    constexpr std::uint32_t Count = 3;
    const auto eta = [&](std::uint32_t entry) {
      return etaEntry(impedanceMatrices, faultStresses, index, entry);
    };

    // the shear block, e_rc in row r and column c: the array is column major, so e12, the row of
    // the first shear component and the column of the second, sits at Count * 2 + 1
    const real e11 = eta(Count * 1 + 1);
    const real e12 = eta(Count * 2 + 1);
    const real e21 = eta(Count * 1 + 2);
    const real e22 = eta(Count * 2 + 2);

    // adjugate of (S * I + V * eta_ss), applied to tau0
    const real u1 = (strength + slipRate * e22) * t1 - slipRate * e12 * t2;
    const real u2 = -slipRate * e21 * t1 + (strength + slipRate * e11) * t2;

    const real umag = misc::magnitude(u1, u2);
    if (umag > 0) {
      const real inv = static_cast<real>(1.0) / umag;
      return {u1 * inv, u2 * inv};
    }
  }

  const real n1 = (tmag > 0) ? (t1 / tmag) : static_cast<real>(1.0);
  const real n2 = (tmag > 0) ? (t2 / tmag) : static_cast<real>(0.0);
  return {n1, n2};
}

/**
 * Slip rate magnitude and slip direction of a strength that is affine in the fault-normal traction.
 */
struct SlipRateSolution {
  real slipRate{};
  real direction1{};
  real direction2{};
  /// the trial traction along the converged slip direction; equals strength + etaEff * slipRate
  real projectedTraction{};
  /// the divisor the slip rate was obtained with, eta + slope * (eta n)_n
  real etaEff{};
};

/**
 * Solves
 *
 *   tau0 = (S I + V eta_ss) n ,   S = strength + strengthSlope * V * (eta n)_n ,   |n| = 1
 *
 * for the slip rate V and the slip direction n. Where the impedance couples the modes of a face the
 * slip is not parallel to the trial traction, and the strength follows the fault-normal traction,
 * which in turn follows the slip rate. Sweeping n -> V -> n twice resolves both: the strength being
 * affine in the normal traction keeps the closed form for V exact, so only the direction has to be
 * iterated, and the first sweep alone reproduces the isotropic formula.
 *
 * Every projection is a no-op for an isotropic impedance, where n is the direction of tau0 and the
 * result reduces to V = (|tau0| - strength) / eta. Where the impedance belongs to the node, eta is
 * the one faultStresses keeps at index.
 */
template <Executor Exec>
SEISSOL_HOSTDEVICE inline SlipRateSolution solveSlipRate(const ImpedancesAndEta& impAndEta,
                                                         const ImpedanceMatrices& impedanceMatrices,
                                                         const FaultStresses<Exec>& faultStresses,
                                                         uint32_t index,
                                                         real traction1,
                                                         real traction2,
                                                         real tractionMagnitude,
                                                         real strength,
                                                         real strengthSlope) {
  const real invAbsolute =
      (tractionMagnitude > 0) ? static_cast<real>(1.0) / tractionMagnitude : static_cast<real>(0.0);
  real n1 = traction1 * invAbsolute;
  real n2 = traction2 * invAbsolute;
  real projectedTraction = tractionMagnitude;
  real eta = projectEta(impAndEta,
                        impedanceMatrices,
                        faultStresses,
                        index,
                        traction1,
                        traction2,
                        tractionMagnitude)
                 .first;
  real etaNormal = projectEtaNormal(
      impAndEta, impedanceMatrices, faultStresses, index, traction1, traction2, tractionMagnitude);
  real slipRate{};
  real etaEff{};

  // the sweep can only move the direction where the shear block of eta is not a multiple of the
  // identity, so one pass is the exact closed form for every other material
  constexpr std::uint32_t DirectionSweeps = CoupledImpedance ? 2 : 1;
  for (std::uint32_t sweep = 0; sweep < DirectionSweeps; ++sweep) {
    // S(V) = S0 + slope * (eta * n)_n * V is exact, so the closed form survives
    etaEff = eta + strengthSlope * etaNormal;
    // a pathologically large coupling must never flip the sign of the divisor
    etaEff = (etaEff > 0) ? etaEff : eta;
    slipRate = std::max(static_cast<real>(0.0), (projectedTraction - strength) / etaEff);

    if (sweep + 1 == DirectionSweeps) {
      break;
    }

    const real localStrength = projectedTraction - slipRate * eta;
    const auto [d1, d2] = updateSlipDirection(impAndEta,
                                              impedanceMatrices,
                                              faultStresses,
                                              index,
                                              localStrength,
                                              slipRate,
                                              traction1,
                                              traction2,
                                              tractionMagnitude);
    n1 = d1;
    n2 = d2;
    projectedTraction = n1 * traction1 + n2 * traction2;
    eta = projectEta(
              impAndEta, impedanceMatrices, faultStresses, index, n1, n2, static_cast<real>(1.0))
              .first;
    etaNormal = projectEtaNormal(
        impAndEta, impedanceMatrices, faultStresses, index, n1, n2, static_cast<real>(1.0));
  }

  return {slipRate, n1, n2, projectedTraction, etaEff};
}

} // namespace seissol::dr::friction_law::common

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVERCOMMON_H_
