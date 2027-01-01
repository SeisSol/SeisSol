// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWCONTEXT_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWCONTEXT_H_

#include "Alignment.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/StrengthFit.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#ifdef SEISSOL_KERNELS_SYCL
#include <sycl/sycl.hpp>
#endif

/**
 * What a friction law works on while it evaluates the faces of a layer, once for the host and the
 * device. The code of a law handles the points of a face in a range (forEachPoint): on the host all
 * points of the face at once, on the device the one point of a thread. What it keeps of the points
 * meanwhile is accordingly an array over the points of the face on the host and the value of the
 * point of the thread on the device (PointValues, FaultStresses<Cfg, Executor>); either is indexed
 * with the index of the point in the face, as the storage of the face is.
 */
namespace seissol::dr::friction_law {

/// What the range keeps of a quantity of the type T at its points: on the host, one value per point
/// of the face; on the device, the value of the point of the thread. Indexed with the index of the
/// point in the face.
template <typename T, typename Cfg, common::RangeType Type>
using PointArray = std::conditional_t<Type == common::RangeType::CPU,
                                      std::array<T, misc::NumPaddedPoints<Cfg>>,
                                      ThreadPointValue<T>>;

/// What the range keeps of a real quantity at its points (see PointArray).
template <typename Cfg, common::RangeType Type>
using PointValues = PointArray<Real<Cfg>, Cfg, Type>;

/// The alignment of the values of the points of a range: that of the vectors on the host, where
/// the points of a face are processed together, that of a single value on the device.
template <typename Cfg, common::RangeType Type>
constexpr std::size_t pointAlignment() {
  if constexpr (Type == common::RangeType::CPU) {
    return Alignment;
  } else {
    return alignof(Real<Cfg>);
  }
}

/**
 * What a loop over the points reads of the face as a whole, e.g. its impedances: on the host a
 * copy, and on the device the original. The loop writes to arrays that the original might be a part
 * of, for all that the compiler knows; it would then read it again for every point, which may keep
 * the loop from being vectorized.
 */
template <common::RangeType Type, typename T>
using FaceValue = std::conditional_t<Type == common::RangeType::CPU, const T, const T&>;

/// What a friction law reads of a time step, besides the faces of the layer.
template <typename Cfg>
struct FrictionLawArgs {
  using real = Real<Cfg>;

  const FrictionLawData<Cfg>* __restrict data{nullptr};
  const real* __restrict spaceWeights{nullptr};
  const real* __restrict resampleMatrix{nullptr};
  const real* __restrict tpInverseFourierCoefficients{nullptr};
  const real* __restrict tpGridPoints{nullptr};
  const real* __restrict heatSource{nullptr};
  /// where the strength takes the normal stress of the waves from, unless it is the one at the
  /// point
  StrengthFit<Cfg> strengthFit{};

  real timeWeights[misc::TimeSteps<Cfg>]{};
  real deltaT[misc::TimeSteps<Cfg>]{};
  /// see FrictionSolver::FrictionTime
  real slipTimes[misc::TimeSteps<Cfg> + 1]{};
  real slipIntegrals[misc::TimeSteps<Cfg> + 1][misc::TimeSteps<Cfg>]{};
  real fullUpdateTime{};

  // if not null, the time at the start of the step, read on the device instead of fullUpdateTime
  const double* __restrict clock{nullptr};

  /// Takes the time points of the step `frictionTime` and their weights in the integral over it.
  void setTimePoints(const FrictionSolver::FrictionTime& frictionTime, const double* weights) {
    constexpr std::size_t TimeSteps = misc::TimeSteps<Cfg>;
    std::copy_n(weights, TimeSteps, timeWeights);
    std::copy_n(frictionTime.deltaT.data(), TimeSteps, deltaT);
    std::copy_n(frictionTime.slipTimes.data(), TimeSteps + 1, slipTimes);
    for (std::size_t i = 0; i <= TimeSteps; ++i) {
      std::copy_n(&frictionTime.slipIntegrals[i * TimeSteps], TimeSteps, slipIntegrals[i]);
    }
  }
};

/**
 * A friction law at the points of the range of a face: the face, the first point of the range,
 * what the law reads (data, args), and what it keeps of the points during a time step.
 */
template <typename Cfg, common::RangeType Type>
struct FrictionLawContext {
  using real = Real<Cfg>;
  static constexpr Executor Exec = common::RangeExecutor<Type>::Exec;

  std::size_t ltsFace{0};
  /// the first point of the range: the point of the thread on the device, 0 on the host
  std::uint32_t pointIndex{0};
  const FrictionLawData<Cfg>* __restrict data{nullptr};
  const FrictionLawArgs<Cfg>* __restrict args{nullptr};

  /// the time at the start of the step
  real fullUpdateTime{};

  real* __restrict sharedMemory{nullptr};
  void* item{nullptr};

  FaultStresses<Cfg, Exec> faultStresses{};
  FaultStresses<Cfg, Exec> initialStress{};
  TractionResults<Cfg, Exec> tractionResults{};
  /// the normal stress that the strength is computed from, that of the waves and of the stress
  /// sources with the pressure of the pore fluid; see computeStrengthNormalStress
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> strengthNormalStress{};
  /// what the strength leaves out of the normal stress in this step; see computeStrengthCorrection
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> strengthCorrection{};
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> stateVariableBuffer{};
  /// the effective normal stress that the strength of slip weakening faults takes, before the
  /// friction solve of a sub-step
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> normalStressBuffer{};
  /// the strength of slip weakening faults: before the friction solve of a sub-step at rest, after
  /// it at the slip rate
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> strengthBuffer{};
  /// d(strength)/d(-sigma_eff); only used where the slip rate changes the effective normal stress,
  /// i.e. for the anisotropic normal/shear coupling and the thermal pressurization
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> strengthSlopeBuffer{};
  /// with FrictionTimeRule::Collocation: the slip at the start of the step, and the slip rates that
  /// it takes at the time points of the step, as far as they are known
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> initialSlip{};
  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> slipRates[misc::TimeSteps<Cfg>]{};
};

/// The first point of the range of `ctx`: the point of the thread on the device; on the host, where
/// the range covers the face, 0 -- as a constant, so that the loops over the points of a face are
/// known to start at its first one.
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE constexpr std::uint32_t firstPoint(const FrictionLawContext<Cfg, Type>& ctx) {
  if constexpr (Type == common::RangeType::CPU) {
    return 0;
  } else {
    return ctx.pointIndex;
  }
}

/**
 * Runs `body(pointIndex)` for the points of the range of `ctx`, with the index of a point in its
 * face: on the host for all points of the face, as one loop that is vectorized unless `Vectorized`
 * is false (the points are independent of each other); on the device for the point of the thread.
 * The index addresses both the storage of the face (ctx.data->...[ctx.ltsFace][pointIndex]) and
 * what the range keeps of its points (PointValues, ctx.faultStresses, ...).
 */
template <bool Vectorized = true, typename Cfg, common::RangeType Type, typename BodyT>
SEISSOL_HOSTDEVICE SEISSOL_FLATTEN inline void
    forEachPoint(const FrictionLawContext<Cfg, Type>& ctx, const BodyT& body) {
  using Range = common::NumPoints<Cfg, Type>::Range;
  if constexpr (Vectorized) {
#ifndef ACL_DEVICE
#pragma omp simd
#endif
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      body(firstPoint(ctx) + index);
    }
  } else {
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      body(firstPoint(ctx) + index);
    }
  }
}

/**
 * forEachPoint without vectorizing the loop over the points on the host: for code that branches by
 * the point and calls transcendental functions, all of whose branches every point would evaluate in
 * a vector (e.g. the source time functions of ImposedSlipRates).
 */
template <typename Cfg, common::RangeType Type, typename BodyT>
SEISSOL_HOSTDEVICE inline void forEachPointScalar(const FrictionLawContext<Cfg, Type>& ctx,
                                                  const BodyT& body) {
  forEachPoint<false>(ctx, body);
}

#ifdef __CUDACC__
template <typename Cfg>
SEISSOL_DEVICE inline void
    deviceBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  __syncthreads();
}
template <typename Cfg>
SEISSOL_DEVICE inline void
    deviceWarpBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  __syncwarp();
}
template <typename Cfg>
SEISSOL_DEVICE inline bool
    deviceWarpAll(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx, bool value) {
  return __all_sync(0xffffffffU, static_cast<int>(value)) != 0;
}
#elif defined(__HIP__)
template <typename Cfg>
SEISSOL_DEVICE inline void
    deviceBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  __syncthreads();
}
template <typename Cfg>
SEISSOL_DEVICE inline void
    deviceWarpBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  // __syncwarp has no effect on current AMD GPUs (early 2026)
  // (nor does the HIP in our current CI support it)
}
template <typename Cfg>
SEISSOL_DEVICE inline bool
    deviceWarpAll(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx, bool value) {
  return __all(static_cast<int>(value)) != 0;
}
#elif defined(SEISSOL_KERNELS_SYCL)
template <typename Cfg>
inline void deviceBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->barrier(sycl::access::fence_space::local_space);
}
template <typename Cfg>
inline void deviceWarpBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx) {
  const auto subgroup = reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->get_sub_group();
  sycl::group_barrier(subgroup);
}
template <typename Cfg>
inline bool deviceWarpAll(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx,
                          bool value) {
  const auto subgroup = reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->get_sub_group();
  return sycl::all_of_group(subgroup, value);
}
#else
template <typename Cfg>
inline void deviceBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict /*ctx*/) {}
template <typename Cfg>
inline void deviceWarpBarrier(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict /*ctx*/) {
}
template <typename Cfg>
inline bool deviceWarpAll(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict /*ctx*/,
                          bool /*value*/) {
  return true;
}
#endif

/**
 * Whether `flags` holds at all points of the range of `ctx`: on the host at all points of the face;
 * on the device at the points of the warp of the thread, whose threads thus go on or stop together.
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline bool allPoints(FrictionLawContext<Cfg, Type>& ctx,
                                         const PointArray<std::int32_t, Cfg, Type>& flags) {
  if constexpr (Type == common::RangeType::CPU) {
    return std::all_of(flags.begin(), flags.end(), [](std::int32_t flag) { return flag != 0; });
  } else {
    deviceWarpBarrier(ctx);
    return deviceWarpAll(ctx, flags[ctx.pointIndex] != 0);
  }
}

/// The value `toResample` of the point of the thread, resampled together with the values of the
/// other points of its face (see resample); on the device.
template <typename Cfg>
SEISSOL_DEVICE inline Real<Cfg>
    resampleVariable(FrictionLawContext<Cfg, common::RangeType::GPU>& __restrict ctx,
                     Real<Cfg> toResample) {
  constexpr auto Dim0 = misc::dimSize<init::resample<Cfg>, 0>();
  constexpr auto Dim1 = misc::dimSize<init::resample<Cfg>, 1>();
  static_assert(Dim0 == misc::NumPaddedPointsSingleSim<Cfg>);
  static_assert(Dim0 >= Dim1);

  ctx.sharedMemory[ctx.pointIndex] = toResample;
  deviceBarrier(ctx);

  const auto simPointIndex = ctx.pointIndex / Cfg::NumSimulations;
  const auto simId = ctx.pointIndex % Cfg::NumSimulations;
  constexpr uint32_t SimPointStride =
      multisim::MultisimHelperWrapper<Cfg>::MultisimEnabled ? Dim1 : 1U;
  constexpr uint32_t DataPointStride =
      multisim::MultisimHelperWrapper<Cfg>::MultisimEnabled ? 1U : Dim0;

  Real<Cfg> result{0};
  for (uint32_t i = 0; i < Dim1; ++i) {
    result += ctx.args->resampleMatrix[simPointIndex * SimPointStride + i * DataPointStride] *
              ctx.sharedMemory[i * Cfg::NumSimulations + simId];
  }
  deviceBarrier(ctx);

  return result;
}

/// The values `values` at the points of a face resampled with the matrix `resampleMatrix`; on the
/// host.
template <typename Cfg>
inline void resampleOnHost(const Real<Cfg>* resampleMatrix,
                           const Real<Cfg>* values,
                           std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>& resampled) {
  dynamicRupture::kernel::resampleParameter<Cfg> resampleKrnl;
  resampleKrnl.resample = resampleMatrix;
  resampleKrnl.originalQ = values;
  resampleKrnl.resampledQ = resampled.data();
  resampleKrnl.execute();
}

/**
 * The values `values` at the points of the face of `ctx`, projected onto the polynomials of the
 * face of degree less than the order of the configuration and evaluated at its points again; the
 * ones of the points of the range go to `resampled`. All points of the face resample together: on
 * the device, the threads of a face meet in its shared memory.
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void resample(FrictionLawContext<Cfg, Type>& ctx,
                                        const Real<Cfg> (&values)[misc::NumPaddedPoints<Cfg>],
                                        PointValues<Cfg, Type>& resampled) {
  if constexpr (Type == common::RangeType::CPU) {
    resampleOnHost<Cfg>(ctx.args->resampleMatrix, values, resampled);
  } else {
    resampled[ctx.pointIndex] = resampleVariable(ctx, values[ctx.pointIndex]);
  }
}

/// resample for the values of the points of the range (see PointValues)
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void resample(FrictionLawContext<Cfg, Type>& ctx,
                                        const PointValues<Cfg, Type>& values,
                                        PointValues<Cfg, Type>& resampled) {
  if constexpr (Type == common::RangeType::CPU) {
    resampleOnHost<Cfg>(ctx.args->resampleMatrix, values.data(), resampled);
  } else {
    resampled[ctx.pointIndex] = resampleVariable(ctx, values[ctx.pointIndex]);
  }
}

/**
 * Sets what the strength leaves out of the normal stress (ctx.strengthCorrection) at the points of
 * the range: what the amplitudes of the stress fields of both cells tell (see
 * dr::StrengthCorrection), which are the same during the whole step. Zero in a run without it.
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void computeStrengthCorrection(FrictionLawContext<Cfg, Type>& ctx) {
  if (ctx.data->strengthCorrection == nullptr) {
    return;
  }

  constexpr std::uint32_t NumSimulations = Cfg::NumSimulations;
  constexpr std::size_t Fields = DynamicRupture::fieldCount<Cfg>();
  const auto& matrix = ctx.data->strengthCorrection[ctx.ltsFace];
  const auto* const plus = ctx.data->stepAmplitudesPlus[ctx.ltsFace];
  const auto* const minus = ctx.data->stepAmplitudesMinus[ctx.ltsFace];
  for (std::size_t field = 0; field < Fields; ++field) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const std::uint32_t point = pointIndex / NumSimulations;
      const std::size_t amplitude = field * NumSimulations + pointIndex % NumSimulations;
      ctx.strengthCorrection[pointIndex] +=
          matrix[field][point] * plus[amplitude] + matrix[Fields + field][point] * minus[amplitude];
    });
  }
}

/**
 * Sets the normal stress from which the strength is computed (ctx.strengthNormalStress) at the
 * points of the range: that of the waves at the point without what the strength leaves out
 * (ctx.strengthCorrection), or its fit over the face (see StrengthFit), and that of the stress
 * sources, both with the pressure of the pore fluid. For a fit, all points of the face take part:
 * on the device, the threads of a face meet in its shared memory.
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void computeStrengthNormalStress(FrictionLawContext<Cfg, Type>& ctx) {
  constexpr std::uint32_t NumSimulations = Cfg::NumSimulations;
  const auto fit = ctx.args->strengthFit;

  if (!fit.exists()) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.strengthNormalStress[pointIndex] =
          ctx.initialStress.normalStress[pointIndex] + ctx.faultStresses.normalStress[pointIndex] +
          ctx.initialStress.fluidPressure[pointIndex] +
          ctx.faultStresses.fluidPressure[pointIndex] - ctx.strengthCorrection[pointIndex];
    });
    return;
  }

  alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> ofWaves{};
  forEachPoint(ctx, [&](std::uint32_t pointIndex) {
    ofWaves[pointIndex] =
        ctx.faultStresses.normalStress[pointIndex] + ctx.faultStresses.fluidPressure[pointIndex];
  });

  // the fits of the simulations that the points of the range belong to
  constexpr std::uint32_t NumFits = Type == common::RangeType::CPU ? NumSimulations : 1;
  typename StrengthFit<Cfg>::Corners corners[NumFits]{};
  if constexpr (Type == common::RangeType::CPU) {
    for (std::uint32_t simulation = 0; simulation < NumSimulations; ++simulation) {
      corners[simulation] = fit.corners(ofWaves.data(), simulation);
    }
  } else {
    ctx.sharedMemory[ctx.pointIndex] = ofWaves[ctx.pointIndex];
    deviceBarrier(ctx);
    corners[0] = fit.corners(ctx.sharedMemory, ctx.pointIndex % NumSimulations);
    deviceBarrier(ctx);
  }

  forEachPoint(ctx, [&](std::uint32_t pointIndex) {
    ctx.strengthNormalStress[pointIndex] =
        ctx.initialStress.normalStress[pointIndex] + ctx.initialStress.fluidPressure[pointIndex] +
        fit.evaluate(corners[pointIndex % NumFits], pointIndex / NumSimulations);
  });
}

/**
 * Evaluates the stresses at the points of the range of `ctx` if the fault did not slip: those that
 * the waves bring at the time point `timeIndex` of the step (ctx.faultStresses), those of the
 * stress sources at the time `time` (ctx.initialStress), and the normal stress from which the
 * strength is computed (see computeStrengthNormalStress).
 */
template <typename Cfg, common::RangeType Type>
SEISSOL_HOSTDEVICE inline void
    evaluateStresses(FrictionLawContext<Cfg, Type>& ctx, std::uint32_t timeIndex, Real<Cfg> time) {
  const auto etaPDamp = ctx.data->drParameters.etaDampEnd > ctx.fullUpdateTime
                            ? ctx.data->drParameters.etaDamp
                            : static_cast<Real<Cfg>>(1.0);
  common::precomputeStressFromQInterpolated<Cfg, Type>(ctx.faultStresses,
                                                       ctx.data->impAndEta[ctx.ltsFace],
                                                       ctx.data->impedanceMatrices[ctx.ltsFace],
                                                       ctx.data->qInterpolatedPlus[ctx.ltsFace],
                                                       ctx.data->qInterpolatedMinus[ctx.ltsFace],
                                                       etaPDamp,
                                                       timeIndex,
                                                       firstPoint(ctx));

  const auto sourceCount = ctx.data->drParameters.sourceCount;
  common::computeInitialStress<Cfg, Type>(
      ctx.initialStress,
      &ctx.data->stressSourceInFaultCS[ctx.ltsFace * sourceCount],
      &ctx.data->stressSourcePressure[ctx.ltsFace * sourceCount],
      &ctx.data->stressSourceOnset[ctx.ltsFace * sourceCount],
      &ctx.data->stressSourceRiseTime[ctx.ltsFace * sourceCount],
      sourceCount,
      time,
      firstPoint(ctx));

  computeStrengthNormalStress(ctx);
}

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONLAWCONTEXT_H_
