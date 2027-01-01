// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_COUPLEDTIMESOLVE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_COUPLEDTIMESOLVE_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

#ifdef SEISSOL_KERNELS_SYCL
#include <sycl/sycl.hpp>
#endif

/**
 * The rate-and-state friction of a step solved for all of its time points at once on the device
 * (DynamicRupture.rstimesolve = 'coupled').
 *
 * The sequential solve (RateAndState::updateFrictionAndSlip, called by FrictionLawDriver for one
 * time point after the other) runs a bracketed Newton (rtsafe) per time point, which on the device
 * is one long chain of dependent instructions per warp: a small launch waits for the whole chain.
 * Here, the lanes of a point -- Lanes per point, the smallest power of two not below the number of
 * time points -- hold its time points, lane k the time point k, and one Newton iteration updates
 * all of them. The discretization is the sequential one: the slip rate of a time point is held over
 * the interval before it (the box of RateAndState), and the state variable of a time point follows
 * from the one before it and its own slip rate. The time points couple through the state variable
 * alone, so the Jacobian is lower triangular and the Newton step a forward substitution over the
 * lanes.
 *
 * Every lane keeps the bracket of rtsafe for its own residual: its ends are the closed-form ones of
 * rtsafe, the almost-zero slip rate and the free-slip one, and every evaluated iterate moves an
 * end. An evaluated end only stays valid while the state before the time point stays as it was, so
 * a lane drops its evaluated ends as soon as an earlier lane of its point has moved. The lanes of a
 * point freeze as a prefix: a lane that meets the criterion of rtsafe freezes once all lanes before
 * it are frozen. Lane 0 is rtsafe on its own residual (without the test that the Newton step
 * outruns the bisection), and once the lanes before it are frozen, so is every other lane; hence
 * the solve converges where rtsafe does, to a root of the same discretization, and needs no
 * fallback. Where the residual of a time point has several roots, the root may differ from the one
 * of the sequential solve, as it may between two starts of rtsafe; both start from the slip rate of
 * the previous step.
 *
 * Covered: the laws of rate and state without thermal pressurization (aging, slip, fast and severe
 * velocity weakening), elastic and viscoelastic materials, one simulation, up to eight time points.
 * Everything else takes the sequential solve. A law takes part through its coupled interface (see
 * FastVelocityWeakeningLaw::coupledStateStep and the functions next to it).
 */
namespace seissol::dr::friction_law::gpu::coupled {

/// the number of lanes per point for `timePoints` time points
constexpr std::uint32_t lanesFor(std::uint32_t timePoints) { return std::bit_ceil(timePoints); }

/// the most lanes of a warp (CUDA, HIP) or sub-group (SYCL)
#ifdef __HIP__
inline constexpr std::uint32_t MaxWarpSize = 64;
#else
inline constexpr std::uint32_t MaxWarpSize = 32;
#endif

/// whether the coupled solve covers the friction law `LawT` (the CPU law the device law derives
/// from) in the configuration `Cfg`
template <typename Cfg, typename LawT>
constexpr bool Solvable = [] {
  if constexpr (requires { LawT::SupportsCoupledTimeSolve; }) {
    return LawT::SupportsCoupledTimeSolve &&
           (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
            model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic) &&
           Cfg::NumSimulations == 1 && misc::TimeSteps<Cfg> <= 8;
  } else {
    return false;
  }
}();

/// the points of a face the coupled kernel runs threads for: those of the quadrature rule, up to
/// whole warps. The storage of a face may hold more points (they get a zero imposed state) or
/// fewer: the threads of a point beyond it only fill the warp (see evaluatePoint)
template <typename Cfg>
constexpr std::uint32_t pointsOf() {
  constexpr std::uint32_t PointsPerWarp = MaxWarpSize / lanesFor(misc::TimeSteps<Cfg>);
  return ((misc::NumBoundaryGaussPoints<Cfg> + PointsPerWarp - 1) / PointsPerWarp) * PointsPerWarp;
}

/// the faces of a block (work-group) of the coupled kernel: as many as fit into 256 threads, at
/// least one; a face per block where it takes more, so that a small layer spreads over the
/// multiprocessors
template <typename Cfg>
constexpr std::uint32_t facesOf() {
  constexpr std::uint32_t PerFace = lanesFor(misc::TimeSteps<Cfg>) * pointsOf<Cfg>();
  constexpr std::uint32_t Faces = std::max<std::uint32_t>(1, 256 / PerFace);
  // the shuffles and ballots name all lanes of a warp
  static_assert((Faces * PerFace) % MaxWarpSize == 0,
                "a block of the coupled kernel ends in a partial warp");
  return Faces;
}

// --- the lanes of a point
// -------------------------------------------------------------------------

/**
 * The lanes of the point of a thread: `Lanes` consecutive lanes of a warp (CUDA, HIP) or sub-group
 * (SYCL). All lanes of the warp have to call the functions together.
 */
template <std::uint32_t LanesT>
class PointLanes {
  public:
  static constexpr std::uint32_t Lanes = LanesT;
  static constexpr std::uint32_t Mask = (1U << Lanes) - 1U;

#ifdef SEISSOL_KERNELS_SYCL
  explicit PointLanes(sycl::sub_group group)
      : group_(group), base_(group.get_local_linear_id() & ~(Lanes - 1U)) {}
#elif defined(__CUDACC__)
  SEISSOL_DEVICE PointLanes() {
    std::uint32_t lane{};
    asm volatile("mov.u32 %0, %%laneid;" : "=r"(lane));
    base_ = lane & ~(Lanes - 1U);
  }
#elif defined(__HIP__)
  SEISSOL_DEVICE PointLanes() : base_(__lane_id() & ~(Lanes - 1U)) {}
#endif

  /// the value of `value` on the lane `lane` of the point
  template <typename T>
  [[nodiscard]] SEISSOL_DEVICE T fromLane(T value, std::uint32_t lane) const {
#ifdef SEISSOL_KERNELS_SYCL
    return sycl::select_from_group(group_, value, base_ + lane);
#elif defined(__CUDACC__)
    return __shfl_sync(0xffffffffU, value, static_cast<int>(lane), static_cast<int>(Lanes));
#elif defined(__HIP__)
    return __shfl(value, static_cast<int>(lane), static_cast<int>(Lanes));
#endif
  }

  /// the sum of `value` over the lanes of the point, on every lane
  template <typename T>
  [[nodiscard]] SEISSOL_DEVICE T sum(T value) const {
#pragma unroll
    for (std::uint32_t mask = Lanes / 2; mask > 0; mask /= 2) {
      value += xorLane(value, mask);
    }
    return value;
  }

  /// the bits of `predicate` of the lanes of the point, lane 0 in bit 0
  [[nodiscard]] SEISSOL_DEVICE std::uint32_t ballot(bool predicate) const {
#ifdef SEISSOL_KERNELS_SYCL
    // an or over the lanes of the point, as the ballots of the extensions differ by device
    std::uint32_t bits = predicate ? (1U << (group_.get_local_linear_id() - base_)) : 0U;
#pragma unroll
    for (std::uint32_t mask = Lanes / 2; mask > 0; mask /= 2) {
      bits |= xorLane(bits, mask);
    }
    return bits;
#elif defined(__CUDACC__)
    return (__ballot_sync(0xffffffffU, predicate) >> base_) & Mask;
#elif defined(__HIP__)
    return static_cast<std::uint32_t>(
        (static_cast<unsigned long long>(__ballot(static_cast<int>(predicate))) >> base_) & Mask);
#endif
  }

  /// whether `predicate` holds on all lanes of the warp (sub-group)
  [[nodiscard]] SEISSOL_DEVICE bool all(bool predicate) const {
#ifdef SEISSOL_KERNELS_SYCL
    return sycl::all_of_group(group_, predicate);
#elif defined(__CUDACC__)
    return __all_sync(0xffffffffU, static_cast<int>(predicate)) != 0;
#elif defined(__HIP__)
    return __all(static_cast<int>(predicate)) != 0;
#endif
  }

  private:
  template <typename T>
  [[nodiscard]] SEISSOL_DEVICE T xorLane(T value, std::uint32_t mask) const {
#ifdef SEISSOL_KERNELS_SYCL
    return sycl::permute_group_by_xor(group_, value, mask);
#elif defined(__CUDACC__)
    return __shfl_xor_sync(0xffffffffU, value, static_cast<int>(mask), static_cast<int>(Lanes));
#elif defined(__HIP__)
    return __shfl_xor(value, static_cast<int>(mask), static_cast<int>(Lanes));
#endif
  }

#ifdef SEISSOL_KERNELS_SYCL
  sycl::sub_group group_;
#endif
  std::uint32_t base_{};
};

template <typename T>
SEISSOL_DEVICE inline bool finite(T value) {
#ifdef SEISSOL_KERNELS_SYCL
  return sycl::isfinite(value);
#else
  return ::isfinite(value);
#endif
}

// --- the solve
// ------------------------------------------------------------------------------------

/// what a lane solves for: the time point of the lane (the lanes beyond the time points hold a copy
/// of the last one)
template <typename RealT>
struct LaneInput {
  /// the magnitude of the trial shear traction, with the initial stress
  RealT tau{};
  /// the magnitude of the effective normal stress
  RealT absSigma{};
  /// 1 / eta_s
  RealT etaInv{};
  /// the length of the interval of the time point (the box of RateAndState)
  RealT deltaT{};
};

/// What solve() finds for the time point of a lane: the slip rate, the friction coefficient and the
/// state variable.
template <typename RealT>
struct LaneResult {
  RealT slipRate{};
  /// the state variable at the time point
  RealT stateVariable{};
  RealT mu{};
  /// the state variable at the end of the step (that of the last time point), on every lane; for a
  /// law with BuffersStateChange, its change over the step
  RealT stateVariableBuffer{};
  /// whether all time points of the point converged
  bool converged{};
};

/**
 * Solves the time points of a step of a point on its lanes (see the top of the file). All lanes of
 * the warp call it; `lane` is the lane of the thread within its point, `active` whether the point
 * solves at all (padded points and those of a face beyond the layer do not).
 */
template <typename LawT,
          typename RealT,
          std::uint32_t TimePoints,
          std::uint32_t Lanes,
          typename ParametersT>
SEISSOL_DEVICE inline LaneResult<RealT> solve(const PointLanes<Lanes>& lanes,
                                              std::uint32_t lane,
                                              const LaneInput<RealT>& in,
                                              const ParametersT& parameters,
                                              RealT stateVariable0,
                                              RealT slipRateStart,
                                              RealT xacc,
                                              std::uint32_t maxIterations,
                                              bool active) {
  static_assert(TimePoints <= Lanes, "every time point needs a lane of its point");
  constexpr RealT Eps = std::numeric_limits<RealT>::epsilon();
  // as rtsafe (RateAndState::invertSlipRateIterative)
  constexpr RealT NoiseFactor = 4;
  constexpr RealT LogClip = 60;
  constexpr std::uint32_t TimeMask = (1U << TimePoints) - 1U;
  const auto lo = rs::almostZero<RealT>();
  const RealT hi = std::max(lo, in.tau * in.etaInv);

  RealT v = std::min(std::max(slipRateStart, lo), hi);
  RealT vLast = v;
  RealT xLow = lo;
  RealT xHigh = hi;
  bool lowEvaluated = false;
  bool highEvaluated = false;
  bool frozen = lane >= TimePoints || !active;

  RealT psi = stateVariable0;
  // as FrictionLawContext::stateVariableBuffer
  RealT buffer = LawT::BuffersStateChange ? static_cast<RealT>(0) : stateVariable0;
  RealT mu = 0;

  for (std::uint32_t iteration = 0; iteration < maxIterations; ++iteration) {
    // the state at the iterate: the part that depends on the slip rate of the lane, then the
    // chain over the lanes, in the arithmetic of the sequential solve
    const auto step = LawT::coupledStateStep(parameters, v, in.deltaT);
    RealT before = stateVariable0;
    RealT running = stateVariable0;
    [[maybe_unused]] RealT change = 0;
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      if constexpr (LawT::BuffersStateChange) {
        change = lanes.fromLane(change + LawT::coupledStateChange(step, running), j);
        running = stateVariable0 + change;
      } else {
        running = lanes.fromLane(LawT::coupledState(step, running), j);
      }
      before = lane == j + 1 ? running : before;
      psi = lane == j ? running : psi;
    }
    buffer = LawT::BuffersStateChange ? change : running;
    RealT vDpsi{};
    RealT decay{};
    LawT::coupledStateDerivatives(step, before, psi, vDpsi, decay);

    // the residual, as rtsafe forms it
    RealT vDmu{};
    RealT dmuDpsi{};
    LawT::coupledFriction(parameters, v, psi, mu, vDmu, dmuDpsi);
    const RealT g = -in.etaInv * (in.absSigma * mu - in.tau) - v;
    const RealT gNoise = NoiseFactor * Eps * in.etaInv * (in.absSigma * mu + in.tau);
    // V dG/dV at the state before the time point, and dG/dPsi_{k-1}
    const RealT vJ = -in.etaInv * in.absSigma * (vDmu + dmuDpsi * vDpsi) - v;
    const RealT coupling = -in.etaInv * in.absSigma * dmuDpsi * decay;
    const RealT invVJ = static_cast<RealT>(1) / vJ;

    // the brackets: an evaluated end goes once an earlier lane of the point has moved
    if (iteration > 0) {
      const bool movedBefore = (lanes.ballot(v != vLast) & ((1U << lane) - 1U)) != 0;
      if (!frozen && movedBefore) {
        xLow = lowEvaluated ? lo : xLow;
        xHigh = highEvaluated ? hi : xHigh;
        lowEvaluated = false;
        highEvaluated = false;
      }
    }
    if (!frozen) {
      if (g > static_cast<RealT>(0)) {
        xLow = v;
        lowEvaluated = true;
      } else {
        xHigh = v;
        highEvaluated = true;
      }
    }

    // the coupled Newton step, in log V: a forward substitution over the lanes, carried by the
    // change of the state variable
    const RealT gm = frozen ? static_cast<RealT>(0) : g;
    const RealT cm = frozen ? static_cast<RealT>(0) : coupling;
    RealT du = 0;
    RealT dPsi = 0;
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      const RealT candidate = -(gm + cm * dPsi) * invVJ;
      const RealT dPsiNext = decay * dPsi + vDpsi * candidate;
      du = lane == j ? candidate : du;
      dPsi = lanes.fromLane(dPsiNext, j);
    }

    // the proposals: the coupled Newton step, holding still where the lane meets its criterion, the
    // Newton step at the current state before it, a geometric bisection; each in the bracket
    const bool logMode = vJ < static_cast<RealT>(-2) * v;
    const auto newton = [&](RealT stepLog) {
      return logMode ? v * std::exp(std::min(std::max(stepLog, -LogClip), LogClip))
                     : v * (static_cast<RealT>(1) + stepLog);
    };
    const RealT xCoupled = newton(du);
    const RealT xUncoupled = newton(-gm * invVJ);
    const bool inCoupled = xCoupled > xLow && xCoupled < xHigh && finite(xCoupled);
    const bool inUncoupled = xUncoupled > xLow && xUncoupled < xHigh && finite(xUncoupled);
    bool small =
        std::abs(xCoupled - v) < xacc * std::abs(v) || std::abs(g) <= gNoise || xCoupled == v;
    const bool stay = !inCoupled && small;
    // below the floor, as long as the lower end is the closed-form one: try the floor itself
    const bool toLow =
        !inCoupled && !stay && !lowEvaluated && std::min(xCoupled, xUncoupled) <= xLow;
    const RealT xBisect = toLow ? lo : std::sqrt(xLow) * std::sqrt(xHigh);
    RealT xUpdated = xBisect;
    if (inCoupled) {
      xUpdated = xCoupled;
    } else if (stay) {
      xUpdated = v;
    } else if (inUncoupled) {
      xUpdated = xUncoupled;
    }
    small = small || std::abs(xUpdated - v) < xacc * std::abs(v) || xUpdated == v;

    const std::uint32_t settled = lanes.ballot(small || frozen);
    const std::uint32_t prefix = (2U << lane) - 1U;
    const bool frozenNow = frozen || (settled & prefix) == prefix;
    vLast = v;
    // a frozen lane keeps the iterate it was evaluated at, so that the state and the friction
    // coefficient of the last evaluation belong to the slip rate it returns
    if (!frozenNow && iteration + 1 < maxIterations) {
      v = xUpdated;
    }
    frozen = frozenNow;
    if (lanes.all(frozen)) {
      break;
    }
  }

  LaneResult<RealT> result{};
  result.slipRate = v;
  result.stateVariable = psi;
  result.mu = mu;
  result.stateVariableBuffer = buffer;
  result.converged = (lanes.ballot(frozen) & TimeMask) == TimeMask;
  return result;
}

/**
 * A step of the friction law `LawT` (the CPU law the device law derives from) at the point `point`
 * of the face `face` of a layer of `faces` faces, with the time points on the lanes of the point:
 * the stresses of the time point of the lane as FrictionLawDriver computes them, the solve, the
 * traction and the imposed state of the time point, summed over the lanes, and the outputs over the
 * time points in their order. `resampleBuffer` is the shared memory of the face (its points),
 * `barrier` synchronizes the block. All threads of the block call it once, also those of a face
 * beyond the layer: a warp (sub-group) may hold several faces, where a face has fewer threads than
 * a warp (order 2), and its lanes shuffle together, so such a thread computes the last face of the
 * layer once more and stores nothing. A thread of a point beyond the storage of a face, which only
 * fills the last warp of the face, does the same with the last point.
 */
template <typename Cfg, typename LawT, std::uint32_t Lanes, typename BarrierT>
SEISSOL_DEVICE inline void evaluatePoint(const FrictionLawData<Cfg>& data,
                                         const FrictionLawArgs<Cfg>& args,
                                         std::size_t face,
                                         std::size_t faces,
                                         std::uint32_t point,
                                         std::uint32_t lane,
                                         const PointLanes<Lanes>& lanes,
                                         Real<Cfg>* __restrict resampleBuffer,
                                         const BarrierT& barrier) {
  using real = Real<Cfg>;
  using QI = seissol::dr::misc::TransportIndices<Cfg>;
  constexpr std::uint32_t TimePoints = misc::TimeSteps<Cfg>;
  constexpr std::uint32_t Points = misc::NumPaddedPoints<Cfg>;
  constexpr std::uint32_t LaunchedPoints = pointsOf<Cfg>();
  constexpr auto Exec = common::RangeExecutor<common::RangeType::GPU>::Exec;
  static_assert(LawT::ResamplesStateVariable == LawT::BuffersStateChange,
                "what is resampled is the change of the state variable over the step");

  const bool stores = face < faces && point < Points;
  const std::size_t ltsFace = face < faces ? face : faces - 1;
  const std::uint32_t pointIndex = point < Points ? point : Points - 1;
  const bool timeLane = lane < TimePoints;
  // the time point the lane reads; the lanes beyond the time points read the last one
  const std::uint32_t k = timeLane ? lane : TimePoints - 1;
  const auto& dr = data.drParameters;

  const auto& impAndEta = data.impAndEta[ltsFace];

  // Everything the point reads, first and together: the loop over the stress sources below
  // branches, and the compiler issues no load of a later block before it, so that every block of
  // loads would wait for the memory on its own.
  const real fullUpdateTime =
      args.clock != nullptr ? static_cast<real>(*args.clock) : args.fullUpdateTime;
  const real etaPDamp = dr.etaDampEnd > fullUpdateTime ? dr.etaDamp : static_cast<real>(1.0);
  const auto impedances = common::loadElasticPointImpedances<Cfg>(impAndEta, etaPDamp, pointIndex);
  const auto quantities = common::loadElasticPointQuantities<Cfg>(
      data.qInterpolatedPlus[ltsFace], data.qInterpolatedMinus[ltsFace], k, pointIndex);
  const real etaS = impAndEta.etaS(pointIndex);
  const real invEtaS = impAndEta.invEtaS(pointIndex);
  const real storedSlipRate = data.slipRateMagnitude[ltsFace][pointIndex];
  const real storedMu = data.mu[ltsFace][pointIndex];
  const real storedSlipRate1 = data.slipRate1[ltsFace][pointIndex];
  const real storedSlipRate2 = data.slipRate2[ltsFace][pointIndex];
  const real muW = data.muW[ltsFace][pointIndex];
  const real f0 = data.f0[ltsFace][pointIndex];
  const auto parameters = LawT::coupledParameters(data, ltsFace, pointIndex);
  const real stateVariable0 = data.stateVariable[ltsFace][pointIndex];

  // the stresses of the time point of the lane, as FrictionLawDriver computes them
  FaultStresses<Cfg, Exec> faultStresses{};
  common::precomputeStressFromPointValues<Cfg, common::RangeType::GPU>(
      faultStresses, impedances, quantities, pointIndex);
  real updateTime = fullUpdateTime;
#pragma unroll
  for (std::uint32_t j = 0; j < TimePoints; ++j) {
    updateTime += j <= k ? args.deltaT[j] : static_cast<real>(0);
  }
  FaultStresses<Cfg, Exec> initialStress{};
  const auto sourceCount = dr.sourceCount;
  common::computeInitialStress<Cfg, common::RangeType::GPU>(
      initialStress,
      &data.stressSourceInFaultCS[ltsFace * sourceCount],
      &data.stressSourcePressure[ltsFace * sourceCount],
      &data.stressSourceOnset[ltsFace * sourceCount],
      &data.stressSourceRiseTime[ltsFace * sourceCount],
      sourceCount,
      updateTime,
      pointIndex);

  // RateAndState::calcInitialVariables, isotropic and without thermal pressurization
  const real totalTraction1 =
      initialStress.traction1[pointIndex] + faultStresses.traction1[pointIndex];
  const real totalTraction2 =
      initialStress.traction2[pointIndex] + faultStresses.traction2[pointIndex];
  const real absoluteTraction = misc::magnitude(totalTraction1, totalTraction2);
  const real invAbsolute =
      absoluteTraction > 0 ? static_cast<real>(1.0) / absoluteTraction : static_cast<real>(0.0);
  const real slipDirection1 = totalTraction1 * invAbsolute;
  const real slipDirection2 = totalTraction2 * invAbsolute;
  const real stick =
      faultStresses.normalStress[pointIndex] + initialStress.normalStress[pointIndex] +
      faultStresses.fluidPressure[pointIndex] + initialStress.fluidPressure[pointIndex];
  const real normalStress = std::min(static_cast<real>(0.0), stick);
  const real slipRateStart =
      std::max(rs::almostZero<real>(), misc::magnitude(storedSlipRate1, storedSlipRate2));

  LaneInput<real> in{};
  in.tau = absoluteTraction;
  in.absSigma = -normalStress;
  in.etaInv = invEtaS;
  in.deltaT = args.deltaT[k];
  // the iterations rtsafe may take, for each time point: a time point may need all of them once
  // the ones before it have settled
  const auto result = solve<LawT, real, TimePoints, Lanes>(
      lanes,
      lane,
      in,
      parameters,
      stateVariable0,
      slipRateStart,
      std::max(static_cast<real>(dr.rsSlipRateTolerance),
               static_cast<real>(4) * std::numeric_limits<real>::epsilon()),
      TimePoints * dr.rsMaxNumberSlipRateUpdates,
      stores && pointIndex < misc::NumBoundaryGaussPoints<Cfg>);

  // RateAndState::calcSlipRateAndTraction at the time point of the lane
  const real v = result.slipRate;
  const real mu = result.mu;
  const real strength = -mu * normalStress;
  const real dirTraction1 = slipDirection1 * absoluteTraction;
  const real dirTraction2 = slipDirection2 * absoluteTraction;
  const real divisor = strength + etaS * v;
  const real slipRate1 = v * dirTraction1 / divisor;
  const real slipRate2 = v * dirTraction2 / divisor;
  TractionResults<Cfg, Exec> tractionResults{};
  tractionResults.normalStress[pointIndex] = faultStresses.normalStress[pointIndex];
  tractionResults.traction1[pointIndex] = faultStresses.traction1[pointIndex] - etaS * slipRate1;
  tractionResults.traction2[pointIndex] = faultStresses.traction2[pointIndex] - etaS * slipRate2;

  // the imposed state and the slip, summed over the time points
  ImposedState<Cfg, Exec> contribution{};
  const real timeWeight = timeLane ? args.timeWeights[k] : static_cast<real>(0);
  common::postcomputeImposedStateFromPointValues<Cfg, common::RangeType::GPU>(
      contribution, tractionResults, impedances, quantities, timeWeight, pointIndex);
  if constexpr (FaultSubtractsOwnTrace<Cfg>) {
    common::subtractOwnTracesFromPointValues<Cfg, common::RangeType::GPU>(
        contribution, quantities, timeWeight, pointIndex);
  }
  const real slipWeight = timeLane ? args.deltaT[k] : static_cast<real>(0);
  const real sumNormal = lanes.sum(contribution.plus[QI::N][pointIndex]);
  const real sumTraction1 = lanes.sum(contribution.plus[QI::T1][pointIndex]);
  const real sumTraction2 = lanes.sum(contribution.plus[QI::T2][pointIndex]);
  const real sumPlusU = lanes.sum(contribution.plus[QI::U][pointIndex]);
  const real sumPlusV = lanes.sum(contribution.plus[QI::V][pointIndex]);
  const real sumPlusW = lanes.sum(contribution.plus[QI::W][pointIndex]);
  const real sumMinusU = lanes.sum(contribution.minus[QI::U][pointIndex]);
  const real sumMinusV = lanes.sum(contribution.minus[QI::V][pointIndex]);
  const real sumMinusW = lanes.sum(contribution.minus[QI::W][pointIndex]);
  const real sumSlip = lanes.sum(v * slipWeight);
  const real sumSlip1 = lanes.sum(slipRate1 * slipWeight);
  const real sumSlip2 = lanes.sum(slipRate2 * slipWeight);

  real slipRates[TimePoints];
  real frictions[TimePoints];
#pragma unroll
  for (std::uint32_t j = 0; j < TimePoints; ++j) {
    slipRates[j] = lanes.fromLane(v, j);
    frictions[j] = lanes.fromLane(mu, j);
  }

  // What the outputs read, loaded before anything is stored: the compiler cannot tell the arrays
  // of the layer apart, so a load after a store waits for it, and the read-modify-writes of the
  // outputs would follow each other one memory latency after the other.
  const bool energyFromSlipRate =
      dr.isFrictionEnergyRequired && !dr.energiesFromAcrossFaultVelocities;
  const bool abortCriteria = dr.isFrictionEnergyRequired && dr.isCheckAbortCriteraEnabled;
  bool ruptureTimePending{};
  real ruptureTime{};
  bool dynStressTimePending{};
  real dynStressTime{};
  real peakSlipRate{};
  real accumulatedSlip{};
  real slip1{};
  real slip2{};
  bool convergenceInner{};
  bool convergenceOuter{};
  // double, as the energy output keeps it
  double energySlip{};
  real timeSince{};
  if (lane == 0) {
    ruptureTimePending = data.ruptureTimePending[ltsFace][pointIndex];
    ruptureTime = data.ruptureTime[ltsFace][pointIndex];
    dynStressTimePending = data.dynStressTimePending[ltsFace][pointIndex];
    dynStressTime = data.dynStressTime[ltsFace][pointIndex];
    peakSlipRate = data.peakSlipRate[ltsFace][pointIndex];
    accumulatedSlip = data.accumulatedSlipMagnitude[ltsFace][pointIndex];
    slip1 = data.slip1[ltsFace][pointIndex];
    slip2 = data.slip2[ltsFace][pointIndex];
    convergenceInner = data.convergenceInner[ltsFace][pointIndex];
    convergenceOuter = data.convergenceOuter[ltsFace][pointIndex];
    if (energyFromSlipRate) {
      energySlip = data.energyData[ltsFace].accumulatedSlip[pointIndex];
    }
    if (abortCriteria) {
      timeSince = data.energyData[ltsFace].timeSinceSlipRateBelowThreshold[pointIndex];
    }
  }

  // the outputs over the time points, in their order, as FrictionLawDriver writes them
  {
    const real dynStressThreshold = muW + static_cast<real>(0.05) * (f0 - muW);
    real previousSlipRate = storedSlipRate;
    real previousMu = storedMu;
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      const auto times = common::subStepTimes<Cfg>(fullUpdateTime, args.deltaT, j);
      const auto rateTimes = common::slipRateTimes<Cfg>(times, false);
      constexpr real RuptureFrontThreshold = 0.001;
      if (ruptureTimePending && slipRates[j] > RuptureFrontThreshold) {
        ruptureTime = common::crossingTime<Cfg>(previousSlipRate,
                                                slipRates[j],
                                                RuptureFrontThreshold,
                                                rateTimes.previousPoint,
                                                rateTimes.point);
        ruptureTimePending = false;
      }
      if (ruptureTime > static_cast<real>(0.0) && ruptureTime <= times.point &&
          dynStressTimePending && frictions[j] <= dynStressThreshold) {
        dynStressTime = std::max(
            ruptureTime,
            common::crossingTime<Cfg>(
                previousMu, frictions[j], dynStressThreshold, times.previousPoint, times.point));
        dynStressTimePending = false;
      }
      peakSlipRate = std::max(peakSlipRate, slipRates[j]);
      energySlip += args.timeWeights[j] * slipRates[j];
      if (!ruptureTimePending) {
        timeSince = slipRates[j] < dr.terminatorSlipRateThreshold ? timeSince + args.deltaT[j]
                                                                  : static_cast<real>(0);
      } else {
        timeSince = std::numeric_limits<real>::infinity();
      }
      previousSlipRate = slipRates[j];
      previousMu = frictions[j];
    }
  }

  // the padded points without a thread: a zero imposed state
  if constexpr (LaunchedPoints < Points) {
    const std::uint32_t padded = LaunchedPoints + pointIndex * Lanes + lane;
    if (stores && padded < Points) {
#pragma unroll
      for (std::uint32_t q = 0; q < misc::NumQuantities<Cfg>; ++q) {
        data.imposedStatePlus[ltsFace][q * Points + padded] = 0;
        data.imposedStateMinus[ltsFace][q * Points + padded] = 0;
      }
    }
  }

  // the last time point is what a step leaves to the next one
  if (stores && lane == TimePoints - 1) {
    data.slipRateMagnitude[ltsFace][pointIndex] = v;
    data.mu[ltsFace][pointIndex] = mu;
    data.slipRate1[ltsFace][pointIndex] = slipRate1;
    data.slipRate2[ltsFace][pointIndex] = slipRate2;
    data.traction1[ltsFace][pointIndex] = tractionResults.traction1[pointIndex];
    data.traction2[ltsFace][pointIndex] = tractionResults.traction2[pointIndex];
  }

  if (stores && lane == 0) {
    ImposedState<Cfg, Exec> imposedState{};
    imposedState.plus[QI::N][pointIndex] = sumNormal;
    imposedState.plus[QI::T1][pointIndex] = sumTraction1;
    imposedState.plus[QI::T2][pointIndex] = sumTraction2;
    imposedState.plus[QI::U][pointIndex] = sumPlusU;
    imposedState.plus[QI::V][pointIndex] = sumPlusV;
    imposedState.plus[QI::W][pointIndex] = sumPlusW;
    imposedState.minus[QI::N][pointIndex] = sumNormal;
    imposedState.minus[QI::T1][pointIndex] = sumTraction1;
    imposedState.minus[QI::T2][pointIndex] = sumTraction2;
    imposedState.minus[QI::U][pointIndex] = sumMinusU;
    imposedState.minus[QI::V][pointIndex] = sumMinusV;
    imposedState.minus[QI::W][pointIndex] = sumMinusW;
    common::finalizeImposedState<Cfg, common::RangeType::GPU>(
        imposedState, data.imposedStatePlus[ltsFace], data.imposedStateMinus[ltsFace], pointIndex);

    data.accumulatedSlipMagnitude[ltsFace][pointIndex] = accumulatedSlip + sumSlip;
    data.slip1[ltsFace][pointIndex] = slip1 + sumSlip1;
    data.slip2[ltsFace][pointIndex] = slip2 + sumSlip2;
    data.ruptureTimePending[ltsFace][pointIndex] = ruptureTimePending;
    data.ruptureTime[ltsFace][pointIndex] = ruptureTime;
    data.dynStressTimePending[ltsFace][pointIndex] = dynStressTimePending;
    data.dynStressTime[ltsFace][pointIndex] = dynStressTime;
    data.peakSlipRate[ltsFace][pointIndex] = peakSlipRate;
    data.convergenceInner[ltsFace][pointIndex] = convergenceInner && result.converged;
    data.convergenceOuter[ltsFace][pointIndex] = convergenceOuter && result.converged;
    if (energyFromSlipRate) {
      data.energyData[ltsFace].accumulatedSlip[pointIndex] = energySlip;
    }
    if (abortCriteria) {
      data.energyData[ltsFace].timeSinceSlipRateBelowThreshold[pointIndex] = timeSince;
    }
    if constexpr (LawT::ResamplesStateVariable) {
      // over the points of the face (see resampleStateVar)
      resampleBuffer[pointIndex] = result.stateVariableBuffer;
    } else {
      data.stateVariable[ltsFace][pointIndex] = result.stateVariableBuffer;
    }
  }

  if constexpr (LawT::ResamplesStateVariable) {
    barrier();
    if (stores && lane == 0) {
      constexpr auto Dim0 = misc::dimSize<init::resample<Cfg>, 0>();
      constexpr auto Dim1 = misc::dimSize<init::resample<Cfg>, 1>();
      static_assert(Dim1 <= LaunchedPoints, "the resampling reads points without a thread");
      real resampled = 0;
      // (in full, see resampleVariable)
#pragma unroll
      for (std::uint32_t i = 0; i < Dim1; ++i) {
        resampled += args.resampleMatrix[pointIndex + i * Dim0] * resampleBuffer[i];
      }
      data.stateVariable[ltsFace][pointIndex] = stateVariable0 + resampled;
    }
  }

  if (stores && lane == 0 && dr.isFrictionEnergyRequired) {
    common::computeFrictionEnergy<Cfg, common::RangeType::GPU>(data.energyData[ltsFace],
                                                               data.qInterpolatedPlus[ltsFace],
                                                               data.qInterpolatedMinus[ltsFace],
                                                               data.impAndEta[ltsFace],
                                                               data.impedanceMatrices[ltsFace],
                                                               args.timeWeights,
                                                               args.spaceWeights,
                                                               data.godunovData[ltsFace],
                                                               dr.energiesFromAcrossFaultVelocities,
                                                               pointIndex);
  }
}

} // namespace seissol::dr::friction_law::gpu::coupled

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_COUPLEDTIMESOLVE_H_
