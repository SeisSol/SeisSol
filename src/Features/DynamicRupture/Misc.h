// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "Core/Numerical/VectorMath.h"
#include "GeneratedCode/init.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>
#include <tuple>
#include <type_traits>

namespace seissol::dr::misc {

/// The friction laws, by the numbers that select them in the parameter file (`fl`). The number 2 is
/// deprecated and stands for 16; 101 is refused.
enum class FrictionLawType : uint32_t {
  NoFault = 0,
  LinearSlipWeakeningLegacy = 2,
  LinearSlipWeakening = 16,
  LinearSlipWeakeningBimaterial = 6,
  LinearSlipWeakeningTPApprox = 1058,
  RateAndStateAgingLaw = 3,
  RateAndStateSlipLaw = 4,
  RateAndStateFastVelocityWeakening = 103,
  ImposedSlipRatesYoffe = 33,
  ImposedSlipRatesGaussian = 34,
  ImposedSlipRatesDelta = 35,
  RateAndStateSevereVelocityWeakening = 7,
  RateAndStateAgingNucleation = 101,
};

/// Whether the friction law gives the slip rate itself, so that the fault has no strength.
constexpr bool imposesSlipRate(FrictionLawType type) {
  return type == FrictionLawType::ImposedSlipRatesYoffe ||
         type == FrictionLawType::ImposedSlipRatesGaussian ||
         type == FrictionLawType::ImposedSlipRatesDelta;
}

/**
 * Which normal stress of the waves (with the pressure that they give the pore fluid) the strength
 * of the fault is computed from (parameter `strengthnormalstress`). The one of the stress sources
 * is always that at the point.
 *
 * The cells on the two sides of a face of the fault differ in general. Their polynomials then
 * represent the near field of a slip that varies differently, and the normal stress on the face
 * changes with the slip, as it does not in the continuum. This part varies within the faces and
 * from one to the next. A strength that is proportional to the normal stress at the point feeds it
 * back into the slip: above a friction coefficient that depends on the shape of the cells, a
 * pattern on the scale of the faces grows with the slip, and lowers the mean strength. A polynomial
 * of a low degree over the face holds little of it (see friction_law::StrengthFit).
 */
enum class StrengthNormalStress : std::uint8_t {
  /// the one at the quadrature point
  Point,
  /// its average over the face
  Average,
  /// the linear function that fits it best over the face
  Linear
};

/// Which pore pressure the strength takes where a fault in a porous medium holds back the pore
/// fluid, so that the pressure differs on its two sides (parameter `strengthporepressure`; see
/// FaultSkin).
enum class StrengthPorePressure : std::uint8_t {
  /// the mean of both sides, as if the slip spread over the width of the core
  Mean,
  /// the larger one, as if the slip localized where the core is the weakest
  Maximum
};

// TODO: this can be moved to yateto headers
template <typename Tensor, int Dim>
constexpr uint32_t dimSize() noexcept {
  return Tensor::Stop[Dim] - Tensor::Start[Dim];
}

template <typename Tensor>
constexpr uint32_t leadDim() noexcept {
  return dimSize<Tensor, 0>();
}

/// The quadrature points of a face in the configuration `Cfg`, padded to the length of the vector
/// registers; with fused simulations, those of all of them, in which the simulation runs fastest.
template <typename Cfg>
inline constexpr uint32_t NumPaddedPoints =
    multisim::MultisimHelperWrapper<Cfg>::MultisimEnabled
        ? dimSize<init::QInterpolated<Cfg>, 0>() * dimSize<init::QInterpolated<Cfg>, 1>()
        : leadDim<init::QInterpolated<Cfg>>();
template <typename Cfg>
inline constexpr uint32_t NumPaddedPointsSingleSim =
    dimSize<init::QInterpolated<Cfg>, multisim::BasisDim<Cfg>>();
template <typename Cfg>
inline constexpr uint32_t NumQuantities =
    misc::dimSize<init::QInterpolated<Cfg>, multisim::BasisDim<Cfg> + 1>();

/*
 * Time integration point count
 */

template <typename Cfg>
inline constexpr uint32_t TimeSteps = Cfg::ConvergenceOrder;

/**
 * Face relations of a dynamic rupture face: 0 addresses the plus side, 1 the minus side. The
 * minus side carries the face orientation index of the shared face, which the canonical vertex
 * numbering pins to zero.
 */
static constexpr inline uint32_t NumFaceRelations = 2;

/**
 * Constants for Thermal Pressurization
 */
/// the grid point count is a parameter; this is what it defaults to
static constexpr uint32_t DefaultTpGridPoints = 60;
static constexpr double TpLogDz = 0.3;
static constexpr double TpMaxWaveNumber = 10.0;

/**
 * Number of gauss points on an element surface.
 */
template <typename Cfg>
inline constexpr uint32_t NumBoundaryGaussPoints =
    init::QInterpolated<Cfg>::Shape[multisim::BasisDim<Cfg>];

template <std::size_t I, typename F, typename TupleT>
constexpr F forEachElement(F&& functor, TupleT&& tuple) {
  // TODO: maybe forward here somehow?
  functor(std::get<I>(tuple), I);
  if constexpr (I + 1 < std::tuple_size_v<std::remove_reference_t<TupleT>>) {
    return forEachElement<I + 1>(std::forward<F>(functor), std::forward<TupleT>(tuple));
  }
  return std::forward<F>(functor);
}

template <typename TupleT, typename F>
constexpr F forEach(TupleT&& tuple, F&& functor) {
  return forEachElement<0>(std::forward<F>(functor), std::forward<TupleT>(tuple));
}

/// `base` to the power of `Exp`, which must not be negative.
template <int32_t Exp, typename T>
SEISSOL_HOSTDEVICE constexpr auto power(T base) -> T {
  if constexpr (Exp == 0) {
    return 1;
  }
  if constexpr (Exp == 1) {
    return base;
  }
  if constexpr (Exp == 2) {
    return base * base;
  }

  constexpr std::int32_t ILogExp = [&]() constexpr {
    auto val = Exp;
    for (std::int32_t i = 0; i < 64; ++i) {
      val /= 2;
      if (val == 0) {
        // (Exp == 0 is handled above)
        return i;
      }
    }
    return 64;
  }();

  T res = base;

#ifdef ACL_DEVICE
#pragma unroll
#endif
  for (std::int32_t i = ILogExp - 1; i >= 0; --i) {
    res *= res;
    if (((static_cast<std::uint32_t>(Exp) >> static_cast<std::uint32_t>(i)) & 1U) != 0) {
      res *= base;
    }
  }

  return res;
}

#pragma omp declare simd
template <typename T>
SEISSOL_HOSTDEVICE constexpr T square(T t) {
  return t * t;
}

/// The sum of the squares of the arguments, the components of a vector.
#pragma omp declare simd
template <typename T, typename... Tn>
SEISSOL_HOSTDEVICE constexpr T square(T t1, Tn... tn) {
  return square(t1) + square(tn...);
}

/**
 * Computes the magnitude of an N-dimensional vector
 * @return magnitude of the vector
 */
#pragma omp declare simd
template <typename T, typename... Tn>
SEISSOL_HOSTDEVICE constexpr T magnitude(T t1, Tn... tn) {
  static_assert((std::is_same_v<T, Tn> && ...), "All types need to be equal.");
  if constexpr (sizeof...(Tn) == 1) {
    return vmath::hypot(t1, tn...);
  }
  return std::sqrt(square(t1, tn...));
}

/**
 * The factor that scales a vector of the given magnitude to a unit vector. It is zero for a vector
 * that vanishes, and also for a subnormal magnitude, whose reciprocal can overflow.
 */
#pragma omp declare simd
template <typename T>
SEISSOL_HOSTDEVICE constexpr T inverseMagnitude(T magnitude) {
  return magnitude >= std::numeric_limits<T>::min() ? static_cast<T>(1.0) / magnitude
                                                    : static_cast<T>(0.0);
}

#pragma omp declare simd
template <typename T>
SEISSOL_HOSTDEVICE constexpr T clamp(T value, T minval, T maxval) {
#ifdef __HIP__
  return std::max(minval, std::min(maxval, value));
#else
  return std::clamp(value, minval, maxval);
#endif
}

/// Computes the unit vectors along strike and dip of a fault from its normal; the equations are
/// explained in docs/left-lateral-right-lateral-normal-reverse.rst.
void computeStrikeAndDipVectors(const CoordinateT& normal, CoordinateT& strike, CoordinateT& dip);

std::string_view frictionLawName(seissol::dr::misc::FrictionLawType type);

namespace quantity_indices {
/**
 * Defines the indices under which one can find a specific quantity.
 * XX, YY, ZZ, XY, YZ, XZ: stress; U, V, W: velocities. In the coordinates of a fault face, whose
 * axes are its normal and its two tangents, the traction on the fault has the names N, T1, T2.
 * FP, FU, FV, FW: pore pressure and relative fluid velocities, of a porous medium only.
 * Use as:
 * ```
 * using namespace dr::misc::quantity_indices;
 * real quantities[9];
 * real normalStress = quantities[N];
 * ```
 * */
// plain indices into the quantity arrays; the friction laws use them unqualified, also on the
// device
// NOLINTNEXTLINE(cppcoreguidelines-use-enum-class)
enum QuantityIndices : uint32_t {
  U = 6,
  V = 7,
  W = 8,
  N = 0,
  T1 = 3,
  T2 = 5,
  XX = 0,
  YY = 1,
  ZZ = 2,
  XY = 3,
  YZ = 4,
  XZ = 5,
  FP = 9,
  FU = 10,
  FV = 11,
  FW = 12,
};
} // namespace quantity_indices
} // namespace seissol::dr::misc

namespace seissol::initializer::parameters {
struct DRParameters;
} // namespace seissol::initializer::parameters

namespace seissol::dr {
// compile-time parameter; rather arbitrary (and just large enough for most cases). It's there to
// avoid us allocating dynamic arrays in the parameters.
constexpr std::size_t MaxNucleations = 16;

/// bound on the stress sources of a face, which are the nucleations plus the initial state
constexpr std::size_t MaxStressSources = MaxNucleations + 1;

/**
 * The fraction of a stress source that is in effect at the given time, for a source with the
 * given rise time and onset.
 *
 * The absolute value of the ramp, not its increment over the time step. The stress at a point is
 * therefore a function of the time alone: it does not depend on the sequence of time steps that
 * led there, nothing accumulates, and nothing has to be carried across a restart. A ramp that is
 * not monotone, or one that returns to zero, would be as admissible here as the smooth step is.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE RealT stressSourceFraction(RealT time,
                                                                    RealT t0,
                                                                    RealT s0) {
  if (t0 <= 0) {
    // without a rise time, a source is in full effect from its onset on
    return time >= s0 ? static_cast<RealT>(1.0) : static_cast<RealT>(0.0);
  }
  return gaussian_nucleation_function::smoothStep<RealT>(time - s0, t0);
}

/**
 * The stress sources of a fault: the nucleations the parameter file configures, then the initial
 * state. They share one storage array, indexed by ltsFace * stressSourceCount + source.
 *
 * The initial state comes last for two reasons. The configured nucleations keep the indices the
 * parameter file gives them, so nothing else has to be renumbered along with them; and the sum
 * over the sources then runs from the perturbations up to the state they perturb, which is the
 * order that costs the fewest digits.
 */
template <typename ParametersT>
SEISSOL_HOSTDEVICE constexpr std::uint32_t stressSourceCount(const ParametersT& parameters) {
  return parameters.nucleationCount + 1;
}

/// The parameters of the faults of a run that the kernels of the friction laws use, in the reals
/// `RealT` of a configuration. They are made from DRParameters, which the initializers and the
/// outputs take.
template <typename RealT>
struct FrictionLawParameters {
  RealT healingThreshold{-1.0};
  RealT tpProxyExponent{0.0};
  RealT rsF0{0.0};
  RealT rsB{0.0};
  RealT rsSr0{0.0};
  RealT rsInitialSlipRate1{0.0};
  RealT rsInitialSlipRate2{0.0};
  RealT muW{0.0};
  /// how fast the friction falls to the weakened one, see rs::FlashHeatingCurve
  RealT weakeningExponent{1.0};
  RealT thermalDiffusivity{0.0};
  RealT heatCapacity{0.0};
  RealT undrainedTPResponse{0.0};
  RealT initialTemperature{0.0};
  /// 1 / (T_w - T_0) (1/K), see rs::FlashTemperature; zero if the weakening temperature is infinite
  RealT inverseFlashRange{0.0};
  RealT initialPressure{0.0};
  /// the pressure of the pore fluid that fills a gap of a fault that opens, as a stress, negative
  /// like a compression: the initial one with thermal pressurization, else none; see opening::Gap
  RealT gapPressure{0.0};
  /// the storage (1/Pa) and the reference slip rate (m/s) of the dilatancy; see
  /// SegallRiceDilatancy
  RealT dilatancyStorage{0.0};
  RealT dilatancyReferenceSlipRate{0.0};
  /// the slip rate (m/s) that the flow stress of the shear zone is given at; see viscous_flow::Flow
  RealT flowReferenceSlipRate{1.0};
  // Prakash-Clifton regularization parameter
  RealT vStar{0.0};
  RealT prakashLength{0.0};
  /// the exponent of the nonlinear radiation damping; see nrd::Damping
  RealT dampingExponent{1.0};
  RealT terminatorSlipRateThreshold{0.0};
  RealT etaDamp{1.0};
  RealT etaDampEnd{std::numeric_limits<RealT>::infinity()};
  /// rise time of the forced rupture ramp, which is not one of the stress sources
  RealT forcedRuptureRiseTime{0.0};
  /// the rise time and the onset of a source are fields; see StressSourceRiseTime
  std::uint32_t sourceCount{1};
  std::uint32_t tpGridPoints{misc::DefaultTpGridPoints};
  std::uint32_t rsMaxNumberSlipRateUpdates{60};
  std::uint32_t rsNumberStateVariableUpdates{10};
  RealT rsSlipRateTolerance{1e-8};
  RealT rsStateTolerance{1e-8};
  bool isFrictionEnergyRequired{false};
  bool isCheckAbortCriteraEnabled{false};
  bool energiesFromAcrossFaultVelocities{false};
  /// where the strength takes the normal stress of the waves from, and the exponent of the further
  /// weight of the points if it is a fit; see friction_law::StrengthFit
  misc::StrengthNormalStress strengthNormalStress{misc::StrengthNormalStress::Point};
  std::uint32_t strengthNormalStressWeightExponent{0};
  /// which pore pressure the strength takes where the ones of both sides differ
  misc::StrengthPorePressure strengthPorePressure{misc::StrengthPorePressure::Mean};
  /// project the increments of the state variable onto the polynomials of the face; see
  /// StateResampling
  bool resampleState{true};
  /// how often a law with the collocation rule runs over the time points of a step; see
  /// FrictionTimeRule
  std::uint32_t timeSweeps{2};

  FrictionLawParameters() = default;
  explicit FrictionLawParameters(const seissol::initializer::parameters::DRParameters& parameters);
};

/**
 * The stress of a fault point at the given time, summed over the stress sources of its face.
 *
 * @param[in] sources the stress of every source of the face, i.e. the face's slice of the storage
 * array
 * @param[in] riseTimes the rise times of every source of the face, at its points
 * @param[in] onsets the onsets of every source of the face, at its points
 * @param[in] sourceCount the number of the sources (see stressSourceCount())
 * @param[in] pointIndex the point, an index below NumPaddedPoints
 * @param[in] time the simulation time (s)
 */
template <typename Cfg>
inline std::array<Real<Cfg>, 6>
    stressAtTime(const Real<Cfg> (*sources)[6][misc::NumPaddedPoints<Cfg>],
                 const Real<Cfg> (*riseTimes)[misc::NumPaddedPoints<Cfg>],
                 const Real<Cfg> (*onsets)[misc::NumPaddedPoints<Cfg>],
                 std::uint32_t sourceCount,
                 std::uint32_t pointIndex,
                 Real<Cfg> time) {
  std::array<Real<Cfg>, 6> stress{};
  for (std::uint32_t source = 0; source < sourceCount; ++source) {
    const auto fraction = stressSourceFraction<Real<Cfg>>(
        time, riseTimes[source][pointIndex], onsets[source][pointIndex]);
    for (std::size_t component = 0; component < stress.size(); ++component) {
      stress[component] += sources[source][component][pointIndex] * fraction;
    }
  }
  return stress;
}

/**
 * The pore pressure that the stress sources give the medium at a fault point at the given time,
 * summed as in stressAtTime(), whose arguments it takes, with the pore pressures of the sources in
 * place of their stresses; it is zero unless the medium is porous.
 */
template <typename Cfg>
inline Real<Cfg> pressureAtTime(const Real<Cfg> (*sources)[misc::NumPaddedPoints<Cfg>],
                                const Real<Cfg> (*riseTimes)[misc::NumPaddedPoints<Cfg>],
                                const Real<Cfg> (*onsets)[misc::NumPaddedPoints<Cfg>],
                                std::uint32_t sourceCount,
                                std::uint32_t pointIndex,
                                Real<Cfg> time) {
  Real<Cfg> pressure{};
  for (std::uint32_t source = 0; source < sourceCount; ++source) {
    pressure += sources[source][pointIndex] *
                stressSourceFraction<Real<Cfg>>(
                    time, riseTimes[source][pointIndex], onsets[source][pointIndex]);
  }
  return pressure;
}
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_
