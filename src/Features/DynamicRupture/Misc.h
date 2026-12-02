// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"
#include "Kernels/Precision.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <tuple>
#include <type_traits>

namespace seissol::dr::misc {

/**
 * Stores the different types of friction laws
 * The values resemble the identifiers used in the old fortran implementation.
 * And they are still used in the parameter file like that.
 */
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

// TODO: this can be moved to yateto headers
template <typename Tensor, int Dim>
constexpr uint32_t dimSize() noexcept {
  return Tensor::Stop[Dim] - Tensor::Start[Dim];
}

template <typename Tensor>
constexpr uint32_t leadDim() noexcept {
  return dimSize<Tensor, 0>();
}

/**
 * Number of gauss points padded to match the vector register length.
 */
static constexpr inline uint32_t NumPaddedPoints =
    multisim::MultisimEnabled
        ? dimSize<init::QInterpolated, 0>() * dimSize<init::QInterpolated, 1>()
        : leadDim<init::QInterpolated>();
static constexpr inline uint32_t NumPaddedPointsSingleSim =
    dimSize<init::QInterpolated, multisim::BasisFunctionDimension>();
static constexpr inline uint32_t NumQuantities =
    misc::dimSize<init::QInterpolated, multisim::BasisFunctionDimension + 1>();

/*
 * Time integration point count
 */

static constexpr inline uint32_t TimeSteps = ConvergenceOrder;

/**
 * Face relations of a dynamic rupture face: 0 addresses the plus side, 1 the minus side. The
 * minus side carries the face orientation index of the shared face, which the canonical vertex
 * numbering pins to zero.
 */
static constexpr inline uint32_t NumFaceRelations = 2;

/**
 * Constants for Thermal Pressurization
 */
static constexpr uint32_t NumTpGridPoints = 60;
static constexpr double TpLogDz = 0.3;
static constexpr double TpMaxWaveNumber = 10.0;

/**
 * Number of gauss points on an element surface.
 */
static constexpr uint32_t NumBoundaryGaussPoints =
    init::QInterpolated::Shape[multisim::BasisFunctionDimension];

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

/**
 * Compute base^exp
 * @param base
 * @return
 */
#pragma omp declare simd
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
    if ((Exp & (1 << i)) != 0) {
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

/**
 * Computes a squared sum of an N-dimensional vector
 * @return magnitude of the vector
 */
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
    return std::hypot(t1, tn...);
  }
  return std::sqrt(square(t1, tn...));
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

/**
 * Create strike and dip unit vectors give a fault normal vector
 * Note: equations are explained in documentation -> left-lateral-right-lateral-normal-reverse
 * @param normal
 * @param strike
 * @param dip
 */
void computeStrikeAndDipVectors(const CoordinateT& normal, CoordinateT& strike, CoordinateT& dip);

std::string frictionLawName(seissol::dr::misc::FrictionLawType type);

// NOLINTBEGIN (-cppcoreguidelines-use-enum-class)

namespace voigt {
/**
 * The six components of a symmetric second-order tensor, in Voigt order.
 *
 * These address a six-element array that holds a stress by construction --
 * an initial stress, a rotated stress, the argument of a rotation kernel --
 * in whatever frame that array is written in. They say nothing about where a
 * quantity sits in what a cell transports; QuantityIndices does that, and the
 * two are kept apart so that a six-element stress and a column of the
 * transport layout cannot be addressed with the same spelling.
 *
 * Use as:
 * ```
 * std::array<real, 6> stress;
 * real normalStress = stress[voigt::XX];
 * ```
 * */
enum VoigtIndices : std::uint32_t {
  XX = 0,
  YY = 1,
  ZZ = 2,
  XY = 3,
  YZ = 4,
  XZ = 5,
};
} // namespace voigt

namespace quantity_indices {
/**
 * Defines the indices under which one can find a specific quantity along the
 * quantity axis of what a cell transports.
 * U, V, W: Velocities in x, y, z direction.
 * SXX ... SXZ: stress, in Voigt order.
 * N, T1, T2: traction in normal and fault aligned directions.
 * Use as:
 * ```
 * using namepace dr::misc::quantity_indices;
 * real quantities[9];
 * real normalStress = quantities[N];
 * ```
 * */
enum QuantityIndices : uint32_t {
  // Where the velocity and the traction sit in what crosses a face. The
  // codegen says, because it is the codegen that lays the tensor out: for
  // every solver whose flux is linear these are six and zero, which is what
  // stood here before it was asked.
  U = generated::TransportVelocityOffset + 0,
  V = generated::TransportVelocityOffset + 1,
  W = generated::TransportVelocityOffset + 2,
  // The stress a face reads, in Voigt order, in the frame the transported
  // tensor is given in. For every solver whose flux is linear these are the
  // first six columns, which is where they always were; for one that carries
  // its stress they are the columns it carries it in.
  SXX = generated::TransportTractionOffset + 0,
  SYY = generated::TransportTractionOffset + 1,
  SZZ = generated::TransportTractionOffset + 2,
  SXY = generated::TransportTractionOffset + 3,
  SYZ = generated::TransportTractionOffset + 4,
  SXZ = generated::TransportTractionOffset + 5,
  // The three of those the fault-normal Riemann problem is written in.
  N = SXX,
  T1 = SXY,
  T2 = SXZ,
  // The strain, in Voigt order, where a material writes its rheology in one.
  // Meaningless, and never read, where there is none.
  EXX = generated::TransportStrainOffset + 0,
  EYY = generated::TransportStrainOffset + 1,
  EZZ = generated::TransportStrainOffset + 2,
  EXY = generated::TransportStrainOffset + 3,
  EYZ = generated::TransportStrainOffset + 4,
  EXZ = generated::TransportStrainOffset + 5,
  // The state's own variables, for a solver that transports them because a
  // face needs them. Meaningless, and never read, where there are none.
  ALPHA = generated::TransportInternalOffset + 0,
  BREAKAGE = generated::TransportInternalOffset + 1,
  FP = 9,
  FU = 10,
  FV = 11,
  FW = 12,
};
} // namespace quantity_indices
} // namespace seissol::dr::misc

// NOLINTEND ()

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
SEISSOL_HOSTDEVICE inline real stressSourceFraction(real time, real t0, real s0) {
  if (t0 <= 0) {
    // without a rise time, a source is in full effect from its onset on
    return time >= s0 ? static_cast<real>(1.0) : static_cast<real>(0.0);
  }
  return gaussianNucleationFunction::smoothStep<real>(time - s0, t0);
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

/**
 * Friction law parameters, as used in the kernels.
 * For separation of concerns (and using the `real` datatype), prefer this one
 * to the one in the Initializer/Parameters.
 */
struct FrictionLawParameters {
  real healingThreshold{-1.0};
  real tpProxyExponent{0.0};
  real rsF0{0.0};
  real rsB{0.0};
  real rsSr0{0.0};
  real rsInitialSlipRate1{0.0};
  real rsInitialSlipRate2{0.0};
  real muW{0.0};
  real thermalDiffusivity{0.0};
  real heatCapacity{0.0};
  real undrainedTPResponse{0.0};
  real initialTemperature{0.0};
  real initialPressure{0.0};
  // Prakash-Clifton regularization parameter
  real vStar{0.0};
  real prakashLength{0.0};
  real terminatorSlipRateThreshold{0.0};
  real etaDamp{1.0};
  real etaDampEnd{std::numeric_limits<real>::infinity()};
  /// rise time of the forced rupture ramp, which is not one of the stress sources
  real forcedRuptureRiseTime{0.0};
  /// the rise time and the onset of a source are fields; see StressSourceRiseTime
  std::uint32_t sourceCount{1};
  std::uint32_t rsMaxNumberSlipRateUpdates{60};
  std::uint32_t rsNumberStateVariableUpdates{10};
  real rsSlipRateTolerance{1e-8};
  real rsStateTolerance{1e-8};
  bool isFrictionEnergyRequired{false};
  bool isCheckAbortCriteraEnabled{false};
  bool energiesFromAcrossFaultVelocities{false};

  FrictionLawParameters() = default;
  explicit FrictionLawParameters(const seissol::initializer::parameters::DRParameters& parameters);
};

/**
 * The stress of a fault point at the given time, summed over the stress sources of its face.
 *
 * @param[in] sources the stress of every source of the face, i.e. the face's slice of the
 *                    storage array
 * @param[in] riseTimes the rise time of every source of the face, at this point
 * @param[in] onsets the onset of every source of the face, at this point
 */
inline std::array<real, 6> stressAtTime(const real (*sources)[6][misc::NumPaddedPoints],
                                        const real (*riseTimes)[misc::NumPaddedPoints],
                                        const real (*onsets)[misc::NumPaddedPoints],
                                        std::uint32_t sourceCount,
                                        std::uint32_t pointIndex,
                                        real time) {
  std::array<real, 6> stress{};
  for (std::uint32_t source = 0; source < sourceCount; ++source) {
    const real fraction =
        stressSourceFraction(time, riseTimes[source][pointIndex], onsets[source][pointIndex]);
    for (std::size_t component = 0; component < stress.size(); ++component) {
      stress[component] += sources[source][component][pointIndex] * fraction;
    }
  }
  return stress;
}
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_MISC_H_
