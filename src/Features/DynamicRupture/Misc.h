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
#include "Core/Common/MaterialType.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Numerical/GaussianNucleationFunction.h"
#include "Core/Numerical/VectorMath.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"

#include <array>
#include <cmath>
#include <cstddef>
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
 * The columns of a tensor of the points of a fault face, `TensorT` (a tensor of init:: whose first
 * index -- with the fused simulations -- runs over the padded points and whose last runs over the
 * columns, as QInterpolated and slipInterpolated), as the generated code lays them out: column
 * after column, the stride of the last index apart. Indexed as columns[c][i], as a two-dimensional
 * array would be, without taking the shape of one.
 */
template <typename TensorT, typename RealT>
class PointColumns {
  public:
  static constexpr std::size_t ColumnStride =
      TensorT::Stride[sizeof(TensorT::Stride) / sizeof(TensorT::Stride[0]) - 1];

  SEISSOL_HOSTDEVICE explicit PointColumns(RealT* data) : data_(data) {}

  /// the column `column`, whose entries are the padded points
  SEISSOL_HOSTDEVICE RealT* operator[](std::size_t column) const {
    return data_ + column * ColumnStride;
  }

  private:
  RealT* data_;
};

/**
 * A block of PointColumns of `TensorT` per time point of a step, as a side reads it at the points
 * of a fault face (QInterpolated): the blocks are the size of the tensor apart, which a layout may
 * round up past its columns so that every block starts aligned -- so they are not the rows of a
 * three-dimensional array of the columns and the points. Indexed as blocks[o][c][i].
 */
template <typename TensorT, typename RealT>
class PointColumnBlocks {
  public:
  static constexpr std::size_t BlockStride = TensorT::Size;

  SEISSOL_HOSTDEVICE explicit PointColumnBlocks(RealT* data) : data_(data) {}

  /// the block of the time point `block`
  SEISSOL_HOSTDEVICE PointColumns<TensorT, RealT> operator[](std::size_t block) const {
    return PointColumns<TensorT, RealT>(data_ + block * BlockStride);
  }

  private:
  RealT* data_;
};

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

namespace voigt {
/**
 * The six components of a symmetric second-order tensor, in Voigt order: the indices of a stress
 * given as six values -- an initial stress, a rotated stress, the argument of a rotation -- in
 * whatever frame it is written in. Where a quantity sits along the quantity axis of what a cell
 * transports is another matter, which TransportIndices answers.
 *
 * Use as:
 * ```
 * std::array<real, 6> stress;
 * real normalStress = stress[voigt::XX];
 * ```
 */
// plain indices into arrays of six values
// NOLINTNEXTLINE(cppcoreguidelines-use-enum-class)
enum VoigtIndices : uint32_t {
  XX = 0,
  YY = 1,
  ZZ = 2,
  XY = 3,
  YZ = 4,
  XZ = 5,
};
} // namespace voigt

/**
 * Where a fault of the configuration `Cfg` finds a quantity along the quantity axis of what a cell
 * transports: of what it interpolates at its points (QInterpolated), of the state it imposes and of
 * what a receiver on it reads. The code generator lays that tensor out (generated::Quantities). For
 * a solver whose flux is linear, it is the state, with the stress first and the velocity after it;
 * a damaged solid transports its strain, its velocity and the stress it evaluates, then its
 * internal variables.
 *
 * - U, V, W: the velocity in x, y and z;
 * - SXX ... SXZ: the stress, in Voigt order; N, T1 and T2 are the three of them the fault-normal
 *   Riemann problem is written in, which are the normal stress and the two tractions in the
 *   coordinates of the face;
 * - EXX ... EXZ: the strain, in Voigt order, and ALPHA and BREAKAGE, the internal variables, where
 * a material writes its rheology in them (a damaged solid); meaningless, and never read, elsewhere;
 * - FP, FU, FV and FW: the pressure and the velocity of the fluid of a poroelastic material;
 *   NoQuantity, which no quantity has, elsewhere.
 *
 * Use as:
 * ```
 * using QI = dr::misc::TransportIndices<Cfg>;
 * const auto normalStress = qInterpolated[QI::N];
 * ```
 */
template <typename Cfg>
struct TransportIndices {
  private:
  using Offsets = generated::Quantities<Cfg>;
  static constexpr bool Poroelastic = Cfg::MaterialType == model::MaterialType::Poroelastic;

  public:
  /// An index no quantity has.
  static constexpr uint32_t NoQuantity = std::numeric_limits<uint32_t>::max();

  static constexpr uint32_t U = Offsets::TransportVelocityOffset + 0;
  static constexpr uint32_t V = Offsets::TransportVelocityOffset + 1;
  static constexpr uint32_t W = Offsets::TransportVelocityOffset + 2;

  static constexpr uint32_t SXX = Offsets::TransportTractionOffset + voigt::XX;
  static constexpr uint32_t SYY = Offsets::TransportTractionOffset + voigt::YY;
  static constexpr uint32_t SZZ = Offsets::TransportTractionOffset + voigt::ZZ;
  static constexpr uint32_t SXY = Offsets::TransportTractionOffset + voigt::XY;
  static constexpr uint32_t SYZ = Offsets::TransportTractionOffset + voigt::YZ;
  static constexpr uint32_t SXZ = Offsets::TransportTractionOffset + voigt::XZ;
  static constexpr uint32_t N = SXX;
  static constexpr uint32_t T1 = SXY;
  static constexpr uint32_t T2 = SXZ;

  static constexpr uint32_t EXX = Offsets::TransportStrainOffset + voigt::XX;
  static constexpr uint32_t EYY = Offsets::TransportStrainOffset + voigt::YY;
  static constexpr uint32_t EZZ = Offsets::TransportStrainOffset + voigt::ZZ;
  static constexpr uint32_t EXY = Offsets::TransportStrainOffset + voigt::XY;
  static constexpr uint32_t EYZ = Offsets::TransportStrainOffset + voigt::YZ;
  static constexpr uint32_t EXZ = Offsets::TransportStrainOffset + voigt::XZ;
  static constexpr uint32_t ALPHA = Offsets::TransportInternalOffset + 0;
  static constexpr uint32_t BREAKAGE = Offsets::TransportInternalOffset + 1;

  // the poroelastic state has the stress, the velocity, the fluid pressure and the fluid velocity
  static constexpr uint32_t FP = Poroelastic ? 9 : NoQuantity;
  static constexpr uint32_t FU = Poroelastic ? 10 : NoQuantity;
  static constexpr uint32_t FV = Poroelastic ? 11 : NoQuantity;
  static constexpr uint32_t FW = Poroelastic ? 12 : NoQuantity;
};

/**
 * Whether a quantity on a fault of the configuration `Cfg` is a velocity, of the solid or of the
 * fluid, which the rows of the stresses of the flux of the fault normal read; the momentum rows
 * read the others.
 */
template <typename Cfg>
constexpr bool isVelocity(uint32_t quantity) {
  using QI = TransportIndices<Cfg>;
  return quantity == QI::U || quantity == QI::V || quantity == QI::W || quantity == QI::FU ||
         quantity == QI::FV || quantity == QI::FW;
}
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
  RealT thermalDiffusivity{0.0};
  RealT heatCapacity{0.0};
  RealT undrainedTPResponse{0.0};
  RealT initialTemperature{0.0};
  RealT initialPressure{0.0};
  // Prakash-Clifton regularization parameter
  RealT vStar{0.0};
  RealT prakashLength{0.0};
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
  /// whether a rate-and-state law solves the time points of a step at once on the device
  bool rsCoupledTimeSolve{false};
  bool isFrictionEnergyRequired{false};
  bool isCheckAbortCriteraEnabled{false};
  bool energiesFromAcrossFaultVelocities{false};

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
