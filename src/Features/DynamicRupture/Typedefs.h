// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_TYPEDEFS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_TYPEDEFS_H_

#include "Alignment.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/Kernels/OperandOf.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/damage/FaultImpedance.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

namespace seissol::dr {

/**
 * One scalar of the Riemann problem, read at a point of the fault.
 *
 * A material that varies along a face gives a different value at every quadrature point of it; one
 * that does not gives the same value everywhere and has no reason to store it more than once. Both
 * answer the same question -- what is this scalar at point `index` -- so a friction law is written
 * once and the storage follows the material. Where the value is one number the index never reaches
 * the array and the compiler hoists the read out of the point loop again, which is what it did when
 * the scalar was a plain member. `Points` is the number of points of a face, padded.
 */
template <bool Pointwise, std::size_t Points, typename T>
class PointScalar {
  public:
  static constexpr std::size_t Count = Pointwise ? Points : 1;

#pragma omp declare simd
  [[nodiscard]] SEISSOL_HOSTDEVICE constexpr T operator()(std::size_t index) const {
    return values_[Pointwise ? index : 0];
  }

  /// The same value at every point of the face.
  SEISSOL_HOSTDEVICE constexpr void fill(T value) {
    for (std::size_t point = 0; point < Count; ++point) {
      values_[point] = value;
    }
  }

  SEISSOL_HOSTDEVICE constexpr void set(std::size_t index, T value) {
    values_[Pointwise ? index : 0] = value;
  }

  private:
  T values_[Count]{};
};

/// Whether the fault reads its scalars per point, which it does exactly when the material is
/// allowed to vary within a cell.
template <typename Cfg>
constexpr bool PointwiseImpedances = NodalMaterial<Cfg>;

/// A scalar of the Riemann problem of a fault face of the configuration `Cfg`, per point or one
/// for the face (see PointScalar).
template <typename Cfg, bool Pointwise = PointwiseImpedances<Cfg>, typename T = Real<Cfg>>
using PointScalarOf = PointScalar<Pointwise, misc::NumPaddedPoints<Cfg>, T>;

/**
 * Stores the P and S wave impedances for an element and its neighbor as well as the eta values from
 * Carsten Uphoff's dissertation equation (4.51)
 */
template <typename Cfg, bool Pointwise>
struct ImpedancesAndEtaOf {
  /// how many points of the face have their own (see PointScalar)
  static constexpr std::size_t Count = PointScalarOf<Cfg, Pointwise>::Count;

  PointScalarOf<Cfg, Pointwise> zp;
  PointScalarOf<Cfg, Pointwise> zs;
  PointScalarOf<Cfg, Pointwise> zpNeig;
  PointScalarOf<Cfg, Pointwise> zsNeig;
  PointScalarOf<Cfg, Pointwise> etaP;
  PointScalarOf<Cfg, Pointwise> etaS;
  PointScalarOf<Cfg, Pointwise> invEtaS;
  PointScalarOf<Cfg, Pointwise> invZp;
  PointScalarOf<Cfg, Pointwise> invZs;
  PointScalarOf<Cfg, Pointwise> invZpNeig;
  PointScalarOf<Cfg, Pointwise> invZsNeig;
};

template <typename Cfg>
using ImpedancesAndEta = ImpedancesAndEtaOf<Cfg, PointwiseImpedances<Cfg>>;

/// How many points of a face of the configuration `Cfg` carry their own Riemann problem.
template <typename Cfg>
constexpr std::size_t ImpedancePoints = PointScalarOf<Cfg>::Count;

/**
 * The density and the wave speeds on one side of a fault, read at a point of it. What the fault
 * derives from the material beyond its Riemann problem -- the modulus that turns slip into seismic
 * moment, the stress components outside the Riemann problem the receivers reconstruct -- reads them
 * here, so that it sees the same material at a point as the impedances do. Stored in double, as
 * the members of the material are, where the impedances are real.
 */
template <typename Cfg, bool Pointwise>
struct WaveSpeedsOf {
  PointScalarOf<Cfg, Pointwise, double> density;
  PointScalarOf<Cfg, Pointwise, double> pWaveVelocity;
  PointScalarOf<Cfg, Pointwise, double> sWaveVelocity;
};

template <typename Cfg>
using WaveSpeeds = WaveSpeedsOf<Cfg, PointwiseImpedances<Cfg>>;

/**
 * One matrix of the Riemann problem, read at a point of the fault. The counterpart of PointScalar
 * for the quantities that are not scalars; a point gets a contiguous matrix so that a caller can
 * keep reading it as one.
 */
template <typename Cfg, bool Pointwise, std::size_t Size>
class PointMatrix {
  public:
  static constexpr std::size_t Count = Pointwise ? misc::NumPaddedPoints<Cfg> : 1;

  [[nodiscard]] SEISSOL_HOSTDEVICE constexpr const Real<Cfg>* at(std::size_t index) const {
    return values_[Pointwise ? index : 0];
  }

  [[nodiscard]] SEISSOL_HOSTDEVICE constexpr Real<Cfg>* at(std::size_t index) {
    return values_[Pointwise ? index : 0];
  }

  private:
  alignas(Alignment) Real<Cfg> values_[Count][Size]{};
};

/**
 * Stores the matrices of the Riemann problem of a fault face, for an element and its neighbor. The
 * admittances, eta and the lateral stress map generalize equation (4.51) from Carsten Uphoff's
 * dissertation to a Riemann problem that couples the traction components; the admittances turn a
 * traction into a velocity, and eta is the inverse of their sum. They are filled only for the
 * materials that have one, anisotropic and poroelastic ones. The traction averaging matrices are
 * filled for every material.
 */
template <typename Cfg, bool Pointwise>
struct ImpedanceMatricesOf {
  /// how many points of the face have their own (see PointMatrix)
  static constexpr std::size_t Count = PointScalarOf<Cfg, Pointwise>::Count;

  PointMatrix<Cfg, Pointwise, tensor::Zplus<Cfg>::size()> impedance;
  PointMatrix<Cfg, Pointwise, tensor::Zminus<Cfg>::size()> impedanceNeig;
  PointMatrix<Cfg, Pointwise, tensor::eta<Cfg>::size()> eta;
  /**
   * Maps a fault-local traction difference to the difference of the stress components which do not
   * take part in the fault-normal Riemann problem:
   *
   *   [d sigma_ss; d sigma_dd; d sigma_sd]
   *       = lateralStress * [d sigma_nn; d sigma_ns; d sigma_nd]
   *
   * For anisotropy this is C[{ss,dd,sd},{nn,ns,nd}] * Gamma^-1 with the Christoffel matrix Gamma of
   * the fault normal direction; for poroelasticity the traction carries a fourth component (the
   * fluid pressure) and the matrix is 3 x 4. Dense and column major, lateralStress[col * 3 + row].
   *
   * Only needed by the fault receiver output, and only filled for the materials that need the
   * matrix form -- for an isotropic elastic material the single relevant entry is
   * lambda / (lambda + 2 mu) = 1 - 2 (cs/cp)^2, which the output computes from the wave speeds.
   */
  PointMatrix<Cfg, Pointwise, 3 * tensor::Zminus<Cfg>::Shape[0]> lateralStress;
  /**
   * The traction averaging matrices b+ and b-: the weights with which the state of either side
   * enters the traction of the interface, tau = b+^T q+ + b-^T q-, stored in the layout of the
   * tractionPlusMatrix and tractionMinusMatrix tensors. The static frictional work of the energy
   * output contracts them for every material; the friction energy contracts them only for an
   * anisotropic one, where the normal traction enters the shear traction, and takes the same
   * weights from the scalar impedances otherwise. They follow from the impedances of a point
   * exactly as eta does, so they vary along the face wherever the impedances do.
   */
  PointMatrix<Cfg, Pointwise, tensor::tractionPlusMatrix<Cfg>::size()> tractionPlus;
  PointMatrix<Cfg, Pointwise, tensor::tractionMinusMatrix<Cfg>::size()> tractionMinus;
};

template <typename Cfg>
using ImpedanceMatrices = ImpedanceMatricesOf<Cfg, PointwiseImpedances<Cfg>>;

/**
 * What the side of a fault face takes out of the part of its own waves that the face does not read,
 * where the face computes at a lower order (see kernels::FaultConfigBoundary): an admittance, the
 * traction to the velocity (normal, tangent1, tangent2, in the coordinates of the fault), and its
 * inverse, the impedance. Dense and column major, as ImpedanceMatrices::lateralStress.
 *
 * It is one for the face, the mean of those of the medium at the points of the side, also where the
 * material varies inside a cell: what the face does not read is orthogonal to all it reads, and
 * only stays so if every point takes the same. Then it takes energy out of the cell, whatever the
 * admittance is.
 */
template <typename Cfg>
struct FaultAbsorption {
  static constexpr std::size_t Dim = 3;

  alignas(Alignment) Real<Cfg> admittance[Dim * Dim]{};
  alignas(Alignment) Real<Cfg> impedance[Dim * Dim]{};
};

/**
 * What a thread of the device keeps of a quantity at the point it handles: the single value of that
 * point. It is read and written with the index of the point, like the values of all points of a
 * face on the host (e.g. FaultStresses<Cfg, Executor::Host>), so that the code of both indexes
 * them alike; it needs not the index, which is the one of the point of the thread.
 */
template <typename T>
struct ThreadPointValue {
  T value{};

  SEISSOL_HOSTDEVICE constexpr T& operator[](std::size_t /*pointIndex*/) { return value; }
  SEISSOL_HOSTDEVICE constexpr const T& operator[](std::size_t /*pointIndex*/) const {
    return value;
  }
};

/**
 * Whether the Riemann problem at a fault of the configuration `Cfg` belongs to a point of a face
 * and an instant: where the moduli a wave sees follow the state rather than the material (a damaged
 * solid), the fault forms the impedance where it has the state, at every point and in every
 * timestep (see model::damage::nodalAdmittance), and keeps nothing of it between timesteps.
 */
template <typename Cfg>
constexpr bool NodalImpedance = Cfg::MaterialType == model::MaterialType::Damage;

/**
 * Whether the traction on a fault of the configuration `Cfg` has the pore pressure as a fourth
 * component, after the normal and the two tangential ones.
 */
template <typename Cfg>
constexpr bool PorousFault = Cfg::MaterialType == model::MaterialType::Poroelastic;

/// How many components the traction on a fault of the configuration `Cfg` has: the dimension of its
/// admittances and of eta.
template <typename Cfg>
constexpr std::uint32_t TractionCount = PorousFault<Cfg> ? 4 : 3;

/**
 * Whether the impedance of a fault of the configuration `Cfg` couples the fault-normal and the two
 * tangential directions. An anisotropic solid couples them, and a fault that computes as one of a
 * porous medium may have such a solid on its other side (see dr::faultConfig). So does every
 * material whose impedance belongs to the node: the tangent of a damaged stress mixes the two shear
 * modes and the normal one as an anisotropic stiffness does. Slip then need not run along the
 * traction that drives it, and it moves the normal traction as it goes, and with it the pore
 * pressure.
 */
template <typename Cfg>
constexpr bool CoupledImpedance = Cfg::MaterialType == model::MaterialType::Anisotropic ||
                                  PorousFault<Cfg> || NodalImpedance<Cfg>;

/// Whether the matrices of a fault face of the configuration `Cfg` (ImpedanceMatrices) hold this
/// impedance, which the media of its two sides make once for all timesteps. Between damaged solids,
/// the friction law forms the matrices of a point itself (NodalImpedance), and the scalar
/// impedances (ImpedancesAndEta) are those of the undamaged moduli; everything else uses the scalar
/// ones alone.
template <typename Cfg>
constexpr bool FullFaultImpedance = CoupledImpedance<Cfg> && !NodalImpedance<Cfg>;

/**
 * What the impedance of a node of a fault face of the configuration `Cfg` needs from the material
 * of its two sides, where it belongs to the node (NodalImpedance): per point where the material
 * varies inside a cell, as the scalars of the face are (PointScalar), and once for the face
 * elsewhere; at(index) reads it at a point either way. Nothing where the impedance belongs to the
 * face.
 */
template <typename Cfg, bool Pointwise>
struct NodalImpedanceParametersOf {
  using Parameters = model::damage::NodalImpedanceParameters<Real<Cfg>>;
  static constexpr std::size_t Count = PointScalarOf<Cfg, Pointwise>::Count;

  [[nodiscard]] SEISSOL_HOSTDEVICE constexpr const Parameters& at(std::size_t index) const {
    return values[Pointwise ? index : 0];
  }

  Parameters values[Count]{};
};

struct NoNodalImpedanceParameters {};
template <typename Cfg>
using NodalImpedanceParameters =
    std::conditional_t<NodalImpedance<Cfg>,
                       NodalImpedanceParametersOf<Cfg, PointwiseImpedances<Cfg>>,
                       NoNodalImpedanceParameters>;

/// NodalImpedance, as anyConfiguration() takes a property
template <typename Cfg>
struct HasNodalImpedance {
  static constexpr bool Value = NodalImpedance<Cfg>;
};

/// Whether a side of a face of the configuration `Cfg` may be a damaged solid while the face is not
/// one (see faultConfig()).
template <typename Cfg>
constexpr bool MayMeetDamagedSide = !NodalImpedance<Cfg> && anyConfiguration<HasNodalImpedance>();

/**
 * The background stress of a damaged side of a fault face of the configuration `Cfg` that is not
 * damaged itself (MayMeetDamagedSide), i.e. the stress of its undamaged solid under its initial
 * strain (DamageMaterial::backgroundStress): in the coordinates of the fault, in Voigt order; zero
 * where neither side is damaged. The face reads the perturbation of it alone, so that it belongs to
 * the initial stress of the fault. Per point as NodalImpedanceParametersOf.
 */
template <typename Cfg, bool Pointwise>
struct SideBackgroundOf {
  static constexpr std::size_t Count = PointScalarOf<Cfg, Pointwise>::Count;

  [[nodiscard]] constexpr const std::array<double, 6>& at(std::size_t index) const {
    return values[Pointwise ? index : 0];
  }

  std::array<std::array<double, 6>, Count> values{};
};

struct NoSideBackground {};
template <typename Cfg>
using SideBackground = std::conditional_t<MayMeetDamagedSide<Cfg>,
                                          SideBackgroundOf<Cfg, PointwiseImpedances<Cfg>>,
                                          NoSideBackground>;

/**
 * The Riemann problem at the points of a fault face, where it belongs to them (NodalImpedance):
 * the admittances of both sides, the eta they make and the map onto the stress outside the Riemann
 * problem (as ImpedanceMatrices has them, dense and column major), per point. The precomputation of
 * a timestep forms them, and the way back and the energy of the same timestep read them; they live
 * with the stresses of the timestep, which derive from them, and are empty, and free as a base,
 * elsewhere.
 */
template <typename Cfg, Executor Executor, bool Nodal = NodalImpedance<Cfg>>
struct FaultImpedances {};

template <typename Cfg>
struct FaultImpedances<Cfg, Executor::Host, true> {
  alignas(Alignment) Real<Cfg> admittance[9][misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) Real<Cfg> admittanceNeig[9][misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) Real<Cfg> eta[9][misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) Real<Cfg> lateralStress[9][misc::NumPaddedPoints<Cfg>]{};
};

template <typename Cfg>
struct FaultImpedances<Cfg, Executor::Device, true> {
  ThreadPointValue<Real<Cfg>> admittance[9]{};
  ThreadPointValue<Real<Cfg>> admittanceNeig[9]{};
  ThreadPointValue<Real<Cfg>> eta[9]{};
  ThreadPointValue<Real<Cfg>> lateralStress[9]{};
};

/// The stresses of a face (Pa) in its coordinates: normal, along both tangents, and the pore
/// pressure. A friction law takes those that the waves cause while the fault holds, and the sum of
/// the stress sources in this form. On the host, for all points of the face; on the device, for the
/// point of the thread (see ThreadPointValue).
template <typename Cfg, Executor Executor>
struct FaultStresses;

/// The tractions that a friction law leaves (Pa), in the coordinates of the face, for the points
/// that FaultStresses has. The normal one and the pore pressure (which has a meaning in a porous
/// medium only) differ from those of FaultStresses only if the impedance couples the fault-normal
/// and the tangential directions (see CoupledImpedance): they start as the trial values (see
/// common::initializeTractionResults), and a friction law only has to overwrite them if it changes
/// them.
template <typename Cfg, Executor Executor>
struct TractionResults;

/// Sums up what a friction law imposes on both sides of a face over the time points of a step, each
/// with its weight: per quantity in the coordinates of the face, for the points of FaultStresses.
template <typename Cfg, Executor Executor>
struct ImposedState;

/// The stresses at all points of a face, on the host.
template <typename Cfg>
struct FaultStresses<Cfg, Executor::Host> : FaultImpedances<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real normalStress[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction1[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction2[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real fluidPressure[misc::NumPaddedPoints<Cfg>]{};
};

/// The tractions after the friction solve at all points of a face, on the host.
template <typename Cfg>
struct TractionResults<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real normalStress[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction1[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction2[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real fluidPressure[misc::NumPaddedPoints<Cfg>]{};
};

/// The states to impose at all points of a face, on the host.
template <typename Cfg>
struct ImposedState<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real plus[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real minus[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>]{};
};

/// The stresses at the point of a thread, on the device.
template <typename Cfg>
struct FaultStresses<Cfg, Executor::Device> : FaultImpedances<Cfg, Executor::Device> {
  using real = Real<Cfg>;

  ThreadPointValue<real> normalStress{};
  ThreadPointValue<real> traction1{};
  ThreadPointValue<real> traction2{};
  ThreadPointValue<real> fluidPressure{};
};

/// The tractions after the friction solve at the point of a thread, on the device.
template <typename Cfg>
struct TractionResults<Cfg, Executor::Device> {
  using real = Real<Cfg>;

  ThreadPointValue<real> normalStress{};
  ThreadPointValue<real> traction1{};
  ThreadPointValue<real> traction2{};
  ThreadPointValue<real> fluidPressure{};
};

/// The states to impose at the point of a thread, on the device.
template <typename Cfg>
struct ImposedState<Cfg, Executor::Device> {
  using real = Real<Cfg>;

  ThreadPointValue<real> plus[misc::NumQuantities<Cfg>]{};
  ThreadPointValue<real> minus[misc::NumQuantities<Cfg>]{};
};

} // namespace seissol::dr

namespace seissol {

/// Which fault face of the mesh (see MeshReader::getFault()) a face of the storage is, in which
/// copy of the cells, and which side of its two cells it is. A face between two ranks lies on both
/// of them; the outputs and the energies count it where its plus side is (plusSideOnThisRank).
struct DRFaceInformation {
  std::size_t meshFace{};
  std::size_t copy{};
  std::uint8_t plusSide{};
  std::uint8_t minusSide{};
  /// how the minus side sees the face (see dr::misc::NumFaceRelations); always 1
  std::uint8_t faceRelation{};
  bool plusSideOnThisRank{};
  //! the layers of the cells of the plus and of the minus side, one of which may be a ghost cell,
  //! by their colors; set with the layout, before the clusters, which wait for these cells
  std::array<std::size_t, 2> cellLayers{};
  //! the configurations the cells of the plus and of the minus side compute in, one of which the
  //! face computes in (see dr::faultConfig)
  std::array<ConfigId, 2> sideConfigs{};
};

/// A side of a face of a fault that computes in another configuration than the face (see
/// FaultSides).
struct FaultSideInformation {
  std::size_t meshFace{};
  std::size_t copy{};
  //! 0 for the plus side of the face, 1 for the minus side
  std::uint8_t side{};
  //! whether the cell of the side is on this rank, so that it takes what the face imposes on it
  bool onThisRank{true};
};

/// What the interpolation to the points of a face, and the energies, need of it: the transposed
/// rotation of the unknowns into the coordinates of the face (dataTinvT), the matrices that average
/// the tractions of both sides to the one at the fault, and twice its area (m^2).
template <typename Cfg>
struct DRGodunovData {
  // the rotation into the coordinates of the fault, transposed: one for the face, or one per point
  // where the face may be curved
  Real<Cfg> dataTinvT[MayBeCurved<Cfg> ? seissol::tensor::TinvTPoints<Cfg>::size()
                                       : seissol::tensor::TinvT<Cfg>::size()]{};
  // When integrating quantities over the fault
  // we need to integrate over each physical element.
  // The integration is effectively done in the reference element, and the scaling factor of
  // the transformation, the surface Jacobian (e.g. |n^e(\chi)| in eq. (35) of Uphoff et al. (2023))
  // is incorporated. This explains the factor 2 (doubledSurfaceArea)
  //
  // Uphoff, C., May, D. A., & Gabriel, A. A. (2023). A discontinuous Galerkin method for
  // sequences of earthquakes and aseismic slip on multiple faults using unstructured curvilinear
  // grids. Geophysical Journal International, 233(1), 586-626.
  double doubledSurfaceArea{};
  // A face that may be curved has a surface Jacobian of its own at each of its points, which an
  // integral over the face weighs the point with; a plane face has doubledSurfaceArea at every
  // point. Zero at the points the padding adds.
  Real<Cfg> surfaceJacobians[MayBeCurved<Cfg>
                                 ? seissol::dr::misc::NumPaddedPoints<Cfg> / Cfg::NumSimulations
                                 : 1]{};

  [[nodiscard]] const auto&
      at(kernels::OperandOf<Cfg, tensor::TinvT, tensor::TinvTPoints> /*operand*/) const {
    return dataTinvT;
  }
};

/// What the friction solver sums up at each point of a face for the energies of the fault (see
/// FaultEnergies), if the run needs them (DRParameters::isFrictionEnergyRequired).
template <typename Cfg>
struct DREnergyOutput {
  /// the jump of the velocities across the fault, integrated over time (m): along the normal and
  /// both tangents of the face
  Real<Cfg> slip[seissol::tensor::slipInterpolated<Cfg>::size()]{};
  // The next two are sums over the whole simulation of increments that do not change sign, of the
  // slip rate magnitude and of the frictional power; in single precision, the small ones after the
  // slip has stopped would fall below the rounding of the sums and be lost, which biases the
  // seismic moment and the potency low
  /// the magnitude of the slip rate, integrated over time (m)
  double accumulatedSlip[seissol::dr::misc::NumPaddedPoints<Cfg>]{};
  /// the work of the friction (J), the quadrature weight and the area of the face included
  double frictionalEnergy[seissol::dr::misc::NumPaddedPoints<Cfg>]{};
  /// the time since the slip rate fell below the threshold of the abort criteria (s): zero while
  /// it is above, infinite before the rupture
  Real<Cfg> timeSinceSlipRateBelowThreshold[seissol::dr::misc::NumPaddedPoints<Cfg>]{};

  static std::vector<seissol::io::datatype::StructDatatype::MemberInfo> datatypeLayout() {
    return {
        seissol::io::datatype::StructDatatype::MemberInfo{
            "slip",
            offsetof(DREnergyOutput, slip),
            seissol::io::datatype::inferDatatype<decltype(slip)>()},
        seissol::io::datatype::StructDatatype::MemberInfo{
            "accumulatedSlip",
            offsetof(DREnergyOutput, accumulatedSlip),
            seissol::io::datatype::inferDatatype<decltype(accumulatedSlip)>()},
        seissol::io::datatype::StructDatatype::MemberInfo{
            "frictionalEnergy",
            offsetof(DREnergyOutput, frictionalEnergy),
            seissol::io::datatype::inferDatatype<decltype(frictionalEnergy)>()},
        seissol::io::datatype::StructDatatype::MemberInfo{
            "timeSinceSlipRateBelowThreshold",
            offsetof(DREnergyOutput, timeSinceSlipRateBelowThreshold),
            seissol::io::datatype::inferDatatype<decltype(timeSinceSlipRateBelowThreshold)>()},
    };
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_TYPEDEFS_H_
