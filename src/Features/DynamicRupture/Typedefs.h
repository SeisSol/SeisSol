// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_TYPEDEFS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_TYPEDEFS_H_

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::dr {

/**
 * Whether the strength of a fault of the configuration `Cfg` can take the normal stress of the
 * waves as a fit over the face (see misc::StrengthNormalStress). Not where the impedance couples
 * the fault-normal and the tangential directions: there, the slip rate at a point moves the normal
 * stress at that point, and the friction solve takes that up point by point. The normal stress that
 * the waves bring already holds the part that this motion takes away again, so that both have to be
 * the ones at the point.
 */
template <typename Cfg>
constexpr bool CanFitNormalStress = Cfg::MaterialType != model::MaterialType::Anisotropic;

/// Whether the media on both sides of a fault of the configuration `Cfg` have pores with a fluid.
template <typename Cfg>
constexpr bool HasPoreFluid = Cfg::MaterialType == model::MaterialType::Poroelastic;

/**
 * Stores the P and S wave impedances for an element and its neighbor as well as the eta values from
 * Carsten Uphoff's dissertation equation (4.51)
 */
template <typename Cfg>
struct ImpedancesAndEta {
  Real<Cfg> zp{};
  Real<Cfg> zs{};
  Real<Cfg> zpNeig{};
  Real<Cfg> zsNeig{};
  Real<Cfg> etaP{};
  Real<Cfg> etaS{};
  Real<Cfg> invEtaS{};
  Real<Cfg> invZp{};
  Real<Cfg> invZs{};
  Real<Cfg> invZpNeig{};
  Real<Cfg> invZsNeig{};
};

/**
 * The impedances of both sides of a face as matrices, for the materials that need them: anisotropic
 * and poroelastic ones. `impedance` (plus side) and `impedanceNeig` (minus side) hold the
 * admittances, which turn a traction into a velocity; `eta` is the inverse of their sum. This
 * generalizes equation (4.51) from Carsten Uphoff's dissertation.
 */
template <typename Cfg>
struct ImpedanceMatrices {
  alignas(Alignment) Real<Cfg> impedance[tensor::Zplus<Cfg>::size()] = {};
  alignas(Alignment) Real<Cfg> impedanceNeig[tensor::Zminus<Cfg>::size()] = {};
  alignas(Alignment) Real<Cfg> eta[tensor::eta<Cfg>::size()] = {};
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
  alignas(Alignment) Real<Cfg> lateralStress[3 * tensor::Zminus<Cfg>::Shape[0]] = {};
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

/// The pore pressures (Pa) on the two sides of a face, which only a fault that holds back the pore
/// fluid keeps apart (see FaultSkin), for the points that FaultStresses has. Media without pores
/// have none.
template <typename Cfg, Executor Executor, bool = HasPoreFluid<Cfg>>
struct SidePressures {};

/// The stresses of a face (Pa) in its coordinates: normal, along both tangents, and the pore
/// pressure that the strength takes (with a skin, see FrictionLawParameters::strengthPorePressure).
/// A friction law takes those that the waves cause while the fault holds, and the sum of the stress
/// sources in this form. On the host, for all points of the face; on the device, for the point of
/// the thread (see ThreadPointValue).
template <typename Cfg, Executor Executor>
struct FaultStresses;

/// The tractions that a friction law leaves (Pa), in the coordinates of the face, for the points
/// that FaultStresses has. The normal one differs from that of FaultStresses only if the impedance
/// couples the fault-normal and the tangential directions, as in anisotropic materials: it starts
/// as the trial value (see common::initializeTractionResults), and a friction law only has to
/// overwrite it if it changes the normal stress.
template <typename Cfg, Executor Executor>
struct TractionResults;

/// Sums up what a friction law imposes on both sides of a face over the time points of a step, each
/// with its weight: per quantity in the coordinates of the face, for the points of FaultStresses.
template <typename Cfg, Executor Executor>
struct ImposedState;

/// The pore pressures at all points of a face, on the host.
template <typename Cfg>
struct SidePressures<Cfg, Executor::Host, true> {
  using real = Real<Cfg>;

  alignas(Alignment) real plus[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real minus[misc::NumPaddedPoints<Cfg>]{};
};

/// The stresses at all points of a face, on the host.
template <typename Cfg>
struct FaultStresses<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real normalStress[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction1[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction2[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real fluidPressure[misc::NumPaddedPoints<Cfg>]{};
  SidePressures<Cfg, Executor::Host> sidePressures{};
};

/// The tractions after the friction solve at all points of a face, on the host.
template <typename Cfg>
struct TractionResults<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real normalStress[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction1[misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real traction2[misc::NumPaddedPoints<Cfg>]{};
};

/// The states to impose at all points of a face, on the host.
template <typename Cfg>
struct ImposedState<Cfg, Executor::Host> {
  using real = Real<Cfg>;

  alignas(Alignment) real plus[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>]{};
  alignas(Alignment) real minus[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>]{};
};

/// The pore pressures at the point of a thread, on the device.
template <typename Cfg>
struct SidePressures<Cfg, Executor::Device, true> {
  using real = Real<Cfg>;

  ThreadPointValue<real> plus{};
  ThreadPointValue<real> minus{};
};

/// The stresses at the point of a thread, on the device.
template <typename Cfg>
struct FaultStresses<Cfg, Executor::Device> {
  using real = Real<Cfg>;

  ThreadPointValue<real> normalStress{};
  ThreadPointValue<real> traction1{};
  ThreadPointValue<real> traction2{};
  ThreadPointValue<real> fluidPressure{};
  SidePressures<Cfg, Executor::Device> sidePressures{};
};

/// The tractions after the friction solve at the point of a thread, on the device.
template <typename Cfg>
struct TractionResults<Cfg, Executor::Device> {
  using real = Real<Cfg>;

  ThreadPointValue<real> normalStress{};
  ThreadPointValue<real> traction1{};
  ThreadPointValue<real> traction2{};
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
  //! whether one side of the face is a ghost cell, i.e. the face waits for the halo exchange (set
  //! with the layout, before the clusters)
  bool readsGhost{};
};

/// What the interpolation to the points of a face, and the energies, need of it: the transposed
/// rotation of the unknowns into the coordinates of the face (dataTinvT), the matrices that average
/// the tractions of both sides to the one at the fault, and twice its area (m^2).
template <typename Cfg>
struct DRGodunovData {
  Real<Cfg> dataTinvT[seissol::tensor::TinvT<Cfg>::size()]{};
  Real<Cfg> tractionPlusMatrix[seissol::tensor::tractionPlusMatrix<Cfg>::size()]{};
  Real<Cfg> tractionMinusMatrix[seissol::tensor::tractionMinusMatrix<Cfg>::size()]{};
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
