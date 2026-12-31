// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_OPERATORLAYOUT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_OPERATORLAYOUT_H_

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "GeneratedCode/operatorlayout.h"

#include <cstddef>
#include <tuple>

namespace seissol {

/**
 * How a configuration `Cfg` stores the operator of a cell and the flux of a face: what its
 * options (Cfg::FactoredStar, Cfg::MaterialNodal, Cfg::Curvilinear) make of the tables the
 * generator writes for it (generated::OperatorTables). The flags sit here rather than beside the
 * cell data, because the fault reads them too and its own declarations cannot include the cell
 * data without a cycle. Each is also a variable template of its own name below, e.g.
 * NodalFlux<Cfg>.
 */
template <typename Cfg>
struct OperatorLayout {
  using Tables = generated::OperatorTables<Cfg>;

  /// Whether a cell carries the coefficients its operator is linear in together with the rows of
  /// its Jacobian, instead of the star matrices the two fold into. The configuration decides, and
  /// a solver that does not declare the decomposition keeps the matrices whatever it asks for.
  static constexpr bool FactoredStar = Cfg::FactoredStar && Tables::SolverNumCoefficients > 0;

  /// How many scalars the operator of a cell is linear in. The generator states it, since this is
  /// needed where a solver's declaration cannot be instantiated; StarOperands.h checks the two
  /// against each other.
  static constexpr std::size_t StarCoefficientCount = Tables::SolverNumCoefficients;

  /// Whether the material varies inside a cell, so that a cell carries one coefficient per sample
  /// point rather than one for itself. It needs the factored star, since the coefficients are what
  /// varies.
  static constexpr bool NodalMaterial = Cfg::MaterialNodal && FactoredStar;

  /// How many samples of the material a cell carries. One, where it does not vary inside the cell.
  static constexpr std::size_t MaterialSampleCount = Tables::MaterialSampleCount;

  /// How many points the operator is formed at, one where it is one per cell.
  static constexpr std::size_t OperatorPointCount = Tables::OperatorPointCount;

  /// How many scalars the source term of a cell is linear in, and whether it is formed where the
  /// material is sampled. A solver without a source term, or one that does not declare its
  /// decomposition, carries none.
  static constexpr std::size_t SourceCoefficientCount = Tables::SolverNumSourceCoefficients;
  static constexpr bool NodalSource = NodalMaterial && SourceCoefficientCount > 0;

  /// How many of those a cell carries a second time, as what a sample point deviates from the
  /// cell. A solver that factorises the source term into a solve it does once per cell needs them;
  /// one that applies it as a product reads the samples themselves and carries none.
  static constexpr std::size_t SourceDeviationCount = Tables::SolverNumSourceDeviations;
  static constexpr bool NodalSourceDeviation = NodalSource && SourceDeviationCount > 0;

  /// How many scalars the flux operator of a face is linear in, in the coordinates of that face,
  /// and at how many points of a face -- those of the rule its flux is integrated with -- it
  /// carries them. None, where the operator of a face is not those scalars.
  static constexpr std::size_t FluxCoefficientCount = Tables::FluxNumCoefficients;
  static constexpr std::size_t FluxFaceNodes = Tables::FaceNodes;

  /// How a face carries its flux where the material varies inside a cell, and so along its faces:
  /// as the handful of scalars above at every point of it (NodalFlux), where the flux is those in
  /// the one frame of the face. Otherwise -- a medium whose flux is more than that, or a cell that
  /// may be curved, whose faces have a frame of their own at every point -- in the interface
  /// variables of the face at its points (InterfaceFlux; model::InterfaceVariables): the normal and
  /// one matrix there, in global coordinates. A face lifts such a flux without material, so every
  /// cell of such a configuration is weight-adjusted (see WeightAdjustable).
  static constexpr bool NodalFlux = NodalMaterial && FluxCoefficientCount > 0;
  static constexpr bool InterfaceFlux = NodalMaterial && !NodalFlux;

  /// How many interface variables like a traction, and as many like a velocity, a cell has at a
  /// point of a face. Every configuration whose material varies inside a cell has them, since a
  /// face towards a medium of another kind takes them whatever the others do (see
  /// kernels::CoupledCorrectors).
  static constexpr std::size_t InterfacePairs = Tables::InterfacePairs;
  static constexpr std::size_t InterfaceVariableCount = 2 * InterfacePairs;

  /// Whether a face carries what a skin on it makes of the filtration of the cell itself on top of
  /// that: in a porous medium, whose pore pressure and filtration are a fourth pair of variables
  /// (see model::interfaceState).
  static constexpr bool InterfaceSkin = InterfaceFlux && InterfacePairs > Cell::Dim;

  /// Whether the flux of a face that is one matrix per side can have a part in the trace of the
  /// cell alone, which is not in the jump of the two traces: at a skin between two porous cells.
  /// The corrector of such a face runs once more, for that part, with the matrix for it (see
  /// CellLocalInformation::ownTraceFluxes and initializer::splitGodunovStates).
  static constexpr bool OwnTraceFluxes = Tables::OwnTraceFluxes;

  /// How many scalars the lift of a fault face reads at each quadrature point of it, and whether it
  /// does. The lift is the coefficient matrix of the fault normal, which is a handful of scalars of
  /// the face in its own coordinates for every material, so where the material varies inside a
  /// cell a fault face carries those at its points; otherwise it carries one matrix per side.
  static constexpr std::size_t FaultFluxCoefficientCount = Tables::FaultFluxNumCoefficients;
  static constexpr bool NodalFaultFlux = NodalMaterial && FaultFluxCoefficientCount > 0;

  /// Whether a cell may be curved. It then carries the rows of its inverse Jacobian at the points
  /// the operator is formed at, and a face the normal at its points; which cells are curved, the
  /// mesh decides (see geometry::MeshReader::geometryOrder). Every cell of such a configuration
  /// takes the form of a curved one, which on a straight-sided cell is the one it would have
  /// otherwise.
  static constexpr bool Curvilinear = Cfg::Curvilinear && NodalMaterial;

  /// Whether a cell can lift its fluxes without material and apply the inverse weight of its
  /// medium at the sample points afterwards: weight-adjusted DG (Chan, Hewett and Warburton 2017).
  /// The operator of a medium is the inverse of its weight times one without material, A = W^-1 B;
  /// the faces of such a cell lift their fluxes with B into a buffer of its own (LTS::FluxBuffer),
  /// and once all of them are in, the cell adds the buffer read at the sample points, times W^-1
  /// there, projected back (kernel::weightAdjust). Where the material jumps inside a cell, that
  /// keeps the scheme stable where lifting with the material at the face does not. It needs the
  /// material at the sample points and a medium that states its weight. A medium with memory
  /// variables takes the weight of its base material, and the rows its faces lift for the memory
  /// variables the relaxation frequencies. Which cells take it, the run decides (see
  /// seissol::initializer::ImpedanceSpread), but for the ones with a face whose flux is in its
  /// interface variables, which has no other form (InterfaceFlux, kernels::CoupledCorrectors).
  static constexpr bool WeightAdjustable = NodalMaterial && Tables::WeightAdjustable;

  /// Whether a cell takes that form whatever its material does.
  static constexpr bool AlwaysWeightAdjusted = InterfaceFlux;

  /// Whether the fault takes the subtraction of the normal flux of the cell's own trace on itself
  /// (the volume term of the corrector is in the strong form, see initializer::toCorrectorForm):
  /// its lift then applies the flux of the fault normal to the imposed state less the side's own
  /// trace, at the points of the fault, where it otherwise is the corrector of the face, at the
  /// points of the face. Where a cell may be curved, the scale of a point carries the surface
  /// Jacobian there, and the inverse of the Jacobian determinant where the cell is not
  /// weight-adjusted, which no quadrature integrates exactly; the lift and the subtraction cancel
  /// for a state that is continuous across a locked fault only where they are taken at the same
  /// points. A curved cell takes the momentum rows in the weak form (see kernels::CurvedSplit), so
  /// the fault subtracts its own trace in the velocity alone, and the lift applies the flux of the
  /// imposed state alone to those rows.
  static constexpr bool FaultSubtractsOwnTrace = Curvilinear;

  /// Whether the fault hands its cells the traction that the friction law imposes instead, as the
  /// trace of a neighbor (LTS::DRMapping, kernels::writeTractionTraces): the corrector of a fault
  /// face is then the one of any other face, with the flux of a free surface under that traction.
  /// Otherwise the fault lifts the flux of the imposed state into its cells itself
  /// (kernels::FaultLift): where the material varies along the face, the law imposes no traction
  /// polynomial that a trace could carry, and in a porous medium the flux reads more of the imposed
  /// state than its traction.
  static constexpr bool FaultHandsTraction = Tables::FaultHandsTraction;

  /// Whether a face of the free surface with gravity hands its cell, on a device, the pressure of
  /// what it displaces as the trace of a neighbor (GravitationalFreeSurfaceFace::pressureTrace;
  /// surfaceHandsPressure in the generator). It is then to the corrector as a fault that hands over
  /// its traction; and it follows from the traces of the time derivatives of the cell. Otherwise,
  /// and on the host, the local integral adds the flux that the displacement makes
  /// (kernels::LocalBoundary), and the displacement follows from the time derivatives themselves.
  static constexpr bool SurfaceHandsPressure = Tables::SurfaceHandsPressure;

  /// Whether what a cell writes on its faces, and its time integral, begin at a block of the memory
  /// of a device and have it to themselves up to the last one (paddedOutput), so that a kernel may
  /// fill these blocks (padsOutputs in the generator).
  static constexpr bool PadsOutputs = Tables::PadsOutputs;

  /// Whether a device has a second kernel for the correctors of the four faces of a cell, which
  /// takes the flux of a face from a few numbers of its waves instead of from a matrix
  /// (FACTORED_FLUX; kernels/waveflux.py in the generator), and how many of these numbers a face
  /// has, and a cell for all of its faces. The setup sets them next to the matrices, and says for
  /// which cells they are the flux (initializer::FluxNumbers, CellLocalInformation::factoredFlux).
  static constexpr std::size_t FluxNumbersPerFace = Tables::FluxNumbersPerFace;
  static constexpr std::size_t FluxNumbersPerCell = Tables::FluxNumbersPerCell;
  static constexpr bool FactoredFlux = FluxNumbersPerFace > 0;

  /// Whether the cells of a large layer are corrected faster on the device if they take the traces
  /// from the time integrals of their neighbors (kernels::ReadsNeighborIntegrals) than with
  /// finished ones. That is up to the architecture of the device, the order, the precision, and the
  /// medium (prefersIntegrals in codegen/kernels/aderdg/aderdg.py).
  static constexpr bool PrefersIntegrals = Tables::PrefersIntegrals;

  static_assert(Cfg::Curvilinear == Tables::Curvilinear,
                "The configuration and its generated code disagree about whether a cell may be "
                "curved.");
  static_assert(Tables::InterfaceFlux == InterfaceFlux,
                "The configuration and its generated code disagree about how a face carries its "
                "flux.");
  static_assert(!Cfg::Curvilinear || InterfaceFlux,
                "A curved face applies its flux in its interface variables, which this "
                "configuration does not.");
  static_assert(!Cfg::Curvilinear || NodalFaultFlux,
                "A curved fault face applies its lift at its points, which this configuration "
                "does not.");
  static_assert(!InterfaceFlux || WeightAdjustable,
                "A face with its flux in its interface variables lifts it without material, which "
                "needs a medium that states its weight.");
  static_assert(!FaultHandsTraction || !NodalMaterial,
                "A fault face hands its cells the traction as a trace, which holds one operator "
                "for the whole face against it.");
};

template <typename Cfg>
inline constexpr bool FactoredStar = OperatorLayout<Cfg>::FactoredStar;
template <typename Cfg>
inline constexpr std::size_t StarCoefficientCount = OperatorLayout<Cfg>::StarCoefficientCount;
template <typename Cfg>
inline constexpr bool NodalMaterial = OperatorLayout<Cfg>::NodalMaterial;
template <typename Cfg>
inline constexpr std::size_t MaterialSampleCount = OperatorLayout<Cfg>::MaterialSampleCount;
template <typename Cfg>
inline constexpr std::size_t OperatorPointCount = OperatorLayout<Cfg>::OperatorPointCount;
template <typename Cfg>
inline constexpr std::size_t SourceCoefficientCount = OperatorLayout<Cfg>::SourceCoefficientCount;
template <typename Cfg>
inline constexpr bool NodalSource = OperatorLayout<Cfg>::NodalSource;
template <typename Cfg>
inline constexpr std::size_t SourceDeviationCount = OperatorLayout<Cfg>::SourceDeviationCount;
template <typename Cfg>
inline constexpr bool NodalSourceDeviation = OperatorLayout<Cfg>::NodalSourceDeviation;
template <typename Cfg>
inline constexpr std::size_t FluxCoefficientCount = OperatorLayout<Cfg>::FluxCoefficientCount;
template <typename Cfg>
inline constexpr std::size_t FluxFaceNodes = OperatorLayout<Cfg>::FluxFaceNodes;
template <typename Cfg>
inline constexpr bool NodalFlux = OperatorLayout<Cfg>::NodalFlux;
template <typename Cfg>
inline constexpr bool InterfaceFlux = OperatorLayout<Cfg>::InterfaceFlux;
template <typename Cfg>
inline constexpr std::size_t InterfacePairs = OperatorLayout<Cfg>::InterfacePairs;
template <typename Cfg>
inline constexpr std::size_t InterfaceVariableCount = OperatorLayout<Cfg>::InterfaceVariableCount;
template <typename Cfg>
inline constexpr bool InterfaceSkin = OperatorLayout<Cfg>::InterfaceSkin;
template <typename Cfg>
inline constexpr bool OwnTraceFluxes = OperatorLayout<Cfg>::OwnTraceFluxes;
template <typename Cfg>
inline constexpr std::size_t FaultFluxCoefficientCount =
    OperatorLayout<Cfg>::FaultFluxCoefficientCount;
template <typename Cfg>
inline constexpr bool NodalFaultFlux = OperatorLayout<Cfg>::NodalFaultFlux;
template <typename Cfg>
inline constexpr bool Curvilinear = OperatorLayout<Cfg>::Curvilinear;
template <typename Cfg>
inline constexpr bool WeightAdjustable = OperatorLayout<Cfg>::WeightAdjustable;
template <typename Cfg>
inline constexpr bool AlwaysWeightAdjusted = OperatorLayout<Cfg>::AlwaysWeightAdjusted;
template <typename Cfg>
inline constexpr bool FaultSubtractsOwnTrace = OperatorLayout<Cfg>::FaultSubtractsOwnTrace;
template <typename Cfg>
inline constexpr bool FaultHandsTraction = OperatorLayout<Cfg>::FaultHandsTraction;
template <typename Cfg>
inline constexpr bool SurfaceHandsPressure = OperatorLayout<Cfg>::SurfaceHandsPressure;
template <typename Cfg>
inline constexpr std::size_t FluxNumbersPerFace = OperatorLayout<Cfg>::FluxNumbersPerFace;
template <typename Cfg>
inline constexpr std::size_t FluxNumbersPerCell = OperatorLayout<Cfg>::FluxNumbersPerCell;
template <typename Cfg>
inline constexpr bool FactoredFlux = OperatorLayout<Cfg>::FactoredFlux;
template <typename Cfg>
inline constexpr bool PrefersIntegrals = OperatorLayout<Cfg>::PrefersIntegrals;

/// In blocks of how many bytes a device moves its memory (OUTPUT_BLOCK in the generator).
inline constexpr std::size_t OutputBlock = 32;

/// How much room `reals` numbers take that a cell of the configuration `Cfg` writes: up to the end
/// of the last block of the memory in which some of them are, where the kernels of the
/// configuration may fill it (PadsOutputs).
template <typename Cfg>
constexpr std::size_t paddedOutput(std::size_t reals) {
  constexpr std::size_t Block = OutputBlock / sizeof(Real<Cfg>);
  return OperatorLayout<Cfg>::PadsOutputs ? (reals + Block - 1) / Block * Block : reals;
}

/// Whether some configuration of the build has a property of OperatorLayout, for the code that
/// runs before a cell has a configuration, or for all of them at once (e.g. the reader of the
/// mesh keeps the nodes of curved cells if one may be curved).
template <template <typename> class Property>
constexpr bool anyConfiguration() {
  return []<typename... Cfgs>(std::tuple<Cfgs...>*) {
    return (Property<Cfgs>::Value || ...);
  }(static_cast<std::tuple<SEISSOL_CONFIG_TYPES>*>(nullptr));
}

namespace operator_layout_detail {
/// OperatorLayout::Curvilinear, as anyConfiguration() takes a property
template <typename Cfg>
struct IsCurvilinear {
  static constexpr bool Value = OperatorLayout<Cfg>::Curvilinear;
};
/// OperatorLayout::NodalMaterial, as anyConfiguration() takes a property
template <typename Cfg>
struct IsNodalMaterial {
  static constexpr bool Value = OperatorLayout<Cfg>::NodalMaterial;
};
/// OperatorLayout::WeightAdjustable, as anyConfiguration() takes a property
template <typename Cfg>
struct IsWeightAdjustable {
  static constexpr bool Value = OperatorLayout<Cfg>::WeightAdjustable;
};
} // namespace operator_layout_detail

/// Whether a cell of some configuration of the build may be curved, its material vary inside it,
/// or it be weight-adjusted.
inline constexpr bool AnyCurvilinear = anyConfiguration<operator_layout_detail::IsCurvilinear>();
inline constexpr bool AnyNodalMaterial =
    anyConfiguration<operator_layout_detail::IsNodalMaterial>();
inline constexpr bool AnyWeightAdjustable =
    anyConfiguration<operator_layout_detail::IsWeightAdjustable>();

/// Whether the corrector of a cell applies the flux of a face of this type to the traces of the
/// face. Where the fault lifts the flux of a fault face itself, what the corrector applies there is
/// the subtraction of the normal flux of the cell's own trace alone, unless the fault takes that on
/// itself, too.
template <typename Cfg>
constexpr bool appliesFaceCorrector(FaceType faceType) {
  return !FaultSubtractsOwnTrace<Cfg> || faceType != FaceType::DynamicRupture;
}

/// Whether the map a boundary condition folds into the local flux solver -- the free surface with
/// gravity and the Dirichlet condition (BoundarySetup::foldsConditionIntoFluxSolver) -- is applied
/// apart from the corrector of the face: where that corrector reads the flux of the face at its
/// points for the cell's own side (NodalMaterial), which the map is none of. The setup then keeps
/// what the fold adds alone in that solver, and the local integral lifts it from the time integral
/// of the cell (foldedBoundaryFlux). On a face that may be curved, no one map per face states the
/// condition, and none is folded (LocalBoundary::applyToCurvedFace).
template <typename Cfg>
constexpr bool appliesFoldApart(FaceType faceType) {
  return NodalMaterial<Cfg> && !Curvilinear<Cfg> &&
         (faceType == FaceType::FreeSurfaceGravity || faceType == FaceType::Dirichlet);
}

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_OPERATORLAYOUT_H_
