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
  /// needed where a solver's declaration cannot be instantiated; MaterialOperators.h checks the two
  /// against each other.
  static constexpr std::size_t StarCoefficientCount = Tables::SolverNumCoefficients;

  /// Whether the solver reads the material of a cell at the points it is sampled at, one set of its
  /// parameters per point, rather than the coefficients of a factored operator there (a damaged
  /// material, whose step evaluates its response at the points).
  static constexpr bool NodalParameters = Cfg::MaterialNodal && Tables::NodalParameters;

  /// Whether the material varies inside a cell, so that a cell carries one coefficient per sample
  /// point rather than one for itself. It needs the factored star, since the coefficients are what
  /// varies, or a solver that reads its parameters per point (NodalParameters).
  static constexpr bool NodalMaterial = Cfg::MaterialNodal && (FactoredStar || NodalParameters);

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
  /// cell of such a configuration is weight-adjusted (see WeightAdjustable). A solver that reads
  /// its parameters per point does neither: it builds the flux of a face from a table of its own
  /// (kernels::FluxSolverFromTable), from the material of the cell.
  static constexpr bool NodalFlux = NodalMaterial && FluxCoefficientCount > 0 && !NodalParameters;
  static constexpr bool InterfaceFlux = NodalMaterial && !NodalFlux && !NodalParameters;

  /// How many interface variables like a traction, and as many like a velocity, a cell has at a
  /// point of a face. Every configuration whose material varies inside a cell has them, since a
  /// face towards a medium of another kind takes them whatever the others do, and so does every one
  /// of a damaged material (see kernels::CoupledCorrectors).
  static constexpr std::size_t InterfacePairs = Tables::InterfacePairs;
  static constexpr std::size_t InterfaceVariableCount = 2 * InterfacePairs;

  /// Whether a face carries what a skin on it makes of the filtration of the cell itself on top of
  /// that: in a porous medium, whose pore pressure and filtration are a fourth pair of variables
  /// (see model::interfaceState).
  static constexpr bool InterfaceSkin = InterfaceFlux && InterfacePairs > Cell::Dim;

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
  static constexpr bool Curvilinear = Cfg::Curvilinear && NodalMaterial && !NodalParameters;

  /// Whether a cell of a solver that reads its parameters per point (NodalParameters: a damaged
  /// material) may be curved. It carries its metric at the points its step evaluates the response
  /// at, which its recursion and its volume term apply there, and a face its normal and its scale
  /// at the points its flux is integrated at; the cell is weight-adjusted with its Jacobian
  /// determinant (see the codegen damage.py, _configureCurved). Of the scheme of Curvilinear, only
  /// the fault applies to it: a fault face carries its rotation per point, and the lift per point
  /// of PointwiseFaultFlux; no split volume term, and the fault subtracts nothing of the cell's own
  /// trace (FaultSubtractsOwnTrace), as the cell's corrector skips a fault face anyway.
  static constexpr bool CurvedParameters = Cfg::Curvilinear && NodalParameters;

  /// Whether a cell of the configuration may be curved, either way: what the mesh, the time step
  /// and the outputs ask, which take a cell through its map wherever it is curved. A fault face
  /// then carries its rotation into the coordinates of the fault and back at each of its points,
  /// and its surface Jacobian there.
  static constexpr bool MayBeCurved = Curvilinear || CurvedParameters;

  /// How many scalars the lift of a fault face reads at each of its points, and whether it does:
  /// those of NodalFaultFlux, or, for a damaged cell that may be curved, the scale of a point for
  /// the velocity and the same over the density for the traction (see the codegen damage.py,
  /// pointwiseFaultFlux). The face then stores its rotation and those scalars (FaultFluxLayout).
  static constexpr std::size_t PointwiseFaultFluxCount = Tables::PointwiseFaultFluxNumCoefficients;
  static constexpr bool PointwiseFaultFlux = NodalMaterial && PointwiseFaultFluxCount > 0;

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

  static_assert(Cfg::Curvilinear == Tables::Curvilinear,
                "The configuration and its generated code disagree about whether a cell may be "
                "curved.");
  static_assert(Tables::InterfaceFlux == InterfaceFlux,
                "The configuration and its generated code disagree about how a face carries its "
                "flux.");
  static_assert(!Curvilinear || InterfaceFlux,
                "A curved face applies its flux in its interface variables, which this "
                "configuration does not.");
  static_assert(!Cfg::Curvilinear || MayBeCurved,
                "A curved cell takes its operator at its samples, which this configuration does "
                "not.");
  static_assert(!Cfg::Curvilinear || PointwiseFaultFlux,
                "A curved fault face applies its lift at its points, which this configuration "
                "does not.");
  static_assert(!NodalFaultFlux || PointwiseFaultFluxCount == FaultFluxCoefficientCount,
                "A lift per point of the scalars of the fault normal reads those scalars.");
  static_assert(!InterfaceFlux || WeightAdjustable,
                "A face with its flux in its interface variables lifts it without material, which "
                "needs a medium that states its weight.");
};

template <typename Cfg>
inline constexpr bool FactoredStar = OperatorLayout<Cfg>::FactoredStar;
template <typename Cfg>
inline constexpr std::size_t StarCoefficientCount = OperatorLayout<Cfg>::StarCoefficientCount;
template <typename Cfg>
inline constexpr bool NodalMaterial = OperatorLayout<Cfg>::NodalMaterial;
template <typename Cfg>
inline constexpr bool NodalParameters = OperatorLayout<Cfg>::NodalParameters;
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
inline constexpr std::size_t FaultFluxCoefficientCount =
    OperatorLayout<Cfg>::FaultFluxCoefficientCount;
template <typename Cfg>
inline constexpr bool NodalFaultFlux = OperatorLayout<Cfg>::NodalFaultFlux;
template <typename Cfg>
inline constexpr bool Curvilinear = OperatorLayout<Cfg>::Curvilinear;
template <typename Cfg>
inline constexpr bool CurvedParameters = OperatorLayout<Cfg>::CurvedParameters;
template <typename Cfg>
inline constexpr bool MayBeCurved = OperatorLayout<Cfg>::MayBeCurved;
template <typename Cfg>
inline constexpr std::size_t PointwiseFaultFluxCount = OperatorLayout<Cfg>::PointwiseFaultFluxCount;
template <typename Cfg>
inline constexpr bool PointwiseFaultFlux = OperatorLayout<Cfg>::PointwiseFaultFlux;
template <typename Cfg>
inline constexpr bool WeightAdjustable = OperatorLayout<Cfg>::WeightAdjustable;
template <typename Cfg>
inline constexpr bool AlwaysWeightAdjusted = OperatorLayout<Cfg>::AlwaysWeightAdjusted;
template <typename Cfg>
inline constexpr bool FaultSubtractsOwnTrace = OperatorLayout<Cfg>::FaultSubtractsOwnTrace;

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
/// OperatorLayout::MayBeCurved, as anyConfiguration() takes a property
template <typename Cfg>
struct IsMayBeCurved {
  static constexpr bool Value = OperatorLayout<Cfg>::MayBeCurved;
};
/// OperatorLayout::NodalMaterial, as anyConfiguration() takes a property
template <typename Cfg>
struct IsNodalMaterial {
  static constexpr bool Value = OperatorLayout<Cfg>::NodalMaterial;
};
/// OperatorLayout::NodalParameters, as anyConfiguration() takes a property
template <typename Cfg>
struct IsNodalParameters {
  static constexpr bool Value = OperatorLayout<Cfg>::NodalParameters;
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
/// Whether a cell of some configuration of the build may be curved, in the scheme of Curvilinear
/// or as one that reads its parameters per point (CurvedParameters).
inline constexpr bool AnyMayBeCurved = anyConfiguration<operator_layout_detail::IsMayBeCurved>();
inline constexpr bool AnyNodalMaterial =
    anyConfiguration<operator_layout_detail::IsNodalMaterial>();
inline constexpr bool AnyNodalParameters =
    anyConfiguration<operator_layout_detail::IsNodalParameters>();
inline constexpr bool AnyWeightAdjustable =
    anyConfiguration<operator_layout_detail::IsWeightAdjustable>();

/// Whether the corrector of a cell applies the flux of a face of this type to the traces of the
/// face. A fault face supplies its flux through the fault, so what the corrector applies there is
/// the subtraction of the normal flux of the cell's own trace alone, unless the fault takes that on
/// itself.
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
