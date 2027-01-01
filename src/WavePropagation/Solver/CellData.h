// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CELLDATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CELLDATA_H_

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Data.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cstddef>
#include <cstdint>

// The data of the cells of the wave propagation, and of their faces, in the storages of the cells
// and of the boundary faces (see WavePropagation/Solver/Storage.h, BoundaryStorage.h). A record
// says itself where it holds the operands of the generated kernels (`at`, see kernels::OperandOf),
// for the solvers (kernels::bindOperands) as well as for the batches of the devices.
namespace seissol {

namespace cell_data {
/// The entries of a row of the inverse Jacobian a cell keeps (LocalIntegrationData::
/// referenceGradients): one per dimension, at every point of the operator for a curved cell, none
/// where the cell carries its star matrices assembled.
template <typename Cfg>
constexpr std::size_t referenceGradientCount() {
  if constexpr (!FactoredStar<Cfg>) {
    return 0;
  } else if constexpr (Curvilinear<Cfg>) {
    return Cell::Dim * OperatorPointCount<Cfg>;
  } else {
    return Cell::Dim;
  }
}

/// The entries of the matrices a cell keeps at the points of a face where that carries its flux in
/// its interface variables (LocalIntegrationData::interfaceFlux), and of what a skin on the face
/// adds in a porous medium (LocalIntegrationData::interfaceSkin).
template <typename Cfg>
constexpr std::size_t interfaceFluxSize() {
  return InterfaceFlux<Cfg>
             ? FluxFaceNodes<Cfg> * InterfaceVariableCount<Cfg> * InterfaceVariableCount<Cfg>
             : 0;
}
template <typename Cfg>
constexpr std::size_t interfaceSkinSize() {
  return InterfaceSkin<Cfg> ? FluxFaceNodes<Cfg> * InterfaceVariableCount<Cfg> : 0;
}
/// The entries of what the condition of a boundary face that may be curved keeps at the points of
/// the face (ExteriorState), and of the normal at the nodes of a displaced surface and the weights
/// of the stress in its normal component there (GravitationalFreeSurfaceFace); none in a
/// configuration without curved cells.
template <typename Cfg>
constexpr std::size_t exteriorMapSize() {
  if constexpr (Curvilinear<Cfg>) {
    return seissol::tensor::exteriorMap<Cfg>::size();
  } else {
    return 0;
  }
}
template <typename Cfg>
constexpr std::size_t exteriorOffsetSize() {
  if constexpr (Curvilinear<Cfg>) {
    return seissol::tensor::exteriorOffset<Cfg>::size();
  } else {
    return 0;
  }
}
template <typename Cfg>
constexpr std::size_t surfaceNormalSize() {
  if constexpr (Curvilinear<Cfg>) {
    return seissol::tensor::surfaceNormal<Cfg>::size();
  } else {
    return 0;
  }
}
template <typename Cfg>
constexpr std::size_t surfaceStressSize() {
  if constexpr (Curvilinear<Cfg>) {
    return seissol::tensor::surfaceStress<Cfg>::size();
  } else {
    return 0;
  }
}
/// The alignment of what a cell carries at points, its own ones or those of its faces, where its
/// material varies: where these are a whole number of vectors, the generated kernels take each such
/// array to start aligned, on a device those that copy it in blocks of 16 bytes.
template <typename Cfg>
constexpr std::size_t pointwiseAlignment() {
  return NodalMaterial<Cfg> ? Alignment : alignof(Real<Cfg>);
}
/// The alignment of what a face carries in its interface variables, where it does.
template <typename Cfg>
constexpr std::size_t interfaceAlignment() {
  return InterfaceFlux<Cfg> ? Alignment : alignof(Real<Cfg>);
}
} // namespace cell_data

/// What the predictor, the local integration and the correctors of the faces of a cell read besides
/// its unknowns and its traces, as initializer::initializeCellLocalMatrices() sets it up. The
/// kernels of the device find the members by their offsets from the address of the struct.
template <typename Cfg>
struct alignas(Alignment) LocalIntegrationData {
  // star matrices, where the cell carries them assembled
  Real<Cfg> starMatrices[3]
                        [zeroGuard(FactoredStar<Cfg> ? 0 : seissol::tensor::star<Cfg>::size(0))]{};

  // the rows of the inverse Jacobian and the coefficients of the material, where it does not
  // (FactoredStar): the kernels scale the fixed structures of the operator by them. A curved cell
  // has the rows at every point the operator is formed at.
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> referenceGradients[3][zeroGuard(cell_data::referenceGradientCount<Cfg>())]{};
  // one per coefficient, and where the material varies inside the cell one per sample point of it.
  // The sample index is the faster one, so that a coefficient's samples lie together the way the
  // kernel reads them.
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> materialCoefficients[zeroGuard(FactoredStar<Cfg> ? StarCoefficientCount<Cfg> : 0)]
                                    [zeroGuard(FactoredStar<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};

  // The scalars the source term is linear in, at the sample points, where a cell forms it from the
  // material it carries rather than from one matrix.
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> sourceCoefficients[zeroGuard(NodalSource<Cfg> ? SourceCoefficientCount<Cfg> : 0)]
                                  [zeroGuard(NodalSource<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};
  // What a sample point deviates from the source term the cell carries for itself, for a solver
  // that factorises that term into a solve of its own.
  alignas(cell_data::pointwiseAlignment<Cfg>()) Real<
      Cfg> sourceDeviation[zeroGuard(NodalSourceDeviation<Cfg> ? SourceDeviationCount<Cfg> : 0)]
                          [zeroGuard(NodalSourceDeviation<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};

  // the operator the corrector of a face applies to the cell's own trace of it, with the rotation
  // folded in. Where the flux reads the material at the points of a face, the corrector reads what
  // the face carries there instead (see below), on the host and on the device alike; there, a face
  // whose boundary condition folds its map into this operator keeps that part alone, which the
  // local integral applies (appliesFoldApart), and no kernel reads it on the other faces. Where a
  // column is a whole number of vectors (the four quantities of an acoustic medium), the kernels
  // that fold a boundary map into it store it aligned; every face of it starts aligned then, as the
  // whole does.
  alignas(Alignment) Real<Cfg> nApNm1[4][seissol::tensor::AplusT<Cfg>::size()]{};

  // Where the material varies along a face, the flux operator does too, and a face carries the
  // scalars it is built from at the points of that face its flux is integrated at, rather than the
  // matrix they fold into: one set, which the corrector applies to the jump of the two traces of
  // the face (see initializer::correctorScalars). The rotation into the face coordinates those
  // scalars are stated in is kept apart; the inverse follows from it inside the kernel.
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> fluxCoefficients[zeroGuard(NodalFlux<Cfg> ? Cell::NumFaces : 0)]
                                [zeroGuard(NodalFlux<Cfg> ? FluxCoefficientCount<Cfg> : 0)]
                                [zeroGuard(NodalFlux<Cfg> ? FluxFaceNodes<Cfg> : 0)]{};
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> faceRotation[zeroGuard(NodalFlux<Cfg> ? Cell::NumFaces : 0)]
                            [zeroGuard(NodalFlux<Cfg> ? seissol::tensor::T<Cfg>::size() : 0)]{};

  // Where the flux is more than such scalars, or the face may be curved (InterfaceFlux), a face
  // carries it in its interface variables instead: at every point the scaled outward normal, by its
  // components, and the matrix that makes the state at the face, less the one of the cell, of the
  // jump of the variables of the two sides; in a porous medium also what a skin on the face makes
  // of the filtration of the cell itself (see initializer::InterfaceFace).
  alignas(cell_data::interfaceAlignment<Cfg>())
      Real<Cfg> faceNormal[zeroGuard(InterfaceFlux<Cfg> ? Cell::NumFaces : 0)]
                          [zeroGuard(InterfaceFlux<Cfg> ? Cell::Dim : 0)]
                          [zeroGuard(InterfaceFlux<Cfg> ? FluxFaceNodes<Cfg> : 0)]{};
  alignas(cell_data::interfaceAlignment<Cfg>()) Real<Cfg> interfaceFlux[zeroGuard(
      InterfaceFlux<Cfg> ? Cell::NumFaces : 0)][zeroGuard(cell_data::interfaceFluxSize<Cfg>())]{};
  alignas(cell_data::interfaceAlignment<Cfg>()) Real<Cfg> interfaceSkin[zeroGuard(
      InterfaceSkin<Cfg> ? Cell::NumFaces : 0)][zeroGuard(cell_data::interfaceSkinSize<Cfg>())]{};

  // Where a cell may be curved, 1 / J at the points the operator is formed at, which the inverse
  // weight of the cell carries on top of the one of its medium, and J there, which its volume term
  // carries (see initializer::CurvedCell, kernels::CurvedSplit).
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> weightScale[zeroGuard(Curvilinear<Cfg> ? OperatorPointCount<Cfg> : 0)]{};
  alignas(cell_data::pointwiseAlignment<Cfg>())
      Real<Cfg> jacobian[zeroGuard(Curvilinear<Cfg> ? OperatorPointCount<Cfg> : 0)]{};

  // solver-specific data
  using SolverData = seissol::kernels::SolverOf<Cfg>::LocalData;
  SolverData specific;

  // Where the operands of the kernels are: what a face has comes by the face, which the kernels for
  // all faces of a cell have as an index of the operand.

  template <template <typename> class... TensorT>
  using Is = kernels::OperandOf<Cfg, TensorT...>;

  [[nodiscard]] const auto& at(Is<tensor::star> /*operand*/, std::size_t dim) const
    requires(!FactoredStar<Cfg>)
  {
    return starMatrices[dim];
  }
  [[nodiscard]] const auto& at(Is<tensor::referenceGradients> /*operand*/, std::size_t dim) const
    requires FactoredStar<Cfg>
  {
    return referenceGradients[dim];
  }
  // one set for the whole cell; one entry per coefficient
  [[nodiscard]] const Real<Cfg>* at(Is<tensor::materialCoefficients> /*operand*/) const
    requires(FactoredStar<Cfg> && !NodalMaterial<Cfg>)
  {
    return materialCoefficients[0];
  }
  [[nodiscard]] const auto& at(Is<tensor::nodalCoefficients> /*operand*/,
                               std::size_t coefficient) const
    requires NodalMaterial<Cfg>
  {
    return materialCoefficients[coefficient];
  }
  [[nodiscard]] const auto& at(Is<tensor::sourceCoefficients> /*operand*/,
                               std::size_t coefficient) const
    requires NodalSource<Cfg>
  {
    return sourceCoefficients[coefficient];
  }
  [[nodiscard]] const auto& at(Is<tensor::sourceDeviation> /*operand*/,
                               std::size_t coefficient) const
    requires NodalSourceDeviation<Cfg>
  {
    return sourceDeviation[coefficient];
  }

  // what the corrector of a face applies to the jump of the two traces of the face, in whichever of
  // the three shapes the cell carries it: the rotation of the face together with the scalars at its
  // points; the normal and the matrix at its points; or the matrix with the rotation folded in,
  // which where a condition folds its map into it is the operator of that one, whatever the shape
  // of the others (of a flux that is nonlinear in the state, the part that is not: NonLinearCK)
  [[nodiscard]] const auto&
      at(Is<tensor::AplusT, tensor::faceAplusT, tensor::fluxConstant> /*operand*/,
         std::size_t face) const {
    return nApNm1[face];
  }
  [[nodiscard]] const auto& at(Is<tensor::T, tensor::faceT> /*operand*/, std::size_t face) const
    requires NodalFlux<Cfg>
  {
    return faceRotation[face];
  }
  [[nodiscard]] const auto&
      at(Is<tensor::fluxCoefficients, tensor::faceFluxCoefficients> /*operand*/,
         std::size_t face,
         std::size_t coefficient) const
    requires NodalFlux<Cfg>
  {
    return fluxCoefficients[face][coefficient];
  }
  [[nodiscard]] const auto& at(Is<tensor::faceNormal, tensor::faceNormals> /*operand*/,
                               std::size_t face,
                               std::size_t dim) const
    requires InterfaceFlux<Cfg>
  {
    return faceNormal[face][dim];
  }
  [[nodiscard]] const auto& at(Is<tensor::interfaceFlux, tensor::faceInterfaceFlux> /*operand*/,
                               std::size_t face) const
    requires InterfaceFlux<Cfg>
  {
    return interfaceFlux[face];
  }
  [[nodiscard]] const auto& at(Is<tensor::interfaceSkin, tensor::faceInterfaceSkin> /*operand*/,
                               std::size_t face) const
    requires InterfaceSkin<Cfg>
  {
    return interfaceSkin[face];
  }

  [[nodiscard]] const auto& at(Is<tensor::weightScale> /*operand*/) const
    requires Curvilinear<Cfg>
  {
    return weightScale;
  }
  [[nodiscard]] const auto& at(Is<tensor::jacobian> /*operand*/) const
    requires Curvilinear<Cfg>
  {
    return jacobian;
  }

  // what the solver adds
  template <typename OperandT, typename... IndexT>
    requires requires(const SolverData& data, OperandT operand, IndexT... index) {
      data.at(operand, index...);
    }
  [[nodiscard]] decltype(auto) at(OperandT operand, IndexT... index) const {
    return specific.at(operand, index...);
  }
};

/// What the correctors of the faces of a cell apply to the traces of its neighbors, set up and read
/// as LocalIntegrationData. At the faces of the boundary conditions of kernels::LocalBoundary, the
/// local integration takes the flux solvers, for the state behind the face.
template <typename Cfg>
struct alignas(Alignment) NeighboringIntegrationData {
  // flux solver for the contribution of the neighboring elements; on a face whose flux has a part
  // in the trace of the cell alone, the one for that part (CellLocalInformation::ownTraceFluxes)
  Real<Cfg> nAmNm1[4][seissol::tensor::AminusT<Cfg>::size()]{};

  // solver-specific data
  using SolverData = seissol::kernels::SolverOf<Cfg>::NeighborData;
  SolverData specific;

  // (as the operator of the state outside of a face, or in the place of the one of the cell's own
  // trace, see kernels::applyFaceCorrectors; for NonLinearCK, what it scales the jump of the
  // compressional family with)
  [[nodiscard]] const auto& at(kernels::OperandOf<Cfg,
                                                  tensor::AminusT,
                                                  tensor::AplusT,
                                                  tensor::faceAplusT,
                                                  tensor::fluxDissipation> /*operand*/,
                               std::size_t face) const {
    return nAmNm1[face];
  }

  // what the solver adds
  template <typename OperandT, typename... IndexT>
    requires requires(const SolverData& data, OperandT operand, IndexT... index) {
      data.at(operand, index...);
    }
  [[nodiscard]] decltype(auto) at(OperandT operand, IndexT... index) const {
    return specific.at(operand, index...);
  }
};

/// What a face of a fault takes from the dynamic rupture, on the host or on the device: the state
/// that the friction law imposes on the side of the cell (`godunov`) and its flux solver, both in
/// the storage of the faults, and the side of the cell and the relation of the face, which select
/// the kernel of the flux. Set for the faces of faults only.
template <typename Cfg>
struct CellDRMapping {
  std::int8_t side{};
  std::int8_t faceRelation{};
  Real<Cfg>* godunov{nullptr};
  Real<Cfg>* fluxSolver{nullptr};
};

// The data of the faces of the boundary conditions that keep data of their own (see
// BoundarySetup::requiresFaceData), each in the storage of its face type (see BoundaryStorage.h):
// what the condition reads while the run steps, and what the setup of the cell reads of it. The
// tensors start aligned, as the generated kernels may read them: dirichletOffset, for one, with the
// fused simulations first, which a kernel of libxsmm loads aligned.

/// The state outside of a face that may be curved (Curvilinear), where its condition states it as
/// an affine map of the state of the cell. The coordinates of the face turn along it, so the face
/// keeps at every point its flux is integrated at what that state has in the interface variables
/// there, in the global coordinates: per quantity of the cell, and its constant part
/// (addExteriorFlux in the generator, see LocalBoundary::applyToCurvedFace).
template <typename Cfg>
struct ExteriorState {
  alignas(cell_data::interfaceAlignment<Cfg>())
      Real<Cfg> map[zeroGuard(cell_data::exteriorMapSize<Cfg>())]{};
  alignas(cell_data::interfaceAlignment<Cfg>())
      Real<Cfg> offset[zeroGuard(cell_data::exteriorOffsetSize<Cfg>())]{};

  [[nodiscard]] const auto& at(kernels::OperandOf<Cfg, tensor::exteriorMap> /*operand*/) const {
    return map;
  }
  [[nodiscard]] const auto& at(kernels::OperandOf<Cfg, tensor::exteriorOffset> /*operand*/) const {
    return offset;
  }
};

/// A face of the free surface with gravity: the rotation into the coordinates of the face and back,
/// which the displacement of the face is kept in, and the constants of its condition (the inverse
/// of the impedance, the density times the gravitational acceleration, and the density; see
/// LocalBoundary::recordFreeSurfaceGravity). Where it may be curved, it keeps in place of the
/// rotation its unit normal at the nodes the displacement is kept at, the weights that make the
/// normal stress there of the components of the stress, and the state outside.
template <typename Cfg>
struct GravitationalFreeSurfaceFace {
  alignas(Alignment) Real<Cfg> dataT[seissol::tensor::T<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dataTinv[seissol::tensor::Tinv<Cfg>::size()]{};
  Real<Cfg> fsgData[3]{};
  alignas(cell_data::interfaceAlignment<Cfg>())
      Real<Cfg> surfaceNormal[zeroGuard(cell_data::surfaceNormalSize<Cfg>())]{};
  alignas(cell_data::interfaceAlignment<Cfg>())
      Real<Cfg> surfaceStress[zeroGuard(cell_data::surfaceStressSize<Cfg>())]{};
  ExteriorState<Cfg> exterior;

  template <template <typename> class... TensorT>
  using Is = kernels::OperandOf<Cfg, TensorT...>;

  [[nodiscard]] const auto& at(Is<tensor::T> /*operand*/) const { return dataT; }
  [[nodiscard]] const auto& at(Is<tensor::Tinv> /*operand*/) const { return dataTinv; }
  [[nodiscard]] const Real<Cfg>* at(Is<tensor::invImp> /*operand*/) const { return &fsgData[0]; }
  [[nodiscard]] const Real<Cfg>* at(Is<tensor::rhoG> /*operand*/) const { return &fsgData[1]; }
  [[nodiscard]] const Real<Cfg>* at(Is<tensor::rho> /*operand*/) const { return &fsgData[2]; }
  [[nodiscard]] const auto& at(Is<tensor::surfaceNormal> /*operand*/) const {
    return surfaceNormal;
  }
  [[nodiscard]] const auto& at(Is<tensor::surfaceStress> /*operand*/) const {
    return surfaceStress;
  }
  [[nodiscard]] const auto& at(Is<tensor::exteriorMap> operand) const {
    return exterior.at(operand);
  }
  [[nodiscard]] const auto& at(Is<tensor::exteriorOffset> operand) const {
    return exterior.at(operand);
  }
};

/// A face of a Dirichlet condition: the condition as an affine map of the state in the coordinates
/// of the face, whose map the setup folds into the flux solvers of the cell (see
/// initializer::initializeCellLocalMatrices) and whose offset the local integral applies; or, where
/// the face may be curved, as the state outside at its points.
template <typename Cfg>
struct DirichletFace {
  alignas(Alignment) Real<Cfg> dirichletOffset[seissol::tensor::dirichletOffset<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dirichletMap[seissol::tensor::dirichletMap<Cfg>::size()]{};
  ExteriorState<Cfg> exterior;

  template <template <typename> class... TensorT>
  using Is = kernels::OperandOf<Cfg, TensorT...>;

  [[nodiscard]] const auto& at(Is<tensor::dirichletOffset> /*operand*/) const {
    return dirichletOffset;
  }
  [[nodiscard]] const auto& at(Is<tensor::exteriorMap> operand) const {
    return exterior.at(operand);
  }
  [[nodiscard]] const auto& at(Is<tensor::exteriorOffset> operand) const {
    return exterior.at(operand);
  }
};

/// A face of the analytical boundary: the nodes of the face in global coordinates, at which the
/// local integral evaluates the state of the boundary at every step. Where the face may be curved,
/// they are the points its flux is integrated at.
template <typename Cfg>
struct AnalyticalFace {
  static constexpr std::size_t NodeCount =
      seissol::tensor::INodal<Cfg>::Shape[multisim::BasisDim<Cfg>];
  alignas(Alignment) Real<Cfg> nodes[NodeCount * 3]{};
};

/// The faces of the boundary conditions of a layer of the cells, by the face types that keep data
/// of their own: where those of each type start in the storage of its faces, in the layer of the
/// same color, on the host or on the device. A face of a cell is the one at the index the cell
/// keeps for it (LTS::BoundarySlots). And where the displacements of the faces that keep one start
/// in the storage of the surface (SurfaceLTS, at the indices LTS::SurfaceSlots), which is laid out
/// only once the materials are known (see WaveCluster::start()).
template <typename Cfg>
struct BoundaryFacesOfLayer {
  GravitationalFreeSurfaceFace<Cfg>* gravity{nullptr};
  DirichletFace<Cfg>* dirichlet{nullptr};
  AnalyticalFace<Cfg>* analytical{nullptr};
  Real<Cfg> (*displacements)[seissol::tensor::faceDisplacement<Cfg>::size()]{nullptr};
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CELLDATA_H_
