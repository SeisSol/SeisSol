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
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Data.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cstddef>
#include <cstdint>

/**
 * The data of the cells of the wave propagation, and of their faces, in the storages of the cells
 * and of the boundary faces (see WavePropagation/Solver/Storage.h, BoundaryStorage.h).
 */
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

/// The size of the rotation of a face a cell keeps (LocalIntegrationData::faceRotation): one per
/// point of the face for a curved cell, none where the flux does not read the material at the
/// points of a face.
template <typename Cfg>
constexpr std::size_t faceRotationSize() {
  if constexpr (!NodalFlux<Cfg>) {
    return 0;
  } else if constexpr (Curvilinear<Cfg>) {
    return seissol::tensor::TNodes<Cfg>::size();
  } else {
    return seissol::tensor::T<Cfg>::size();
  }
}
} // namespace cell_data

// data for the cell local integration
template <typename Cfg>
struct alignas(Alignment) LocalIntegrationData {
  // star matrices, where the cell carries them assembled
  Real<Cfg> starMatrices[3]
                        [zeroGuard(FactoredStar<Cfg> ? 0 : seissol::tensor::star<Cfg>::size(0))]{};

  // the rows of the inverse Jacobian and the coefficients of the material, where it does not
  // (FactoredStar): the kernels scale the fixed structures of the operator by them. A curved cell
  // has the rows at every point the operator is formed at.
  Real<Cfg> referenceGradients[3][zeroGuard(cell_data::referenceGradientCount<Cfg>())]{};
  // one per coefficient, and where the material varies inside the cell one per sample point of it.
  // The sample index is the faster one, so that a coefficient's samples lie together the way the
  // kernel reads them.
  Real<Cfg> materialCoefficients[zeroGuard(FactoredStar<Cfg> ? StarCoefficientCount<Cfg> : 0)]
                                [zeroGuard(FactoredStar<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};

  // The scalars the source term is linear in, at the sample points, where a cell forms it from the
  // material it carries rather than from one matrix.
  Real<Cfg> sourceCoefficients[zeroGuard(NodalSource<Cfg> ? SourceCoefficientCount<Cfg> : 0)]
                              [zeroGuard(NodalSource<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};
  // What a sample point deviates from the source term the cell carries for itself, for a solver
  // that factorises that term into a solve of its own.
  Real<Cfg> sourceDeviation[zeroGuard(NodalSourceDeviation<Cfg> ? SourceDeviationCount<Cfg> : 0)]
                           [zeroGuard(NodalSourceDeviation<Cfg> ? MaterialSampleCount<Cfg> : 0)]{};

  // the operator the corrector of a face applies to the cell's own trace of it, with the rotation
  // folded in. Where the flux reads the material at the points of a face, the corrector reads the
  // scalars below instead, on the host and on the device alike; there, a face whose boundary
  // condition folds its map into this operator keeps that part alone, which the local integral
  // applies (appliesFoldApart), and no kernel reads it on the other faces. Where a column is a
  // whole number of vectors (the four quantities of an acoustic medium), the kernels that fold a
  // boundary map into it store it aligned; every face of it starts aligned then, as the whole does.
  alignas(Alignment) Real<Cfg> nApNm1[4][seissol::tensor::AplusT<Cfg>::size()]{};

  // Where the material varies along a face, the flux operator does too, and a face carries the
  // scalars it is built from at the points of that face its flux is integrated at, rather than the
  // matrix they fold into: one set, which the corrector applies to the jump of the two traces of
  // the face (see initializer::correctorScalars). The rotation into the face coordinates those
  // scalars are stated in is kept apart; the inverse follows from it inside the kernel. A face that
  // may be curved keeps one per point.
  Real<Cfg> fluxCoefficients[zeroGuard(NodalFlux<Cfg> ? Cell::NumFaces : 0)]
                            [zeroGuard(NodalFlux<Cfg> ? FluxCoefficientCount<Cfg> : 0)]
                            [zeroGuard(NodalFlux<Cfg> ? FluxFaceNodes<Cfg> : 0)]{};
  Real<Cfg> faceRotation[zeroGuard(NodalFlux<Cfg> ? Cell::NumFaces : 0)]
                        [zeroGuard(cell_data::faceRotationSize<Cfg>())]{};

  // 1 / J at the points the operator is formed at, which the inverse weight of a weight-adjusted
  // cell carries on top of the one of its medium where a cell may be curved (see
  // initializer::CurvedCell)
  Real<Cfg> weightScale[zeroGuard(Curvilinear<Cfg> ? OperatorPointCount<Cfg> : 0)]{};

  // What the corrector of a curved cell reads (see kernels::CurvedSplit): J times the coefficients
  // of the operator without material at the points the operator is formed at, which its volume
  // term reads; and at every point of every face the scale of the face there times the
  // coefficients of the operator without material the normal flux of the cell's own trace reads in
  // the momentum rows.
  Real<Cfg> splitCoefficients[zeroGuard(Curvilinear<Cfg> ? StarCoefficientCount<Cfg> : 0)]
                             [zeroGuard(Curvilinear<Cfg> ? OperatorPointCount<Cfg> : 0)]{};
  Real<Cfg> ownTractionCoefficients[zeroGuard(Curvilinear<Cfg> ? Cell::NumFaces : 0)][zeroGuard(
      Curvilinear<Cfg> ? OwnTractionCoefficientCount<Cfg> : 0)]
                                   [zeroGuard(Curvilinear<Cfg> ? FluxFaceNodes<Cfg> : 0)]{};

  // solver-specific data
  seissol::kernels::SolverOf<Cfg>::LocalData specific;
};

// data for the neighboring boundary integration
template <typename Cfg>
struct alignas(Alignment) NeighboringIntegrationData {
  // flux solver for the contribution of the neighboring elements
  Real<Cfg> nAmNm1[4][seissol::tensor::AminusT<Cfg>::size()]{};

  // solver-specific data
  seissol::kernels::SolverOf<Cfg>::NeighborData specific;
};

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

/// A face of the free surface with gravity: the rotation into the coordinates of the face and back,
/// which the displacement of the face is kept in, and the constants of its condition (the inverse
/// of the impedance, the density times the gravitational acceleration, and the density; see
/// LocalBoundary::recordFreeSurfaceGravity).
template <typename Cfg>
struct GravitationalFreeSurfaceFace {
  alignas(Alignment) Real<Cfg> dataT[seissol::tensor::T<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dataTinv[seissol::tensor::Tinv<Cfg>::size()]{};
  Real<Cfg> fsgData[3]{};
};

/// A face of a Dirichlet condition: the condition as an affine map of the state in the coordinates
/// of the face, whose map the setup folds into the flux solvers of the cell (see
/// initializer::initializeCellLocalMatrices) and whose offset the local integral applies.
template <typename Cfg>
struct DirichletFace {
  alignas(Alignment) Real<Cfg> dirichletOffset[seissol::tensor::dirichletOffset<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dirichletMap[seissol::tensor::dirichletMap<Cfg>::size()]{};
};

/// A face of the analytical boundary: the nodes of the face in global coordinates, at which the
/// local integral evaluates the state of the boundary at every step.
template <typename Cfg>
struct AnalyticalFace {
  alignas(Alignment)
      Real<Cfg> nodes[seissol::nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>] * 3]{};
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
