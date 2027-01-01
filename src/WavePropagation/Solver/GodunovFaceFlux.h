// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_GODUNOVFACEFLUX_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_GODUNOVFACEFLUX_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <algorithm>

namespace seissol::model {

/// What the pair of flux solvers of a face of the configuration `Cfg` is assembled from, where its
/// solver builds the pair from a Godunov state (GodunovFaceFluxSetup). The setup of the cells
/// chooses them (initializer::initializeCellLocalMatrices): the states of the numerical flux the
/// face takes, in the layouts of their tensors.
template <typename Cfg>
struct GodunovFaceOperands {
  /// |S|/|J| of the side, negated, as the flux matrices are subtracted
  double fluxScale{};
  /// the state the local flux applies, in the form the corrector takes (QgodLocal), and what the
  /// Rusanov flux adds to it (QcorrLocal; zero for the other fluxes)
  const Real<Cfg>* localState{};
  const Real<Cfg>* localCorrection{};
  /// the same for the side of the neighbor (QgodNeighbor, QcorrNeighbor)
  const Real<Cfg>* neighborState{};
  const Real<Cfg>* neighborCorrection{};
  /// the rotation into the frame of the face and back (T, Tinv), and the coefficient matrix of the
  /// face normal in that frame, lifted (star(0))
  const Real<Cfg>* rotation{};
  const Real<Cfg>* inverseRotation{};
  const Real<Cfg>* star{};
  /// the map of the condition of a Dirichlet face, which folds into the pair (null where it does
  /// not, on the faces of cells that may be curved)
  const Real<Cfg>* dirichletMap{};
  /// whether the ghost state of the face is in the frame of the face already, so that the
  /// neighboring solver takes no rotation back (BoundaryProperties::usesFaceAlignedGhostState)
  bool faceAlignedGhostState{};
  /// whether the face has an operator for the side of the neighbor (hasExteriorOperator)
  bool exterior{};
};

/// The pair of flux solvers of a face, where the solver builds it from a Godunov state: the local
/// one (AplusT) and the neighboring one (AminusT), and what the condition of a boundary face that
/// is constant over it folds into them. The setups of the linear solvers take it
/// (SolverSetup<...>::assembleGodunovFaceFlux); NonLinearCK builds its pair from the flux of the
/// face normal instead (assembleTabulatedFaceFlux).
///
/// In a header that only the setups of those solvers include, as the build takes the setups of its
/// solvers alone (WavePropagation/Solver/Setup.h): the kernels it runs are generated only for
/// configurations whose flux is the flux of their state, so a build of damaged configurations
/// alone has none of them to name.
template <typename Cfg>
struct GodunovFaceFluxSetup {
  static void assembleGodunovFaceFlux(FaceType faceType,
                                      const GodunovFaceOperands<Cfg>& operands,
                                      Real<Cfg>* aPlusT,
                                      Real<Cfg>* aMinusT) {
    constexpr auto Variant = configIdOf<Cfg>();

    runtime::kernel::computeFluxSolverLocal localKrnl;
    localKrnl.fluxScale = operands.fluxScale;
    localKrnl.AplusT = runtime::init::AplusT::view(Variant, aPlusT);
    localKrnl.QgodLocal = runtime::init::QgodLocal::view(Variant, operands.localState);
    localKrnl.QcorrLocal = runtime::init::QcorrLocal::view(Variant, operands.localCorrection);
    localKrnl.T = runtime::init::T::view(Variant, operands.rotation);
    localKrnl.Tinv = runtime::init::Tinv::view(Variant, operands.inverseRotation);
    localKrnl.star(0) = runtime::init::star::view(Variant, 0, operands.star);
    localKrnl.execute(Variant);

    runtime::kernel::computeFluxSolverNeighbor neighKrnl;
    neighKrnl.fluxScale = operands.fluxScale;
    neighKrnl.AminusT = runtime::init::AminusT::view(Variant, aMinusT);
    neighKrnl.QgodNeighbor = runtime::init::QgodNeighbor::view(Variant, operands.neighborState);
    neighKrnl.QcorrNeighbor =
        runtime::init::QcorrNeighbor::view(Variant, operands.neighborCorrection);
    neighKrnl.T = runtime::init::T::view(Variant, operands.rotation);
    neighKrnl.Tinv = runtime::init::Tinv::view(Variant, operands.inverseRotation);
    neighKrnl.star(0) = runtime::init::star::view(Variant, 0, operands.star);
    if (operands.faceAlignedGhostState) {
      // the identity, in the layout it has as a tensor of its own
      neighKrnl.Tinv = runtime::init::identityT::view(Variant, init::identityT<Cfg>::Values);
    }
    if (operands.exterior) {
      neighKrnl.execute(Variant);
    } else {
      std::fill_n(aMinusT, tensor::AminusT<Cfg>::size(), Real<Cfg>{0});
    }

    // where the corrector reads the scalars of the face for the cell's own side, the local flux
    // solver of a face whose condition folds into it keeps what the fold adds alone, which the
    // local integral applies apart (appliesFoldApart)
    if (appliesFoldApart<Cfg>(faceType)) {
      std::fill_n(aPlusT, tensor::AplusT<Cfg>::size(), Real<Cfg>{0});
    }

    // Where the cell may be curved, no condition folds into a matrix per face
    // (LocalBoundary::applyToCurvedFace).
    if (!Curvilinear<Cfg> && faceType == FaceType::Dirichlet) {
      // the Dirichlet map is constant over the face, so it becomes part of the local flux solver;
      // what is left of the boundary condition is the constant offset
      runtime::kernel::foldDirichlet foldKrnl;
      foldKrnl.AplusT = runtime::init::AplusT::view(Variant, aPlusT);
      foldKrnl.AminusT = runtime::init::AminusT::view(Variant, aMinusT);
      foldKrnl.Tinv = runtime::init::Tinv::view(Variant, operands.inverseRotation);
      foldKrnl.dirichletMap = runtime::init::dirichletMap::view(Variant, operands.dirichletMap);
      foldKrnl.execute(Variant);
    }

    if (!Curvilinear<Cfg> && faceType == FaceType::FreeSurfaceGravity) {
      // the free-surface-gravity map is constant over the face, so it becomes part of the local
      // flux solver; what is left of the boundary condition is the displacement-driven offset
      runtime::kernel::foldFreeSurfaceGravity foldKrnl;
      foldKrnl.AplusT = runtime::init::AplusT::view(Variant, aPlusT);
      foldKrnl.AminusT = runtime::init::AminusT::view(Variant, aMinusT);
      foldKrnl.Tinv = runtime::init::Tinv::view(Variant, operands.inverseRotation);
      foldKrnl.execute(Variant);
    }
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_GODUNOVFACEFLUX_H_
