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
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Data.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cstdint>

// The data of the cells of the wave propagation, and of their faces, in the storages of the cells
// and of the boundary faces (see WavePropagation/Solver/Storage.h, BoundaryStorage.h).
namespace seissol {

/// What the predictor and the local integration of a cell read besides its unknowns, as
/// initializer::initializeCellLocalMatrices() sets it up. The kernels of the device find the
/// members by their offsets from the address of the struct.
template <typename Cfg>
struct alignas(Alignment) LocalIntegrationData {
  // star matrices
  Real<Cfg> starMatrices[3][seissol::tensor::star<Cfg>::size(0)]{};

  // flux solver for element local contribution
  Real<Cfg> nApNm1[4][seissol::tensor::AplusT<Cfg>::size()]{};

  // solver-specific data
  seissol::kernels::SolverOf<Cfg>::LocalData specific;
};

/// What the neighbor integration of a cell reads besides the time integrals of its neighbors, set
/// up and read as LocalIntegrationData. At the faces of the boundary conditions of
/// kernels::LocalBoundary, the local integration takes the flux solvers, for the state behind the
/// face.
template <typename Cfg>
struct alignas(Alignment) NeighboringIntegrationData {
  // flux solver for the contribution of the neighboring elements
  Real<Cfg> nAmNm1[4][seissol::tensor::AminusT<Cfg>::size()]{};

  // solver-specific data
  seissol::kernels::SolverOf<Cfg>::NeighborData specific;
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

/// What a face keeps for its boundary condition, if that needs data of its own (see
/// BoundarySetup::requiresFaceData()): its nodes, the rotation from its face-aligned coordinates
/// into the global ones (`dataT`) and back (`dataTinv`), the terms of a Dirichlet condition in the
/// face-aligned coordinates, and the constants of a free surface with gravity.
// The tensors start aligned, as the generated kernels may read them: dirichletOffset, for one, with
// the fused simulations first, which a kernel of libxsmm loads aligned.
template <typename Cfg>
struct BoundaryFaceInformation {
  // nodes is an array of 3d-points in global coordinates.
  alignas(Alignment)
      Real<Cfg> nodes[seissol::nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>] * 3]{};
  alignas(Alignment) Real<Cfg> dataT[seissol::tensor::T<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dataTinv[seissol::tensor::Tinv<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dirichletOffset[seissol::tensor::dirichletOffset<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> dirichletMap[seissol::tensor::dirichletMap<Cfg>::size()]{};
  // of a free surface with gravity, for the kernels of the device: 1 / sqrt(rho * lambda), rho * g,
  // and rho
  Real<Cfg> fsgData[3]{};
};

/// Where a face finds the members of its BoundaryFaceInformation, on the host or on the device;
/// null if its boundary condition keeps none.
template <typename Cfg>
struct CellBoundaryMapping {
  Real<Cfg>* nodes{nullptr};
  Real<Cfg>* dataT{nullptr};
  Real<Cfg>* dataTinv{nullptr};
  Real<Cfg>* dirichletOffset{nullptr};
  Real<Cfg>* dirichletMap{nullptr};
  Real<Cfg>* fsgData{nullptr};

  CellBoundaryMapping() = default;
  explicit CellBoundaryMapping(BoundaryFaceInformation<Cfg>& faceInfo)
      : nodes(faceInfo.nodes), dataT(faceInfo.dataT), dataTinv(faceInfo.dataTinv),
        dirichletOffset(faceInfo.dirichletOffset), dirichletMap(faceInfo.dirichletMap),
        fsgData(faceInfo.fsgData) {}
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CELLDATA_H_
