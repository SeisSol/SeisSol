// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTERFACE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTERFACE_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"

namespace seissol::kernels {
/// The thread-local scratch data of the integration of a cell of the configuration `Cfg`, by which
/// the predictor hands over to the local integration.
template <typename Cfg>
struct LocalTmp {
  using real = Real<Cfg>;

  /// the time integral of the memory variables, if a solver keeps them apart from the unknowns
  alignas(Alignment) real timeIntegratedAne[zeroGuard(kernels::size<tensor::Iane<Cfg>>())]{};
  // the volume term of the corrector, where the predictor of the same cell forms it
  alignas(Alignment) real volumeFused[zeroGuard(kernels::size<tensor::volumeFused<Cfg>>())]{};
  /// Time-integrated source of the quantities that carry no flux (NonLinearCK). It is produced by
  /// the predictor and consumed by the corrector of the same cell in the same timestep, and no
  /// neighbour ever asks for it.
  alignas(Alignment) real sourceIntegral[zeroGuard(kernels::size<tensor::sourceI<Cfg>>())]{};
  /// What the nodes of a cell gain in the step beyond that, where each of them stops on its own
  /// (LTS::InternalDeviation): made by the predictor and added by the corrector alike.
  alignas(Alignment) real deviationIntegral[zeroGuard(kernels::size<tensor::deviationI<Cfg>>())]{};
  /// What the derivative recursion transports by, for one cell and one step (NonLinearCK).
  /// Assembled by the predictor and consumed by the recursion right after, so it never outlives the
  /// call and no cluster can read another's.
  alignas(Alignment) real transport[3][zeroGuard(kernels::size<tensor::transport<Cfg>>(0))]{};
  GravitationalFreeSurfaceBc<Cfg> gravitationalFreeSurfaceBc;
  /// per face of a free surface with gravity, its displacement along the normal at the nodes,
  /// integrated over the time step (not an average)
  alignas(Alignment) std::array<
      real,
      tensor::averageNormalDisplacement<Cfg>::size()> nodalAvgDisplacements[Cell::NumFaces]{};
  explicit LocalTmp(double gravitationalAcceleration)
      : gravitationalFreeSurfaceBc(gravitationalAcceleration) {};
};
} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTERFACE_H_
