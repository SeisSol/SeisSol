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
#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"

namespace seissol::tensor {
struct Iane;
struct volumeFused;
} // namespace seissol::tensor

namespace seissol::kernels {
struct LocalTmp {
  alignas(Alignment) real timeIntegratedAne[zeroGuard(kernels::size<tensor::Iane>())]{};
  // the volume term of the corrector, where the predictor of the same cell forms it
  alignas(Alignment) real volumeFused[zeroGuard(kernels::size<tensor::volumeFused>())]{};
  GravitationalFreeSurfaceBc gravitationalFreeSurfaceBc;
  alignas(Alignment)
      std::array<real,
                 tensor::averageNormalDisplacement::size()> nodalAvgDisplacements[Cell::NumFaces]{};
  explicit LocalTmp(double graviationalAcceleration)
      : gravitationalFreeSurfaceBc(graviationalAcceleration) {};
};
} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTERFACE_H_
