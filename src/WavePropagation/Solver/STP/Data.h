// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_DATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_DATA_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <cstddef>

namespace seissol::kernels::solver::stp {
// TODO: remove zeroGuard when only initialized where relevant

/// What the space-time predictor of a cell reads besides the star matrices: the source term of the
/// equation, transposed, its off-diagonal entries in the stiff rows (`G`), and the inverses of the
/// systems in time (`Zinv`, one per quantity).
template <typename Cfg>
struct STPLocalData {
  alignas(kernels::operandAlignment<Real<Cfg>>(kernels::size<tensor::ET<Cfg>>()))
      Real<Cfg> sourceMatrix[zeroGuard(kernels::size<tensor::ET<Cfg>>())]{};

  /// One entry per stiff source row, in the order the material declares them.
  // named like the tensor of the generated kernels that it feeds
  // NOLINTNEXTLINE(readability-identifier-naming)
  Real<Cfg> G[zeroGuard(model::MaterialOf<Cfg>::StiffSourceRows.size())]{};

  // named like the tensor it holds
  // NOLINTBEGIN(readability-identifier-naming)
  alignas(kernels::operandAlignment<Real<Cfg>>(kernels::familySize<tensor::Zinv<Cfg>>()))
      Real<Cfg> Zinv[zeroGuard(kernels::familySize<tensor::Zinv<Cfg>>())]{};
  // NOLINTEND(readability-identifier-naming)

  /// The time step that `Zinv` holds for, that of the time cluster of the cell; for any other, the
  /// predictor computes the inverses anew. In double, as the two get compared closely.
  double typicalTimeStepWidth{};

  // the source term of the medium, for the volume term of the corrector
  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::ET> /*operand*/) const {
    return sourceMatrix;
  }
  // the stiff source rows, for the kernels of the device, which scale them by the timestep
  [[nodiscard]] const Real<Cfg>* at(OperandOf<Cfg, tensor::Gt> /*operand*/, std::size_t row) const {
    return &G[row];
  }
};

} // namespace seissol::kernels::solver::stp

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_DATA_H_
