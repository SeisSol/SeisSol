// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>

namespace seissol::kernels::solver::linearck {
// TODO: remove zeroGuard when only initialized where relevant

/// The source term of the equation, transposed, if the material of a cell has one: with relaxation
/// mechanisms, how its memory variables act on its quantities, and how they relax.
template <typename Cfg>
struct LinearLocalData {
  alignas(kernels::operandAlignment<Real<Cfg>>(kernels::size<tensor::ET<Cfg>>()))
      Real<Cfg> sourceMatrix[zeroGuard(kernels::size<tensor::ET<Cfg>>())]{};

  // the source term of the medium, if it has one
  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::ET> /*operand*/) const {
    return sourceMatrix;
  }
};

} // namespace seissol::kernels::solver::linearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_
