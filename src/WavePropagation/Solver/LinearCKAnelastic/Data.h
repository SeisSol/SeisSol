// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_DATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_DATA_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>
#include <yateto/InitTools.h>

namespace seissol::kernels::solver::linearckanelastic {

// TODO: maybe at some point remove the zeroGuards

template <typename Cfg>
struct AnelasticLocalData {
  // named like the tensors they hold, among which W and w are two
  // NOLINTNEXTLINE(readability-identifier-naming)
  Real<Cfg> E[zeroGuard(kernels::size<tensor::E<Cfg>>())]{};
  Real<Cfg> w[zeroGuard(kernels::size<tensor::w<Cfg>>())]{};
  // NOLINTNEXTLINE(readability-identifier-naming)
  Real<Cfg> W[zeroGuard(kernels::size<tensor::W<Cfg>>())]{};

  // where the material varies inside the cell, the relaxation is formed from what it says at the
  // sample points, and no kernel asks for a matrix
  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::E> /*operand*/) const { return E; }
  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::w> /*operand*/) const { return w; }
  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::W> /*operand*/) const { return W; }
};

template <typename Cfg>
struct AnelasticNeighborData {
  Real<Cfg> w[zeroGuard(kernels::size<tensor::w<Cfg>>())]{};

  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::w> /*operand*/) const { return w; }
};

} // namespace seissol::kernels::solver::linearckanelastic
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_DATA_H_
