// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_

#include "Core/Kernels/Common.h"
#include "Kernels/Precision.h"

#include <cstddef>

namespace seissol::tensor {
struct ET;
} // namespace seissol::tensor

namespace seissol::kernels::solver::linearck {
// TODO: remove zeroGuard when only initialized where relevant

struct LinearLocalData {
  real sourceMatrix[zeroGuard(kernels::size<tensor::ET>())]{};
};

} // namespace seissol::kernels::solver::linearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_DATA_H_
