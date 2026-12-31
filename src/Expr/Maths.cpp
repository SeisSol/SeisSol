// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Maths.h"

#include <cmath>

namespace seissol::expr::maths {

const Functions functions{
#define SEISSOL_EXPR_MATHS_ADDRESSES(FN, NAME) .NAME = &::NAME, .NAME##f = &::NAME##f,
    SEISSOL_EXPR_MATHS_LIST(SEISSOL_EXPR_MATHS_ADDRESSES, SEISSOL_EXPR_MATHS_ADDRESSES)
#undef SEISSOL_EXPR_MATHS_ADDRESSES
};

} // namespace seissol::expr::maths
