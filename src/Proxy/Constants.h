// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_PROXY_CONSTANTS_H_
#define SEISSOL_SRC_PROXY_CONSTANTS_H_

#include "Numerical/TimeBasis.h"

namespace seissol::proxy {
constexpr double Timestep = 1.0;
/// the same, as the time bases take it
constexpr numerical::TimeStep Step{.length = Timestep, .fullLength = Timestep};
constexpr double GravityAccelerationConstant = 9.81;
} // namespace seissol::proxy

#endif // SEISSOL_SRC_PROXY_CONSTANTS_H_
