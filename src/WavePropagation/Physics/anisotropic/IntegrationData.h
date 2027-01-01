// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_INTEGRATIONDATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_INTEGRATIONDATA_H_

#include <array>

namespace seissol::model {

/// The compliance of the material, in double precision in every configuration, as the energies are.
template <typename Cfg>
struct AnisotropicEnergyData {
  std::array<double, 36> matS{};
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_INTEGRATIONDATA_H_
