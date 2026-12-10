// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_

#include "Config.h"
#include "WavePropagation/Physics/CommonDatastructures.h" // IWYU pragma: export

// IWYU pragma: begin_exports

// the datastructures of every material, with the kind of material each is (MaterialTypeSelector),
// as the build gathers them from the materials of SeisSol (src/configprint.cmake)
#include "MaterialDatastructures.h"
#include "WavePropagation/Physics/anisotropic/IntegrationData.h"

// IWYU pragma: end_exports

#include <cstddef>

namespace seissol::model {
/// The material a configuration computes with.
template <typename Cfg>
using MaterialOf = MaterialTypeSelector<Cfg::MaterialType, Cfg::RelaxationMechanisms>::Type;

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_
