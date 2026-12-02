// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_

#include "Config.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

// IWYU pragma: begin_exports

// Gather all datastructure Headers here
#include "WavePropagation/Physics/acoustic/Datastructures.h"
#include "WavePropagation/Physics/anisotropic/Datastructures.h"
#include "WavePropagation/Physics/anisotropic/IntegrationData.h"
#include "WavePropagation/Physics/damage/Model/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Physics/poroelastic/Datastructures.h"
#include "WavePropagation/Physics/viscoacoustic/Datastructures.h"
#include "WavePropagation/Physics/viscoelastic/Datastructures.h"

// IWYU pragma: end_exports

namespace seissol::model {
template <MaterialType Type>
struct MaterialTypeSelector;

template <>
struct MaterialTypeSelector<MaterialType::Elastic> {
  using Type = ElasticMaterial;
};

template <>
struct MaterialTypeSelector<MaterialType::Anisotropic> {
  using Type = AnisotropicMaterial;
};

template <>
struct MaterialTypeSelector<MaterialType::Viscoelastic> {
  using Type = ViscoElasticMaterial<Config::RelaxationMechanisms>;
};

template <>
struct MaterialTypeSelector<MaterialType::Viscoacoustic> {
  using Type = ViscoAcousticMaterial<Config::RelaxationMechanisms>;
};

template <>
struct MaterialTypeSelector<MaterialType::Acoustic> {
  using Type = AcousticMaterial;
};

template <>
struct MaterialTypeSelector<MaterialType::Damage> {
  using Type = DamageMaterial;
};

template <>
struct MaterialTypeSelector<MaterialType::Poroelastic> {
  using Type = PoroElasticMaterial;
};

using MaterialT = MaterialTypeSelector<Config::MaterialType>::Type;

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DATASTRUCTURES_H_
