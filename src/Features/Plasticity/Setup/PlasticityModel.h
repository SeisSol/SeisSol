// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYMODEL_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYMODEL_H_

#include "Core/Data/DataReader.h"
#include "Features/Plasticity/Setup/PlasticityPointGenerator.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <vector>

namespace seissol::initializer {

/**
 * The parameters of the plasticity at the points `points`, one cell after the other, from the easi
 * model `model`. If `withoutStress`, the model need not give the initial stress, which is zero then
 * (see setInitialStress()).
 */
std::vector<model::Plasticity> evaluatePlasticity(data::DataReader& model,
                                                  const PlasticityPointGenerator& points,
                                                  bool withoutStress);

/**
 * Sets the initial stress in `parameters`, those at the points `points`, to the one that `stresses`
 * has there; its cells are those of `points`, in the same order.
 */
void setInitialStress(const CellStresses& stresses,
                      const PlasticityPointGenerator& points,
                      std::vector<model::Plasticity>& parameters);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYMODEL_H_
