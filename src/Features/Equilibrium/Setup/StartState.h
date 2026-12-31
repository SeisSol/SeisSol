// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STARTSTATE_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STARTSTATE_H_

#include "Core/Data/DataReader.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Features/Equilibrium/PorePressure.h"

namespace seissol::equilibrium {

/**
 * Lets the cells `cells` of the mesh `mesh` start at rest, under the stress that `model` gives, as
 * it carries the weight (see PointStress::total()). A cell that SeisSol has put in front of the
 * absorbing boundary, where the model is asked on that boundary, adds what lies in between. A fluid
 * gets the pressure of a column of it up to the highest point of the fluids in the mesh. Returns
 * the pressure in the pores. Collective.
 */
PorePressure initStartState(LTS::Storage& cells,
                            const geometry::MeshReader& mesh,
                            data::DataReader& model,
                            double gravitationalAcceleration);

/**
 * Sets the rates at which the unknowns of the cells `cells` change all the time (see
 * LTSEquilibrium): by the weight, and by what the boundary of the model holds. That is, at a wall,
 * the start state (see initStartState(), to call before): no motion across it, and the shear
 * traction along it unless the wall is fixed. At a free surface it is the pressure in the pores,
 * `pressure`, which is also the one of what lies on top of it, so that the stress of the rock alone
 * is zero.
 */
void initRates(LTS::Storage& cells,
               GlobalDataStore& globalData,
               const PorePressure& pressure,
               double gravitationalAcceleration);

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_STARTSTATE_H_
