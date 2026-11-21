// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_INITIALIZER_MODEL_CELLLOCALMATRICES_H_
#define SEISSOL_SRC_INITIALIZER_MODEL_CELLLOCALMATRICES_H_

#include "Geometry/MeshReader.h"
#include "Initializer/Parameters/ModelParameters.h"
#include "Initializer/TimeStepping/ClusterLayout.h"
#include "Memory/Descriptor/LTS.h"

namespace seissol::initializer {

/**
 * Computes the star matrices A*, B*, and C*, and solves the Riemann problems at the interfaces.
 **/
void initializeCellLocalMatrices(const seissol::geometry::MeshReader& meshReader,
                                 LTS::Storage& ltsStorage,
                                 const ClusterLayout& clusterLayout,
                                 const parameters::ModelParameters& modelParameters);

/**
 * Where a configuration's star matrices have a device format of their own (yateto's plan pass; the
 * storage offering, stage S1): makes LocalIntegration's device part from the host's at every copy
 * to the device, the three matrices of a cell interleaved in one run as tensor.h's DeviceIndex
 * says; the host keeps them as the memory layout has them. Nothing where no configuration's stars
 * have one. After allocateVariables().
 */
void setStarDeviceImages(LTS::Storage& ltsStorage);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_MODEL_CELLLOCALMATRICES_H_
