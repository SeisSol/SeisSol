// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Initializer/Model/FaceSamples.h"

namespace seissol::initializer {

/// \param faceSamples where the material varies inside a cell, the material both sides of each
/// fault face see at the points of the fault
void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage,
                                      const FaceSamples& faceSamples);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_
