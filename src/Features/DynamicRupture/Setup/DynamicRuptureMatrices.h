// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_

#include "Core/Data/DataReader.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "WavePropagation/Setup/MaterialPoints.h"

namespace seissol::initializer {

/// The matrices of the faces of the faults in `drStorage`, and what the cells that compute in
/// another configuration than such a face apply of it, `faultSides`; where the material varies
/// inside a cell, from the material at the points of the faces, which `loader` reads from the files
/// of `materialSource`.
void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage,
                                      FaultSides::Storage& faultSides,
                                      const MaterialSource& materialSource,
                                      const data::ModelLoader& loader);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREMATRICES_H_
