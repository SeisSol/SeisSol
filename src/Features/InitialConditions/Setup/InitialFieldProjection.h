// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_INITIALFIELDPROJECTION_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_INITIALFIELDPROJECTION_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Simulation/MemoryManager.h"
#include "WavePropagation/Physics/InitialField.h"

#include <memory>
#include <vector>

namespace seissol::initializer {
void projectInitialField(const std::vector<std::unique_ptr<physics::InitialField>>& iniFields,
                         const GlobalData& globalData,
                         const seissol::geometry::MeshReader& meshReader,
                         LTS::Storage& storage);

std::vector<double> projectEasiFields(const std::vector<std::string>& iniFields,
                                      double time,
                                      const seissol::geometry::MeshReader& meshReader,
                                      bool needsTime);

void projectEasiInitialField(const std::vector<std::string>& iniFields,
                             const GlobalData& globalData,
                             const seissol::geometry::MeshReader& meshReader,
                             LTS::Storage& storage,
                             bool needsTime);
} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_INITIALFIELDPROJECTION_H_
