// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOUNDARYMAPPINGS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOUNDARYMAPPINGS_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"

namespace seissol::initializer {

class DirichletCondition;
void initializeBoundaryMappings(const seissol::geometry::MeshReader& meshReader,
                                const std::optional<DirichletCondition>& dirichletCondition,
                                LTS::Storage& ltsStorage);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOUNDARYMAPPINGS_H_
