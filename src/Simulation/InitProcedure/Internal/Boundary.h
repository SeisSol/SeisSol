// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_BOUNDARY_H_
#define SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_BOUNDARY_H_

#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/BoundaryStorage.h"

#include <cstddef>
#include <functional>

namespace seissol::initializer::internal {

void initBoundaryStorage(Boundary::Storage& boundaryStorage, LTS::Storage& storage);
/// `isWritten` as for FreeSurfaceIntegrator::initialize()
void initSurfaceStorage(SurfaceLTS::Storage& surfaceStorage,
                        LTS::Storage& storage,
                        solver::FreeSurfaceIntegrator& freeSurfaceIntegrator,
                        const std::function<bool(std::size_t)>& isWritten);

} // namespace seissol::initializer::internal
#endif // SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_BOUNDARY_H_
