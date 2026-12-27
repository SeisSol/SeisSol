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

namespace seissol::initializer::internal {

/// Lays out the faces of the boundary conditions that keep data of their own in `storages`, a
/// storage per face type (see Boundary), and points every face of the cells of `storage` to its
/// face there (LTS::BoundarySlots).
void initBoundaryStorages(Boundary::Storages& storages, LTS::Storage& storage);
/// `withLayer` as for FreeSurfaceIntegrator::initialize()
void initSurfaceStorage(SurfaceLTS::Storage& surfaceStorage,
                        LTS::Storage& storage,
                        solver::FreeSurfaceIntegrator& freeSurfaceIntegrator,
                        bool withLayer);

} // namespace seissol::initializer::internal
#endif // SEISSOL_SRC_SIMULATION_INITPROCEDURE_INTERNAL_BOUNDARY_H_
