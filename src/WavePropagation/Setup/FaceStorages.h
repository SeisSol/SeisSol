// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESTORAGES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESTORAGES_H_

#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/BoundaryStorage.h"

#include <cstddef>
#include <functional>

namespace seissol::initializer {

/// Lays out the faces of the boundary conditions that keep data of their own in `storages`, a
/// storage per face type (see Boundary) in the layers of their cells, and points every face of the
/// cells of `storage` to its face there (LTS::BoundarySlots).
void initBoundaryStorages(Boundary::Storages& storages, LTS::Storage& storage);

/// Lays out the faces that keep a displacement in `surfaceStorage`, with `freeSurfaceIntegrator`,
/// which points the faces of the cells of `storage` to it; `isWritten` as for
/// FreeSurfaceIntegrator::initialize().
void initSurfaceStorage(SurfaceLTS::Storage& surfaceStorage,
                        LTS::Storage& storage,
                        solver::FreeSurfaceIntegrator& freeSurfaceIntegrator,
                        const std::function<bool(std::size_t)>& isWritten);

} // namespace seissol::initializer
#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESTORAGES_H_
