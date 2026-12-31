// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_DEVICEBATCHES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_DEVICEBATCHES_H_

#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/IntegralExchange.h"

namespace seissol::initializer {

/**
 * Sets the sizes of the scratchpads that the wave propagation needs on a device in the copy and
 * interior layers of `cells` (mostly for the boundary conditions), once their buffers and
 * neighbors are set up; the features size theirs (solver::Feature::sizeScratchpads()) before the
 * storage allocates them. What the correction needs of them depends on its form `correction` (see
 * recording::evaluatedTracesStart() and recording::IntegralExchange).
 */
void sizeWavePropagationScratchpads(LTS::Storage& cells,
                                    const recording::CorrectionForm& correction);

/**
 * Records the batches of the local and the neighbor integration of the copy and interior layers of
 * `cells` on a device, each in its configuration, with the gravitational acceleration
 * `gravitationalAcceleration` (of the free surface with gravity), the data of the faces of the
 * boundary conditions in `boundaryStorages` (see Boundary) and the displacements of the faces of
 * the surface in `surfaceStorage` (see SurfaceLTS; cells without such faces may leave them out);
 * the features record theirs (solver::Feature::recordBatches()). `correction` as for the
 * scratchpads.
 */
void recordWavePropagation(LTS::Storage& cells,
                           double gravitationalAcceleration,
                           Boundary::Storages* boundaryStorages,
                           SurfaceLTS::Storage* surfaceStorage,
                           const recording::CorrectionForm& correction);

/**
 * Logs how many cells of all ranks read the time integrals of their neighbors with a correction of
 * the form `correction`, and how many leave more than these for that, if any may (see
 * recording::IntegralExchange).
 */
void logIntegralReaders(LTS::Storage& cells, const recording::CorrectionForm& correction);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_DEVICEBATCHES_H_
