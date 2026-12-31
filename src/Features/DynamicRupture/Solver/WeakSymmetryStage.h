// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTAGE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTAGE_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"

#include <cstddef>
#include <memory>

namespace seissol::dr {

/**
 * The work on the cells at the faults that take the symmetry of the stress only weakly, those of
 * the layer `fields` out of the layer `cells`: their additional stress fields go with their
 * prediction and their correction. The degrees of freedom of such a cell hold the whole stress,
 * projected onto its polynomials; its buffers and derivatives hold the stress without the fields,
 * which is what its neighbors see. Null if the cells of the configuration cannot have the fields
 * (see LTSWeakSymmetry::Available).
 */
template <typename Cfg>
std::unique_ptr<solver::CellStageBase> makeWeakSymmetryStage(monitoring::FlopCounter& flopCounter,
                                                             CompoundGlobalData<Cfg> globalData,
                                                             LTS::Layer& cells,
                                                             LTSWeakSymmetry::Layer& fields);

/// What the stage adds to the degrees of freedom of the cell at the place `place` of `fields` for
/// its prediction, if its fields have the amplitudes `amplitudes` (see solver::PredictionShift); on
/// the host.
template <typename Cfg>
void predictionShift(const CompoundGlobalData<Cfg>& globalData,
                     LTSWeakSymmetry::Layer& fields,
                     std::size_t place,
                     const Real<Cfg>* amplitudes,
                     Real<Cfg>* shift);

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTAGE_H_
