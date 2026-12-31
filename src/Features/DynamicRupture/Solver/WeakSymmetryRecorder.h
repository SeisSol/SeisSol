// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYRECORDER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYRECORDER_H_

#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"

namespace seissol::dr {

/// The names of the batches of the cells with a weak symmetry of the stress, and of their
/// variables (see LTSWeakSymmetry); besides these, the batches take the variables of the cells.
struct WeakSymmetryBatches {
  /// the cells by the side with the fields
  struct PredictionTag {};
  static constexpr recording::KernelName<PredictionTag> Prediction{};
  /// the cells by that side, and by how it sees the face (see misc::NumFaceRelations)
  struct CorrectionTag {};
  static constexpr recording::KernelName<CorrectionTag> Correction{};

  struct AmplitudesTag {};
  static constexpr recording::BatchVariable<AmplitudesTag> Amplitudes{};
  struct MisfitsTag {};
  static constexpr recording::BatchVariable<MisfitsTag> Misfits{};
  struct SavedTag {};
  static constexpr recording::BatchVariable<SavedTag> Saved{};
  struct MatricesTag {};
  static constexpr recording::BatchVariable<MatricesTag> Matrices{};
};

/// Records the batches of the cells of `fields` in the layers of `cells`; after those of the wave
/// propagation.
void recordWeakSymmetry(LTS::Storage& cells, LTSWeakSymmetry::Storage& fields);

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYRECORDER_H_
