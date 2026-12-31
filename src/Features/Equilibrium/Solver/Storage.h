// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_STORAGE_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"

namespace seissol {

/**
 * The data of the pre-run for the equilibrium in the storage of the cells (see LTS), which it adds
 * there itself (see addTo()).
 */
struct LTSEquilibrium {
  template <typename Cfg>
  using RateArray = Real<Cfg>[tensor::Q<Cfg>::size()];

  /// the constant rate at which the unknowns of a cell change by its weight, and by what holds its
  /// faces at the boundary of the model
  struct Rate : public initializer::VariantVariable<RateArray> {};

  /// Adds the data to the storage of the cells.
  static void addTo(LTS::Storage& storage) {
    using namespace initializer;
    storage.add<Rate>(LayerMask(Ghost),
                      Alignment,
                      LTS::allocationModeWP(LTS::AllocationPreset::ConstantShared),
                      true);
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_STORAGE_H_
