// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SOLVER_STORAGE_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SOLVER_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"

namespace seissol {

/**
 * The data of the sponge in the storage of the cells (see LTS), which the sponge adds there itself
 * (see addTo()).
 */
struct LTSSponge {
  template <typename Cfg>
  using RateArray = Real<Cfg>[tensor::spongeRate<Cfg>::size()];

  /// the rates at which the waves of a cell decay at its vertices, in 1/s
  struct Rate : public initializer::VariantVariable<RateArray> {};

  /// Adds the data to the storage of the cells; without a sponge, for no layer.
  static void addTo(LTS::Storage& storage, bool sponge) {
    using namespace initializer;
    storage.add<Rate>(sponge ? LayerMask(Ghost)
                             : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
                      Alignment,
                      LTS::allocationModeWP(LTS::AllocationPreset::ConstantShared),
                      true);
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_SPONGE_SOLVER_STORAGE_H_
