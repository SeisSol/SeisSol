// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_IMPOSEDSLIPRATES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_IMPOSEDSLIPRATES_H_

#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::dr::output {
/// The output of the imposed slip rates, for which there is no strength. The shear tractions that
/// it writes are those of the Godunov state, before the slip rate changes them (see
/// adjustRotatedUpdatedStress()).
class ImposedSlipRates : public ReceiverOutputImpl<ImposedSlipRates> {
  public:
  template <typename Cfg>
  double computeLocalStrength(LocalInfo<Cfg>& /*local*/) {
    return 0.0;
  }

  /// The tractions that the imposed slip rate leaves, which no strength sets. Where the impedance
  /// couples the normal and the shear directions, they include the fault-normal traction.
  template <typename Cfg>
  void updateLocalTractions(LocalInfo<Cfg>& local, double /*strength*/, double /*strengthSlope*/) {
    applySlipRate(local,
                  stateAt<DynamicRupture::SlipRate1>(local, local.gpIndex),
                  stateAt<DynamicRupture::SlipRate2>(local, local.gpIndex));
  }

  template <typename Cfg>
  void adjustRotatedUpdatedStress(const LocalInfo<Cfg>& /*local*/,
                                  std::array<double, 6>& rotatedUpdatedStress,
                                  const std::array<double, 6>& rotatedStress) {
    // we plot the Stress from Godunov state, because we want
    // to see the traction change from the imposed slip distribution
    using namespace misc::quantity_indices;

    rotatedUpdatedStress[QuantityIndices::XY] = rotatedStress[QuantityIndices::XY];
    rotatedUpdatedStress[QuantityIndices::XZ] = rotatedStress[QuantityIndices::XZ];
  }

  [[nodiscard]] std::vector<std::size_t> getOutputVariables() const override {
    auto baseVector = ReceiverOutputImpl::getOutputVariables();
    // for the tractions (see updateLocalTractions)
    baseVector.push_back(drStorage_->info<DynamicRupture::SlipRate1>().index);
    baseVector.push_back(drStorage_->info<DynamicRupture::SlipRate2>().index);
    return baseVector;
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_IMPOSEDSLIPRATES_H_
