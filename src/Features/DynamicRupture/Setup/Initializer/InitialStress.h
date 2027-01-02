// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALSTRESS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALSTRESS_H_

#include "Core/Common/Real.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <array>
#include <cstddef>
#include <cstdint>

namespace seissol::dr::initializer {

/// The stress that the faults of a layer start out under, from its storage: that of every stress
/// source that is in effect at the beginning of the simulation, and not only the initial state.
template <typename Cfg>
class InitialStress {
  public:
  using real = Real<Cfg>;

  InitialStress(DynamicRupture::Layer& layer,
                const seissol::initializer::parameters::DRParameters& parameters)
      : sourceCount_(stressSourceCount(parameters)),
        stress_(layer.var<DynamicRupture::StressSourceInFaultCS>(Cfg())),
        pressure_(layer.var<DynamicRupture::StressSourcePressure>(Cfg())),
        onset_(layer.var<DynamicRupture::StressSourceOnset>(Cfg())),
        riseTime_(layer.var<DynamicRupture::StressSourceRiseTime>(Cfg())) {}

  /// the stress at the point `pointIndex` of the face `ltsFace` (Pa), see stressAtTime()
  [[nodiscard]] std::array<real, 6> stress(std::size_t ltsFace, std::uint32_t pointIndex) const {
    const auto first = ltsFace * sourceCount_;
    return stressAtTime<Cfg>(&stress_[first],
                             &riseTime_[first],
                             &onset_[first],
                             sourceCount_,
                             pointIndex,
                             static_cast<real>(0.0));
  }

  /// The normal stress there that the friction acts on (Pa), which the pore pressure of a porous
  /// medium takes a part of. The one of the shear zone, with thermal pressurization, is not in it.
  [[nodiscard]] real normalStress(std::size_t ltsFace, std::uint32_t pointIndex) const {
    const auto first = ltsFace * sourceCount_;
    return stress(ltsFace, pointIndex)[misc::quantity_indices::XX] +
           pressureAtTime<Cfg>(&pressure_[first],
                               &riseTime_[first],
                               &onset_[first],
                               sourceCount_,
                               pointIndex,
                               static_cast<real>(0.0));
  }

  private:
  std::uint32_t sourceCount_;
  const real (*stress_)[6][misc::NumPaddedPoints<Cfg>];
  const real (*pressure_)[misc::NumPaddedPoints<Cfg>];
  const real (*onset_)[misc::NumPaddedPoints<Cfg>];
  const real (*riseTime_)[misc::NumPaddedPoints<Cfg>];
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALSTRESS_H_
