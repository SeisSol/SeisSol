// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXSTATES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXSTATES_H_

#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/RiemannDamping.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <cstddef>
#include <type_traits>

namespace seissol::initializer {

/**
 * Turns the Godunov states of the two sides of a face of a cell of the configuration `Cfg`
 * (transposed, as model::getTransposedGodunovState gives them) into the states the flux `setting`
 * takes: with its shares of the upwind damping, and blended with the centered flux, the mean of the
 * two sides, by its share of the Godunov flux. The Godunov flux itself leaves them as they are. The
 * damping of the Rusanov flux is no part of a state: it acts on the jumps of all quantities
 * (FluxSetting::rusanovFactor).
 */
template <typename Cfg, typename LocalViewT, typename NeighborViewT>
void toFluxStates(const parameters::FluxSetting& setting,
                  LocalViewT& godunovLocal,
                  NeighborViewT& godunovNeighbor) {
  const double share = setting.godunovShare();
  if (share != 0.0 && !seissol::model::isUpwindDamping(setting.damping)) {
    seissol::model::scaleRiemannDamping<seissol::model::MaterialOf<Cfg>>(
        godunovLocal, godunovNeighbor, setting.damping);
  }
  if (share == 1.0) {
    return;
  }
  const auto blend = [&](auto& state) {
    using RealT = std::decay_t<decltype(state(0, 0))>;
    for (std::size_t i = 0; i < tensor::QgodLocal<Cfg>::Shape[0]; ++i) {
      for (std::size_t j = 0; j < tensor::QgodLocal<Cfg>::Shape[1]; ++j) {
        if (state.isInRange(i, j)) {
          const double central = i == j ? 0.5 : 0.0;
          // (without a share, the Godunov state does not count, whatever it is)
          state(i, j) = static_cast<RealT>(
              share == 0.0 ? central : share * state(i, j) + (1 - share) * central);
        }
      }
    }
  };
  blend(godunovLocal);
  blend(godunovNeighbor);
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXSTATES_H_
