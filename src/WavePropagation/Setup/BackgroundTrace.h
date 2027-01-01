// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_BACKGROUNDTRACE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_BACKGROUNDTRACE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>

namespace seissol::initializer {

/**
 * What a damaged cell of the configuration `Cfg` writes on its face `side` per unit of time as long
 * as nothing moves in it (LTS::FaceTraces), into `trace`: the trace of its background stress alone.
 * `stressAt(node)` is that stress at the node `node` of the step of the cell, in Voigt order
 * (DamageMaterial::transportedBackground).
 *
 * The kernels take the stress through the modes of the cell and onto the face as those of a step do
 * with the stress they evaluate at the nodes. So a face that takes this trace off what the cell
 * writes takes all of it off, to rounding, also where the background varies inside the cell.
 */
template <typename Cfg, typename StressT>
void backgroundTrace(const StressT& stressAt, std::size_t side, Real<Cfg>* trace) {
  using real = Real<Cfg>;
  static_assert(Cfg::NumSimulations == 1, "a damaged solid fuses no simulations");
  const auto pool = seissol::Pool<Cfg>::host();

  alignas(Alignment) real background[tensor::backgroundNodal<Cfg>::size()]{};
  auto view = init::backgroundNodal<Cfg>::view::create(background);
  for (std::size_t node = 0; node < tensor::backgroundNodal<Cfg>::Shape[0]; ++node) {
    const auto stress = stressAt(node);
    for (std::size_t component = 0; component < stress.size(); ++component) {
      view(node, component) = static_cast<real>(stress[component]);
    }
  }

  alignas(Alignment) real transported[tensor::I<Cfg>::size()]{};
  kernel::backgroundTransport<Cfg> toModes;
  toModes.bindGlobals(pool);
  toModes.backgroundNodal = background;
  toModes.I = transported;
  toModes.execute();

  kernel::faceTrace<Cfg> toFace;
  toFace.bindGlobals(pool);
  toFace.I = transported;
  toFace.faceTrace = trace;
  toFace.execute(side);
}

/// What the damaged cell at `position` in `ltsStorage`, of the configuration `Cfg`, writes on its
/// face `side` per unit of time as long as nothing moves in it, into `trace` (see
/// backgroundTrace()): from its material at the nodes of its step, where it may vary inside the
/// cell, else from its one material. The cell may be a ghost cell.
template <typename Cfg>
void backgroundTraceOf(LTS::Storage& ltsStorage,
                       const StoragePosition& position,
                       std::size_t side,
                       Real<Cfg>* trace) {
  if constexpr (NodalParameters<Cfg>) {
    const auto& samples = ltsStorage.lookup<LTS::NodalMaterialData>(Cfg(), position);
    backgroundTrace<Cfg>(
        [&](std::size_t node) { return samples[node].transportedBackground(); }, side, trace);
  } else {
    const auto background =
        ltsStorage.lookup<LTS::MaterialData>(Cfg(), position).transportedBackground();
    backgroundTrace<Cfg>([&](std::size_t /*node*/) { return background; }, side, trace);
  }
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_BACKGROUNDTRACE_H_
