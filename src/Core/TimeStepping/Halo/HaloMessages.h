// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOMESSAGES_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOMESSAGES_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"

#include <cstddef>
#include <tuple>
#include <vector>

namespace seissol::solver {

/**
 * What the cells of one time cluster and configuration on a rank write for those of another one on
 * another rank: the smallest part of a message of the halo exchange. The rank that sends it keeps
 * it with a copy layer (that of the cells that write it), the one that receives it with a ghost
 * layer (that of the same cells there).
 */
struct HaloPart {
  /// whether this rank sends it, or receives it
  bool sent{false};
  /// the rank at the other end
  int rank{-1};
  /// the time cluster and the configuration of the cells that write it, and of those that read it
  std::size_t writerCluster{0};
  std::size_t readerCluster{0};
  ConfigId writerConfig{0};
  ConfigId readerConfig{0};
  /// the reals that the cells write
  RealType datatype{RealType::F64};
  /// both sides know it by this tag
  std::size_t tag{0};

  /// the layer it is kept with on this rank (by its color), and which region of its cells it is
  std::size_t layer{0};
  std::size_t region{0};
  std::size_t bytes{0};

  /// where it lies: in the memory of which layer, and from which byte on (see placeHaloParts())
  std::size_t home{0};
  std::size_t offset{0};

  /// Parts that agree in this share a message: those of all configurations do, as long as they are
  /// in the same reals.
  [[nodiscard]] auto message() const {
    return std::tuple(sent, writerCluster, readerCluster, rank, datatype);
  }
};

/**
 * Sorts the parts by their messages, and within a message in an order that the two ranks agree on.
 * The parts of a message get their places one after the other, in the memory of the layer that the
 * first of them is kept with. `memory` holds how many bytes each layer (by its color) takes
 * otherwise; the parts go behind that, and it grows by them.
 */
void placeHaloParts(std::vector<HaloPart>& parts, std::vector<std::size_t>& memory);

/**
 * The halo exchange of the parts, once they have their places: `memory` is where the memory of each
 * layer begins (by its color).
 */
HaloCommunication haloExchanges(const std::vector<HaloPart>& parts,
                                const std::vector<void*>& memory,
                                const initializer::LTSColorMap& colorMap);

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOMESSAGES_H_
