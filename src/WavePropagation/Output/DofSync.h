// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_

#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <cstddef>
#include <vector>

namespace seissol::writer {

/// Brings the unknowns of the ghost cells (LTS::DofsHalo) up to date, for the outputs that read
/// both sides of a fault between two ranks: the energies and the fault output.
class DofSync {
  public:
  void setup(const initializer::MeshLayout& layout, LTS::Storage* storage);

  /// Exchanges the variable `OnCopy` of `storage`, which holds further unknowns of the cells, into
  /// its variable `OnGhost` along with the others. `layout` has the regions of layout(), with the
  /// numbers of the cells in `storage`.
  template <typename OnCopy, typename OnGhost>
  void add(const initializer::MeshLayout& layout, initializer::Storage& storage) {
    exchanges_.push_back(Exchange{.layout = layout,
                                  .storage = &storage,
                                  .onCopy = storage.info<OnCopy>().index,
                                  .onGhost = storage.info<OnGhost>().index});
    hostData_.add<OnCopy>(storage);
  }

  /// The cells that the ranks exchange, once setup() has been called.
  [[nodiscard]] const initializer::MeshLayout& layout() const { return exchanges_.at(0).layout; }

  /// What has to be up to date on the host before syncDofs(): the unknowns of the cells.
  [[nodiscard]] const initializer::HostData& hostData() const { return hostData_; }

  /// Collective. Exchanges the unknowns in the memory of the host, so those of the device have to
  /// be copied there first (see hostData()); does nothing if the last call was for the same `time`.
  void syncDofs(double time);

  private:
  /// The cells of the variables `onCopy` of the copy layers and `onGhost` of the ghost layers.
  struct Exchange {
    initializer::MeshLayout layout;
    initializer::Storage* storage{nullptr};
    std::size_t onCopy{0};
    std::size_t onGhost{0};
  };

  static void run(const Exchange& exchange);

  std::vector<Exchange> exchanges_;
  initializer::HostData hostData_;
  double time_{-1};
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_
