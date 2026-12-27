// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_

#include "Alignment.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Helper.h"
#include "WavePropagation/Solver/CellData.h"

namespace seissol {

inline auto allocationModeBoundary() {
  using namespace initializer;
  if constexpr (!isDeviceOn()) {
    return AllocationMode::HostOnly;
  } else {
    // pinned on the host, so that the copies of the data for the outputs do not block (see
    // HostSnapshot)
    const auto modeMaybeCompress = useDeviceL2Compress() ? AllocationMode::HostDeviceCompressPinned
                                                         : AllocationMode::HostDeviceSplitPinned;
    return useUSM() ? AllocationMode::HostDeviceUnified : modeMaybeCompress;
  }
}

/// The faces of the boundary conditions that keep data of their own (see Faces for the cell and the
/// side of each).
struct Boundary {
  /// What a face keeps for its boundary condition, on the host and on the device; see
  /// BoundaryFaceInformation.
  struct FaceInformation : public initializer::VariantVariable<BoundaryFaceInformation> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;
  template <typename Cfg>
  using Ref = initializer::CellRef<Cfg>;
  using Backmap = initializer::StorageBackmap<1>;

  static void addTo(Storage& storage) {
    const auto mask = initializer::LayerMask(Ghost);
    Faces::addTo(storage);
    storage.add<FaceInformation>(mask, Alignment, allocationModeBoundary());
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_
