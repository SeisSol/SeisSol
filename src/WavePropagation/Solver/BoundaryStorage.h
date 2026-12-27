// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Helper.h"
#include "WavePropagation/Solver/CellData.h"

#include <array>
#include <cstddef>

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

/**
 * The faces of the boundary conditions that keep data of their own (see
 * BoundarySetup::requiresFaceData): a storage of faces per face type, with the data of its type
 * alone (see CellData.h), and with the cell and the side of each face (see Faces). The faces of a
 * layer of the cells lie in the layer of the same color, and a cell keeps the index of the face of
 * each of its sides there (LTS::BoundarySlots).
 */
struct Boundary {
  /// the data of the faces of FaceType::FreeSurfaceGravity
  struct GravityFaces : public initializer::VariantVariable<GravitationalFreeSurfaceFace> {};
  /// the data of the faces of FaceType::Dirichlet
  struct DirichletFaces : public initializer::VariantVariable<DirichletFace> {};
  /// the data of the faces of FaceType::Analytical
  struct AnalyticalFaces : public initializer::VariantVariable<AnalyticalFace> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// the face types that keep data of their own, in the order of their storages
  static constexpr std::array<FaceType, 3> Types{
      FaceType::FreeSurfaceGravity, FaceType::Dirichlet, FaceType::Analytical};

  /// The index of the storage of the face type `type` among Types.
  static constexpr std::size_t indexOf(FaceType type) {
    for (std::size_t index = 0; index < Types.size(); ++index) {
      if (Types[index] == type) {
        return index;
      }
    }
    return Types.size();
  }

  /// The storages of the faces, one per face type of Types.
  struct Storages {
    std::array<Storage, Types.size()> storages;

    Storage& of(FaceType type) { return storages.at(indexOf(type)); }
    [[nodiscard]] const Storage& of(FaceType type) const { return storages.at(indexOf(type)); }

    void synchronizeTo(initializer::AllocationPlace place, void* stream) {
      for (auto& storage : storages) {
        storage.synchronizeTo(place, stream);
      }
    }
  };

  /// Registers the variables of the faces of the face type `type` (one of Types) in `storage`.
  static void addTo(Storage& storage, FaceType type) {
    const auto mask = initializer::LayerMask(Ghost);
    Faces::addTo(storage);
    switch (type) {
    case FaceType::FreeSurfaceGravity:
      storage.add<GravityFaces>(mask, Alignment, allocationModeBoundary());
      break;
    case FaceType::Dirichlet:
      storage.add<DirichletFaces>(mask, Alignment, allocationModeBoundary());
      break;
    case FaceType::Analytical:
      storage.add<AnalyticalFaces>(mask, Alignment, allocationModeBoundary());
      break;
    default:
      break;
    }
  }

  /// The faces of `storages` in the layer of the color `color`, which compute in the configuration
  /// `Cfg`, on the host or on the device (where a build for the host alone has none).
  template <typename Cfg>
  static BoundaryFacesOfLayer<Cfg>
      facesOfLayer(Storages& storages, std::size_t color, initializer::AllocationPlace place) {
    BoundaryFacesOfLayer<Cfg> faces;
    faces.gravity =
        storages.of(FaceType::FreeSurfaceGravity).layer(color).var<GravityFaces>(Cfg(), place);
    faces.dirichlet =
        storages.of(FaceType::Dirichlet).layer(color).var<DirichletFaces>(Cfg(), place);
    faces.analytical =
        storages.of(FaceType::Analytical).layer(color).var<AnalyticalFaces>(Cfg(), place);
    return faces;
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_BOUNDARYSTORAGE_H_
