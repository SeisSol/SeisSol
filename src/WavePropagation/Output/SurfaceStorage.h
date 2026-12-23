// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACESTORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACESTORAGE_H_

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
namespace seissol {

/**
 * The faces of the free surface (and the elastic sides of elastic-acoustic interfaces), which keep
 * their displacements (see Faces for the cell and the side of each).
 */
struct SurfaceLTS {
  // held in the reals and the layout of the configuration of the layer
  template <typename Cfg>
  using FaceDisplacementArray = Real<Cfg>[tensor::faceDisplacement<Cfg>::size()];

  struct MeshId : public seissol::initializer::Variable<std::size_t> {};
  // the simulation copy of the cell of the face
  struct CopyId : public seissol::initializer::Variable<std::size_t> {};
  struct LocationFlag : public seissol::initializer::Variable<std::uint8_t> {};

  struct DisplacementDofs : public seissol::initializer::VariantVariable<FaceDisplacementArray> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;
  template <typename Cfg>
  using Ref = initializer::CellRef<Cfg>;
  using Backmap = initializer::StorageBackmap<1>;

  static void addTo(Storage& storage) {
    const seissol::initializer::LayerMask ghostMask(Ghost);
    Faces::addTo(storage);
    storage.add<MeshId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
    storage.add<CopyId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
    storage.add<LocationFlag>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);

    storage.add<DisplacementDofs>(ghostMask, PagesizeHeap, allocationModeBoundary());
  }

  /// Where the displacements of the faces of the layer of the color `color` of `storage` start,
  /// which compute in the configuration `Cfg`, on the host or on the device (where a build for the
  /// host alone has none); a cell finds the face of one of its sides at the index it keeps for it
  /// (LTS::SurfaceSlots).
  template <typename Cfg>
  static FaceDisplacementArray<Cfg>* displacementsOfLayer(Storage& storage,
                                                          std::size_t color,
                                                          initializer::AllocationPlace place) {
    return storage.layer(color).var<DisplacementDofs>(Cfg(), place);
  }
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACESTORAGE_H_
