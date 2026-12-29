// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "FaceStorages.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>

namespace seissol::initializer {

// the storages of the faces of the boundary conditions are those of the face types that keep data
// of their own
static_assert(std::ranges::all_of(FaceTypes, [](FaceType faceType) {
  return boundaryProperties(faceType).requiresFaceData ==
         (Boundary::indexOf(faceType) < Boundary::Types.size());
}));

void initBoundaryStorages(Boundary::Storages& storages, LTS::Storage& storage) {
  const LayerMask ghostMask(Ghost);
  for (auto& layer : storage.leaves(ghostMask)) {
    auto* slots = layer.var<LTS::BoundarySlots>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      slots[cell].fill(LTS::NoBoundarySlot);
    }
  }

  for (const auto type : Boundary::Types) {
    auto& faces = storages.of(type);
    faces.setName("boundary-" + std::string(faceTypeName(type)));
    Boundary::addTo(faces, type);
    // the faces of the type, in the layers of their cells
    layoutFaces(
        storage, faces, [type](const LTS::Layer& layer, std::size_t cell, std::size_t side) {
          return layer.var<LTS::CellInformation>()[cell].faceTypes[side] == type;
        });

    // every face of the type points to its index among the faces of its layer
    for (auto& facesLayer : faces.leaves(ghostMask)) {
      auto& cellLayer = storage.layer(facesLayer.id());
      auto* slots = cellLayer.var<LTS::BoundarySlots>();
      const auto* cellPosition = facesLayer.var<Faces::CellPosition>();
      const auto* faceSide = facesLayer.var<Faces::Side>();
      for (std::size_t face = 0; face < facesLayer.size(); ++face) {
        assert(cellPosition[face].color == facesLayer.id());
        slots[cellPosition[face].cell][faceSide[face]] = static_cast<std::uint32_t>(face);
      }
    }
  }
}

void initSurfaceStorage(SurfaceLTS::Storage& surfaceStorage,
                        LTS::Storage& storage,
                        solver::FreeSurfaceIntegrator& freeSurfaceIntegrator,
                        const std::function<bool(std::size_t)>& isWritten) {
  surfaceStorage.setName("surface");
  SurfaceLTS::addTo(surfaceStorage);

  // TODO: move freeSurfaceIntegrator initialization here, once separated from the IO (cf. #1180).
  freeSurfaceIntegrator.initialize(storage, surfaceStorage, isWritten);
}

} // namespace seissol::initializer
