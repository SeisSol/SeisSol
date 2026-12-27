// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Boundary.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Iterator.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <functional>

namespace seissol::initializer::internal {

void initBoundaryStorage(Boundary::Storage& boundaryStorage, LTS::Storage& storage) {
  boundaryStorage.setName("boundary");
  Boundary::addTo(boundaryStorage);
  // the faces of the boundary conditions that keep data of their own
  layoutFaces(
      storage, boundaryStorage, [](const LTS::Layer& layer, std::size_t cell, std::size_t side) {
        return boundaryProperties(layer.var<LTS::CellInformation>()[cell].faceTypes[side])
            .requiresFaceData;
      });

  // every face of a cell points to the data of its boundary condition, if it has any; the faces of
  // a layer have the configuration of the layer
  const LayerMask ghostMask(Ghost);
  for (auto [ltsLayer, boundaryLtsLayer] :
       seissol::common::zip(storage.leaves(ghostMask), boundaryStorage.leaves(ghostMask))) {
    auto& layer = ltsLayer;
    auto& boundaryLayer = boundaryLtsLayer;
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      auto* boundaryMapping = layer.var<LTS::BoundaryMapping>(Cfg());
      auto* boundaryMappingDevice = layer.var<LTS::BoundaryMappingDevice>(Cfg());
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
          boundaryMapping[cell][side] = CellBoundaryMapping<Cfg>();
          boundaryMappingDevice[cell][side] = CellBoundaryMapping<Cfg>();
        }
      }

      const auto* cellPosition = boundaryLayer.var<Faces::CellPosition>();
      const auto* faceSide = boundaryLayer.var<Faces::Side>();
      auto* faceInformation =
          boundaryLayer.var<Boundary::FaceInformation>(Cfg(), AllocationPlace::Host);
      // (a build for the host alone keeps no copy of the data on the device)
      auto* faceInformationDevice =
          boundaryLayer.var<Boundary::FaceInformation>(Cfg(), AllocationPlace::Device);
      for (std::size_t face = 0; face < boundaryLayer.size(); ++face) {
        const auto cell = cellPosition[face].cell;
        const auto side = faceSide[face];
        boundaryMapping[cell][side] = CellBoundaryMapping<Cfg>(faceInformation[face]);
        if (faceInformationDevice != nullptr) {
          boundaryMappingDevice[cell][side] = CellBoundaryMapping<Cfg>(faceInformationDevice[face]);
        }
      }
    });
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

} // namespace seissol::initializer::internal
