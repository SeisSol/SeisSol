// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "FreeSurfaceIntegrator.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Iterator.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <utils/logger.h>
#include <vector>

namespace seissol::solver {

FreeSurfaceIntegrator::FreeSurfaceIntegrator() = default;

FreeSurfaceIntegrator::~FreeSurfaceIntegrator() = default;

void FreeSurfaceIntegrator::initialize(LTS::Storage& ltsStorage,
                                       SurfaceLTS::Storage& surfaceStorage,
                                       const std::function<bool(std::size_t)>& isWritten) {
  this->surfaceStorage = &surfaceStorage;

  enabled_ = true;

  logInfo() << "Initializing free surface integrator.";
  initializeSurfaceStorage(ltsStorage, isWritten);
  logInfo() << "Initializing free surface integrator. Done.";
}

FreeSurfaceIntegrator::LocationFlag FreeSurfaceIntegrator::getLocationFlag(
    CellMaterialData materialData, FaceType faceType, unsigned int face) {
  if (isAcousticSideOfElasticAcousticInterface(materialData, face)) {
    return LocationFlag::Acoustic;
  } else if (isElasticSideOfElasticAcousticInterface(materialData, face)) {
    return LocationFlag::Elastic;
  } else if (faceType == FaceType::FreeSurface) {
    return LocationFlag::FreeSurface;
  } else if (faceType == FaceType::FreeSurfaceGravity) {
    return LocationFlag::FreeSurfaceWithGravity;
  } else {
    logError() << "Internal error in free surface integrator. Called for invalid cell.";
  }
}

void FreeSurfaceIntegrator::initializeSurfaceStorage(
    LTS::Storage& ltsStorage, const std::function<bool(std::size_t)>& isWritten) {
  // the faces that keep a displacement
  initializer::layoutFaces(
      ltsStorage, *surfaceStorage, [](const LTS::Layer& layer, std::size_t cell, std::size_t side) {
        return requiresDisplacement(
            layer.var<LTS::CellInformation>()[cell], layer.var<LTS::Material>()[cell], side);
      });

  // the faces of the output: the other copies of a cell, and the duplicates of a copy cell, take
  // theirs from the first one
  totalNumberOfFreeSurfaces = 0;
  backmap.clear();
  std::size_t faceOffset = 0;
  const seissol::initializer::LayerMask ghostMask(Ghost);
  for (auto [ltsLayer, surfaceLtsLayer] :
       seissol::common::zip(ltsStorage.leaves(ghostMask), surfaceStorage->leaves(ghostMask))) {
    // (with OpenMP enabled, Clang 18 does not let a lambda capture a structured binding)
    auto& layer = ltsLayer;
    auto& surfaceLayer = surfaceLtsLayer;
    // the displacements of a layer are held in the configuration of the layer
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      const auto* cellInformation = layer.var<LTS::CellInformation>();
      auto* faceDisplacements = layer.var<LTS::FaceDisplacements>(cfg);
      auto* faceDisplacementsDevice = layer.var<LTS::FaceDisplacementsDevice>(cfg);
      auto* displacementDofs = surfaceLayer.var<SurfaceLTS::DisplacementDofs>(cfg);
      auto* displacementDofsDevice =
          surfaceLayer.var<SurfaceLTS::DisplacementDofs>(cfg, initializer::AllocationPlace::Device);
      const auto* cellMaterialData = layer.var<LTS::Material>();
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      const auto* cellPosition = surfaceLayer.var<Faces::CellPosition>();
      const auto* faceSide = surfaceLayer.var<Faces::Side>();
      auto* locationFlag = surfaceLayer.var<SurfaceLTS::LocationFlag>();
      auto* meshId = surfaceLayer.var<SurfaceLTS::MeshId>();
      auto* copyId = surfaceLayer.var<SurfaceLTS::CopyId>();
      for (std::size_t face = 0; face < surfaceLayer.size(); ++face) {
        const auto cell = cellPosition[face].cell;
        const auto side = faceSide[face];
        faceDisplacements[cell][side] = displacementDofs[face];
        faceDisplacementsDevice[cell][side] = displacementDofsDevice[face];

        meshId[face] = secondaryInformation[cell].meshId;
        copyId[face] = secondaryInformation[cell].copyId;
        locationFlag[face] = static_cast<std::uint8_t>(
            getLocationFlag(cellMaterialData[cell], cellInformation[cell].faceTypes[side], side));

        if (secondaryInformation[cell].duplicate == 0 && secondaryInformation[cell].copyId == 0 &&
            isWritten(secondaryInformation[cell].meshId)) {
          backmap.push_back(faceOffset + face);
        }
      }
    });
    faceOffset += surfaceLayer.size();
  }
  totalNumberOfFreeSurfaces = backmap.size();
}

} // namespace seissol::solver
