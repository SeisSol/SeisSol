// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_FREESURFACEINTEGRATOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_FREESURFACEINTEGRATOR_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Output/SurfaceStorage.h"

#include <cstddef>
#include <functional>
#include <memory>

namespace seissol::solver {
/// The setup of the faces that keep a displacement (see requiresDisplacement()): lays them out in
/// the storage of the surface, points the cells to their displacements, and lists the faces that
/// the output of the free surface writes. The displacements themselves are integrated by the
/// clusters and the kernels of the wave propagation.
class FreeSurfaceIntegrator {
  public:
  static constexpr std::size_t NumComponents = 3;

  private:
  /// The surface that a face lies on, as the output of the free surface writes it: the solid
  /// (Elastic) or the fluid (Acoustic) side of the interface between the two, or a free surface.
  enum class LocationFlag : std::uint8_t {
    Elastic = 0,
    Acoustic = 1,
    FreeSurface = 2,
    FreeSurfaceWithGravity = 3
  };

  bool enabled_{false};

  void initializeSurfaceStorage(LTS::Storage& ltsStorage,
                                const std::function<bool(std::size_t)>& isWritten);

  static LocationFlag
      getLocationFlag(CellMaterialData materialData, FaceType faceType, unsigned face);

  public:
  std::size_t totalNumberOfFreeSurfaces{0};
  /// The faces that the output writes, as positions in `surfaceStorage` over all of its layers:
  /// each face once, of the first simulation copy of its cell, and without the duplicates of copy
  /// cells.
  std::vector<std::size_t> backmap;

  /// Not owned; null before initialize().
  SurfaceLTS::Storage* surfaceStorage{nullptr};

  explicit FreeSurfaceIntegrator();
  ~FreeSurfaceIntegrator();

  FreeSurfaceIntegrator(const FreeSurfaceIntegrator&) = delete;
  auto operator=(const FreeSurfaceIntegrator&) -> FreeSurfaceIntegrator& = delete;

  FreeSurfaceIntegrator(FreeSurfaceIntegrator&&) = delete;
  auto operator=(FreeSurfaceIntegrator&&) -> FreeSurfaceIntegrator& = delete;

  /// Takes the faces of the output from `ltsStorage`: those of the cells `cell` of the mesh of
  /// this rank for which `isWritten(cell)` holds.
  void initialize(LTS::Storage& ltsStorage,
                  SurfaceLTS::Storage& surfaceStorage,
                  const std::function<bool(std::size_t)>& isWritten);

  void calculateOutput() const;

  [[nodiscard]] bool enabled() const { return enabled_; }
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_FREESURFACEINTEGRATOR_H_
