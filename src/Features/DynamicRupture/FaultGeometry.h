// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_FAULTGEOMETRY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_FAULTGEOMETRY_H_

#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/init.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace seissol::dr {

/// The quadrature point `point` of a fault face of the configuration `Cfg`, in the coordinates of
/// its plus face.
template <typename Cfg>
auto quadraturePoint(std::size_t point) -> geometry::FaceTransform::FaceVectorT {
  // the view only reads, but takes its data mutable
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
  const auto points =
      init::quadpoints<Cfg>::view::create(const_cast<Real<Cfg>*>(init::quadpoints<Cfg>::Values));
  return {multisim::multisimTranspose<Cfg>(points, point, 0),
          multisim::multisimTranspose<Cfg>(points, point, 1)};
}

/**
 * The quadrature point a point of the arrays of a fault face of the configuration `Cfg` stands for,
 * which interleave the fused simulations and are padded to the vector width; none for the padding.
 */
template <typename Cfg>
auto quadraturePointOf(std::size_t paddedPoint) -> std::optional<std::size_t> {
  const auto point = paddedPoint / Cfg::NumSimulations;
  if (point >= misc::NumBoundaryGaussPoints<Cfg>) {
    return std::nullopt;
  }
  return point;
}

/**
 * The frame of the fault face `faultId` at each of the quadrature points of a fault face of the
 * configuration `Cfg` (see geometry::faultFrameAt). On a plane face it is the frame of the fault at
 * every point.
 */
template <typename Cfg>
auto faultFramesAtPoints(std::size_t faultId, const geometry::MeshReader& mesh)
    -> std::vector<geometry::FaultFrame> {
  const auto& fault = mesh.getFault().at(faultId);
  const auto face = geometry::faultFaceTransformOf(faultId, mesh);
  std::vector<geometry::FaultFrame> frames;
  frames.reserve(misc::NumBoundaryGaussPoints<Cfg>);
  for (std::size_t point = 0; point < misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    frames.push_back(geometry::faultFrameAt(*face, fault, quadraturePoint<Cfg>(point)));
  }
  return frames;
}

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_FAULTGEOMETRY_H_
