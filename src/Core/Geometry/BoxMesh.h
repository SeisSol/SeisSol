// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_BOXMESH_H_
#define SEISSOL_SRC_CORE_GEOMETRY_BOXMESH_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>

namespace seissol::geometry {

/**
 * A box of cubes, each of them cut into six tetrahedra along the same diagonal (the triangulation
 * of Kuhn), so that the tetrahedra of neighboring cubes meet face to face: a mesh without a file,
 * e.g. for tests and for the proxy.
 */
struct BoxMeshSpec {
  //! the cubes along x, y and z
  std::array<std::size_t, Cell::Dim> cubes{4, 4, 4};
  //! the corner of the box with the smallest coordinates, and the extent of the box
  CoordinateT origin{0, 0, 0};
  CoordinateT extent{1, 1, 1};
  //! whether the box is periodic along an axis, which needs two cubes along it at least
  std::array<bool, Cell::Dim> periodic{true, true, true};
  //! the boundary tags of the faces at the lower and the upper end of each axis that is not
  //! periodic (see FaceMap; the default face map takes 1 for the free surface, 5 for absorbing)
  std::array<std::array<std::uint32_t, 2>, Cell::Dim> boundaryTags{{{5, 5}, {5, 5}, {5, 5}}};
  //! the mesh group of a cell by its center; group 1 for all cells if empty
  std::function<int(const CoordinateT& center)> group;
};

/// The cells of the box.
std::size_t boxCellCount(const BoxMeshSpec& spec);

/**
 * The reader of the mesh of the box (see PUMLReader), with the face map `faceMap` for the boundary
 * tags, which has to outlive it. The cells follow each other by their cubes along z, then y, then
 * x, and are spread evenly over the ranks in that order: partitioned without a partitioning
 * library, every rank holds a slab of the box along x. The box goes through `transform` and gets
 * the layers `layers`, as the mesh of a file does. Collective; the partitioning comes next
 * (see PUMLReader::partition()).
 */
std::unique_ptr<PUMLReader>
    readBoxMesh(const BoxMeshSpec& spec,
                const FaceMap& faceMap,
                const initializer::parameters::MeshTransform& transform = {},
                const initializer::parameters::AbsorbingLayerParameters& layers = {});

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_BOXMESH_H_
