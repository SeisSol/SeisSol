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
#include <vector>

namespace seissol::geometry {

/**
 * A fault in a box: a rectangle in one of its grid planes. The faces of the cells on both sides of
 * it get its tag.
 */
struct BoxFault {
  //! the grid planes that bound the rectangle along each axis, counted from the lower end of the
  //! box; along one axis, the normal of the fault, both are the plane it lies in, which has to have
  //! cubes on both sides
  std::array<std::array<std::size_t, 2>, Cell::Dim> planes{};
  //! the boundary tag, up to 255 (see FaceMap; the default face map takes 3 and all from 65 on for
  //! faults)
  std::uint32_t tag{3};
};

/**
 * A box of cubes, each of them cut into six tetrahedra along the same diagonal (the triangulation
 * of Kuhn), so that the tetrahedra of neighboring cubes meet face to face: a mesh without a file,
 * e.g. for tests, for the proxy and for first examples.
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
  //! the coordinates of the grid planes between the cubes along each axis, in ascending order, with
  //! both ends of the box: one more than the cubes along it (see gridPlanes()). Along an axis
  //! without any, the cubes are all the same size; with them, `origin` and `extent` do not count.
  std::array<std::vector<double>, Cell::Dim> planes{};
  //! whether every other cube along each axis is cut as the mirror image of those next to it. The
  //! cells on both sides of a grid plane then mirror each other (as far as the cubes do), and the
  //! diagonals of the squares in it alternate; otherwise, all cubes are cut alike.
  bool mirrored{false};
  //! the faults; where they overlap, the first one counts (with an initializer, for a designated
  //! initialization to be able to leave them out without a warning)
  // NOLINTNEXTLINE(readability-redundant-member-init)
  std::vector<BoxFault> faults{};
};

/// The cells of the box.
std::size_t boxCellCount(const BoxMeshSpec& spec);

/// The vertices of the box.
std::size_t boxVertexCount(const BoxMeshSpec& spec);

/// The coordinates of the grid planes of the box along the axis `d`, one more than its cubes.
std::vector<double> boxPlanes(const BoxMeshSpec& spec, std::size_t d);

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
