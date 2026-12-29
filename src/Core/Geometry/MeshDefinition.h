// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_GEOMETRY_MESHDEFINITION_H_
#define SEISSOL_SRC_CORE_GEOMETRY_MESHDEFINITION_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"

#include <cstddef>
#include <vector>

namespace seissol {

/// A cell of the mesh on this rank, with its faces numbered as in MeshTools::FACE2NODES.
struct Element {
  /// the id of the cell in the whole mesh, i.e. its position in the mesh file
  size_t globalId{};
  /// the position of the cell in MeshReader::getElements()
  size_t localId{};
  std::array<size_t, Cell::NumVertices> vertices{};
  /// the local ids of the cells behind the faces; empty at the boundary of the domain, and where
  /// the cell is on another rank
  std::array<OptionalSize, Cell::NumFaces> neighbors;
  /// the numbers of the faces in the cells behind them
  std::array<int8_t, Cell::NumFaces> neighborSides{};
  std::array<int8_t, Cell::NumFaces> sideOrientations{};
  /// the types of the faces
  std::array<FaceType, Cell::NumFaces> boundaries{};
  /// the ranks of the cells behind the faces; this rank at the boundary of the domain
  std::array<int, Cell::NumFaces> neighborRanks{};
  /// the positions of the faces to other ranks in MPINeighbor::elements
  std::array<size_t, Cell::NumFaces> mpiIndices{};
  /// the mesh group of the cell
  int group{};
  /// the tags of the faces in the mesh file, of all faces and not only of those of a fault
  std::array<int, Cell::NumFaces> faultTags{};
  std::size_t clusterId{};
  /// the largest time step the cell allows, in s
  double timestep{};
  /** Whether the cell is weight-adjusted, decided where its time step is (see WeightAdjustable) */
  bool weightAdjusted{false};
  /** Whether the cell is curved, decided where its time step is (see initializer::CurvedCell) */
  bool curved{false};
  /** The variant of the configuration of its mesh group the cell computes in (OperatorVariant as a
   * number): what it needs itself where its time step is decided, and what its neighbours need of
   * it once the mesh is partitioned (see initializer::closeVariants) */
  std::uint8_t variant{0};
  /** Whether the material varies inside the cell, decided where its time step is */
  bool materialVaries{false};
  /** The order the cell computes in instead of the one of the configuration of its mesh group, or
   * zero; decided where its time step is (see parameters::LowerOrders) */
  std::uint8_t lowerOrder{0};
  /// the place in MeshReader::getExtrudedCells(), for a cell that SeisSol has put in front of the
  /// absorbing boundary of the mesh
  OptionalSize extruded;
};

/// Where a cell comes from that SeisSol has put in front of the absorbing boundary of the mesh (see
/// geometry::extrude()).
struct ExtrudedCell {
  /// for every vertex of the cell, the place on the former boundary that it was drawn out from; the
  /// model is asked there, as it may not reach any farther
  std::array<CoordinateT, Cell::NumVertices> origins{};
  /// how deep in the layer the vertices lie: from 0 at the former boundary to 1 at the new one
  std::array<double, Cell::NumVertices> depths{};
  /// the tag of the face on the former boundary that the cell stands on
  std::uint32_t tag{};
};

/// A vertex of the cells on this rank.
struct Vertex {
  CoordinateT coords{};
};

/// A face that a cell of this rank shares with a cell of another rank.
struct MPINeighborElement {
  /** Local number of the local element */
  size_t localElement{};
  /** Position of the face in MPINeighbor::elements, the same on both ranks */
  size_t neighborElement{};
  /** Side of the local element */
  int8_t localSide{};
  /** Side of the neighbor element */
  int8_t neighborSide{};
};

/// A face of a fault with at least one of its two cells on this rank. The id and the side of the
/// neighbor are those of the cell on the minus side, the others those of the cell on the plus side;
/// which is which follows from the reference point (see MeshReader::extractFaultInformation()).
struct Fault {
  size_t globalId{};
  size_t neighborGlobalId{};

  /** Unit normal of the fault face, from the plus to the minus side */
  CoordinateT normal{};

  /** Unit tangents of the fault face, orthogonal to each other */
  CoordinateT tangent1{};
  CoordinateT tangent2{};

  /** The local ids of the cells; empty for a cell on another rank */
  OptionalSize element;
  OptionalSize neighborElement;

  /** The tag of the face in the mesh file */
  int tag{};
  int8_t neighborSide{};
  /** The side of the element */
  int8_t side{};
};

/// The faces that the cells of this rank share with those of another one, in the same order on both
/// ranks.
struct MPINeighbor {
  /** Local ID of the MPI neighbor */
  size_t localID{};

  std::vector<MPINeighborElement> elements;
};

} // namespace seissol

#endif // SEISSOL_SRC_CORE_GEOMETRY_MESHDEFINITION_H_
