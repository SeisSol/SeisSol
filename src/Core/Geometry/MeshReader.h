// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_

#include "Core/Geometry/FaultOrientation.h"
#include "MeshDefinition.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <map>
#include <unordered_map>
#include <vector>

namespace seissol::geometry {

constexpr bool isCopy(const Element& element, int rank) {
  for (int i = 0; i < 4; ++i) {
    if (element.neighborRanks[i] != rank) {
      return true;
    }
  }
  return false;
}

struct GhostElementMetadata {
  std::array<std::array<double, Cell::Dim>, Cell::NumVertices> vertices{};
  int group{};
  size_t localId{};
  size_t globalId{};
  std::size_t clusterId{};
  double timestep{};
};

struct LinearGhostCell {
  std::vector<std::size_t> inRankIndices;
  int rank{};
};

class MeshReader {
  protected:
  std::vector<Element> elements_;

  std::vector<Vertex> vertices_;

  /** Number of MPI neighbors */
  std::map<int, MPINeighbor> mpiNeighbors_;

  /** Number of MPI fault neighbors */
  std::map<int, std::vector<MPINeighborElement>> mpiFaultNeighbors_;

  /** Fault information */
  std::vector<Fault> fault_;

  /** Vertices of MPI Neighbors*/
  std::unordered_map<int, std::vector<GhostElementMetadata>> ghostlayerMetadata_;

  /** Indixes for the MPI neighbors and ghostlayer metadata list, to provide a linear indexing. */
  std::vector<LinearGhostCell> linearGhostlayer_;

  /** Inverse to the linear ghostlayer array. */
  std::map<std::pair<int, std::size_t>, std::size_t> toLinearGhostlayer_;

  /** Has a plus fault side */
  bool hasPlusFault_{false};

  MeshReader();

  public:
  virtual ~MeshReader();

  const std::vector<Element>& getElements() const;
  const std::vector<Vertex>& getVertices() const;
  const std::map<int, MPINeighbor>& getMPINeighbors() const;
  const std::map<int, std::vector<MPINeighborElement>>& getMPIFaultNeighbors() const;
  const std::unordered_map<int, std::vector<GhostElementMetadata>>& getGhostlayerMetadata() const;
  const std::vector<Fault>& getFault() const;
  bool hasFault() const;
  bool hasPlusFault() const;

  const std::vector<LinearGhostCell>& linearGhostlayer() const;
  const std::map<std::pair<int, std::size_t>, std::size_t>& toLinearGhostlayer() const;

  virtual bool inlineTimestepCompute() const { return false; }
  virtual bool inlineClusterCompute() const { return false; }

  void displaceMesh(const Eigen::Vector3d& displacement);

  /// Sets the time steps of the cells, for a reader that does not compute them while reading (see
  /// inlineTimestepCompute()); the cells all go into cluster 0 then (global time stepping).
  /// Sets the time steps of the cells, and which of them are weight-adjusted (none where
  /// `weightAdjusted` is empty), for a reader that does not cluster its cells while it reads them.
  void setTimesteps(const std::vector<double>& cellTimesteps,
                    const std::vector<std::uint8_t>& weightAdjusted);

  // scalingMatrix is stored column-major, i.e.
  // scalingMatrix_ij = scalingMatrix[j][i]
  void scaleMesh(const Eigen::Matrix3d& scalingMatrix);

  /**
   * Reconstruct the fault information from the boundary conditions
   */
  void extractFaultInformation(const CoordinateT& refPoint,
                               seissol::initializer::parameters::RefPointMethod refPointMethod);

  void exchangeGhostlayerMetadata();

  /**
   * Disable the DR by converting all DR faces (BC = 3) to regular faces (BC = 0).
   */
  void disableDR();

  /**
    Create a linearized ghost layer view.
    Currently, the ghost layer arrays copy each cell per rank-boundary face.
    Meaning that a cell may appear multiple times remotely.

    The linearization removes that, and also removes the map, so that the data
    is easier to deal with.
    */
  void linearizeGhostlayer();

  // verify the mesh, e.g. the tetrahedron orientation etc.
  void verifyMeshOrientation();
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_
