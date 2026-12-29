// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_

#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/FaultOrientation.h"
#include "MeshDefinition.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <map>
#include <optional>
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

/// What this rank knows of a cell of another rank with which it shares a face: where the cell is,
/// its mesh group, its ids on its own rank and in the whole mesh, its time cluster and time step.
struct GhostElementMetadata {
  std::array<std::array<double, Cell::Dim>, Cell::NumVertices> vertices{};
  /// where the model is asked for the cell (see MeshReader::modelVertices())
  std::array<std::array<double, Cell::Dim>, Cell::NumVertices> modelVertices{};
  int group{};
  size_t localId{};
  size_t globalId{};
  std::size_t clusterId{};
  double timestep{};
  /** Element::variant, Element::materialVaries, Element::weightAdjusted and Element::lowerOrder of
   * the ghost cell */
  int variant{};
  int materialVaries{};
  int weightAdjusted{};
  int lowerOrder{};
};

/// A cell of the rank `rank` that shares faces with this rank, once for all of these faces: the
/// positions of its entries, one per face, in the metadata of that rank (see
/// MeshReader::getGhostlayerMetadata()).
struct LinearGhostCell {
  std::vector<std::size_t> inRankIndices;
  int rank{};
};

/**
 * The part of the mesh on this rank: its cells and vertices, the faces it shares with other ranks
 * and what it knows of the cells behind them, and the faces of the faults.
 *
 * Whoever reads the mesh calls, once the cells are there: setTimesteps() (unless
 * inlineTimestepCompute()), exchangeGhostlayerMetadata(), linearizeGhostlayer(),
 * extractFaultInformation() or disableDR(), and verifyMeshOrientation(), in this order.
 */
class MeshReader {
  protected:
  std::vector<Element> elements_;

  std::vector<Vertex> vertices_;

  /** The cells that SeisSol has put in front of the absorbing boundary (see Element::extruded) */
  std::vector<ExtrudedCell> extrudedCells_;

  /** The faces shared with each other rank */
  std::map<int, MPINeighbor> mpiNeighbors_;

  /** The fault faces among them */
  std::map<int, std::vector<MPINeighborElement>> mpiFaultNeighbors_;

  /** Fault information */
  std::vector<Fault> fault_;

  /** The cells of each other rank behind the shared faces, in the order of the faces */
  std::unordered_map<int, std::vector<GhostElementMetadata>> ghostlayerMetadata_;

  /** Indixes for the MPI neighbors and ghostlayer metadata list, to provide a linear indexing. */
  std::vector<LinearGhostCell> linearGhostlayer_;

  /** Inverse to the linear ghostlayer array. */
  std::map<std::pair<int, std::size_t>, std::size_t> toLinearGhostlayer_;

  /** Has a plus fault side */
  bool hasPlusFault_{false};

  /** The order of the geometry of the cells; one where every cell is straight-sided */
  std::size_t geometryOrder_{1};

  /** The nodes of every local cell on the lattice of geometryOrder_, cell after cell; empty for a
   * straight-sided mesh */
  std::vector<CoordinateT> cellNodes_;

  /** The same for the ghost cells, per neighbour rank in the order of ghostlayerMetadata_ */
  std::unordered_map<int, std::vector<CoordinateT>> ghostCellNodes_;

  MeshReader();

  public:
  virtual ~MeshReader();

  const std::vector<Element>& getElements() const;
  const std::vector<Vertex>& getVertices() const;
  const std::vector<ExtrudedCell>& getExtrudedCells() const;
  const std::map<int, MPINeighbor>& getMPINeighbors() const;
  const std::map<int, std::vector<MPINeighborElement>>& getMPIFaultNeighbors() const;
  const std::unordered_map<int, std::vector<GhostElementMetadata>>& getGhostlayerMetadata() const;
  const std::vector<Fault>& getFault() const;
  bool hasFault() const;
  bool hasPlusFault() const;

  const std::vector<LinearGhostCell>& linearGhostlayer() const;
  /// The position in linearGhostlayer() of the cell behind a face to another rank, by that rank and
  /// the index of the face (see Element::mpiIndices).
  const std::map<std::pair<int, std::size_t>, std::size_t>& toLinearGhostlayer() const;

  /**
   * The order of the geometry of the cells: one where every cell is straight-sided, the order of
   * the map through their nodes where the mesh carries curved cells (see setCurvedGeometry).
   */
  [[nodiscard]] std::size_t geometryOrder() const;

  /**
   * The nodes of a local cell on the lattice of geometryOrder() (see
   * IsoparametricTransform::latticeNodes), in space coordinates and in the vertex order of the
   * cell as this reader stores it; for a straight-sided mesh, its vertices.
   */
  [[nodiscard]] std::vector<CoordinateT> cellNodes(std::size_t id) const;

  /**
   * The same for the ghost cell `index` of the neighbour rank `rank`, in the order of
   * getGhostlayerMetadata(); exchanged with it by exchangeGhostlayerMetadata().
   */
  [[nodiscard]] std::vector<CoordinateT> ghostCellNodes(int rank, std::size_t index) const;

  /**
   * Makes the local cells curved. `nodes` holds the nodes of every local cell on the lattice of
   * `order`, cell after cell, each in the vertex order of the cell as this reader stores it --
   * which is not necessarily the order of the mesh file, since a reader may renumber the vertices
   * of a cell. The vertices among the nodes have to be the cell's vertices, and the map through
   * the nodes must not turn the cell inside out anywhere; both are checked. To be called before
   * exchangeGhostlayerMetadata(), which hands the nodes on to the neighbours.
   */
  void setCurvedGeometry(std::size_t order, const std::vector<CoordinateT>& nodes);

  /// The vertices of a cell as the model sees them: where they are, but for a cell that SeisSol has
  /// put in front of the absorbing boundary, on that boundary (see ExtrudedCell::origins).
  std::array<CoordinateT, Cell::NumVertices> modelVertices(const Element& element) const;

  /// The layer in front of the absorbing boundary that `element` is a cell of, as `layers`
  /// describes it; none for a cell of the mesh itself.
  std::optional<initializer::parameters::AbsorbingLayer>
      layerOf(const Element& element,
              const initializer::parameters::AbsorbingLayerParameters& layers) const;

  virtual bool inlineTimestepCompute() const { return false; }
  virtual bool inlineClusterCompute() const { return false; }

  /** The variants of the cells (Element::variant), in the order of getElements(). */
  void setVariants(const std::vector<std::uint8_t>& variants);

  /** Whether each cell is weight-adjusted (Element::weightAdjusted), in the same order. */
  void setWeightAdjusted(const std::vector<std::uint8_t>& weightAdjusted);

  /// Sets the time steps of the cells, and which of them are weight-adjusted and which curved (none
  /// where `weightAdjusted` or `curved` is empty), for a reader that does not compute them while
  /// reading (see inlineTimestepCompute()); the cells all go into cluster 0 then (global time
  /// stepping).
  void setTimesteps(const std::vector<double>& cellTimesteps,
                    const std::vector<std::uint8_t>& weightAdjusted,
                    const std::vector<std::uint8_t>& curved = {},
                    const std::vector<std::uint8_t>& variants = {});

  /**
   * Reconstruct the fault information from the boundary conditions
   */
  void extractFaultInformation(const CoordinateT& refPoint,
                               seissol::initializer::parameters::RefPointMethod refPointMethod);

  /// Exchanges the metadata of the cells at the shared faces between the ranks. Collective.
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

  /// Checks that the cells of this rank are oriented as the scheme needs them (see
  /// canonicalVertexOrder()); a cell that is not ends the run with an error.
  void verifyMeshOrientation();
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_MESHREADER_H_
