// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_

#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PartitionRefinement.h"
#include "Core/Parallel/MPI.h"
#include "MeshReader.h"

#include <Eigen/Dense>
#include <PUML/DataHandle.h>
#include <PUML/PUML.h>
#include <PUML/RaggedBuffer.h>
#include <PUML/Topology.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <hdf5.h>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace seissol::geometry {
constexpr PUML::TopoType PumlTopology = PUML::TETRAHEDRON;
using PumlMesh = PUML::PUML<PumlTopology>;

/// PUML face p of a cell is opposite the vertex PumlFaceMissingVertex[p] of the cell (see
/// PUML::Numbering<TETRAHEDRON>).
inline constexpr std::array<std::size_t, Cell::NumFaces> PumlFaceMissingVertex{3, 2, 0, 1};

/// the names the cell data of a mesh read by PUMLReader is filed under
namespace pumldata {
constexpr const char* Group = "group";
constexpr const char* Boundary = "boundary";
constexpr const char* CellIdsAsInFile = "cellIdsAsInFile";
constexpr const char* ClusterIds = "clusterIds";
constexpr const char* Timesteps = "timesteps";
constexpr const char* WeightAdjusted = "weightAdjusted";
constexpr const char* Curved = "curved";
constexpr const char* Variants = "variants";
constexpr const char* VertexOrders = "vertexOrders";
/// the cells by the vertices of the topology, where the file gives a topology of its own
constexpr const char* Topology = "topology";
/// the order of every cell and its nodes but the vertices, where the file gives them
constexpr const char* Order = "order";
constexpr const char* HighOrderNodes = "highOrderNodes";
/// where the cells come from that SeisSol has added to the mesh (see PumlCellArrays::extruded)
constexpr const char* Extruded = "extruded";
} // namespace pumldata

/// the number of values of a cell in PumlCellArrays::extruded
inline constexpr std::size_t ExtrudedCellValues = Cell::NumVertices * (Cell::Dim + 1) + 1;

/// The order of every cell and its nodes but the vertices, where the file gives them; neither
/// handle is valid where it gives none.
struct HighOrderArrays {
  PUML::DataHandle<std::uint8_t> order;
  PUML::RaggedHandle<double> nodes;
};

/**
 * The arrays PUMLReader reads with the cells of a mesh, by the handles PUML hands out for them: a
 * handle knows the type of the values it names, and it reads the mesh it is of only.
 */
struct PumlCellArrays {
  PUML::DataHandle<int> group;
  /// the boundary condition tags of the faces, in `boundaryFormat` (see BoundaryTagsView)
  PUML::DataHandle<std::uint64_t> boundary;
  seissol::initializer::parameters::BoundaryFormat boundaryFormat{
      seissol::initializer::parameters::BoundaryFormat::I32};
  PUML::DataHandle<std::size_t> cellIdsAsInFile;
  /// the nodes of the cells of a higher order, which travel with them where the build has curved
  /// cells (see PUMLReader::acceptHighOrderGeometry); of the mesh of the geometry only
  HighOrderArrays highOrder;
  /// For a mesh with a layer in front of its absorbing boundary (see extrude()), and else not
  /// valid: for every vertex of a cell of the layer the place on the former boundary that it comes
  /// from, and how deep in the layer it lies; and then the tag of the face that the cell stands on
  /// (see ExtrudedCell). The other cells have no values.
  PUML::RaggedHandle<double> extruded;

  /// The handles of the same arrays in `clone`, a clone of the mesh these are of; without those
  /// that a clone does not have: the nodes of a higher order, and where the cells of a layer come
  /// from. The clone, a topology, needs neither.
  [[nodiscard]] auto rebasedTo(const PumlMesh& clone) const -> PumlCellArrays;
};

/**
 * The boundary condition tag of the face @p face of a cell, the face counted as PUML counts them,
 * where the values of the cell in the format @p format start at @p values : one value that packs
 * the tags of the four faces, eight bits each in I32 and 16 in I64, or one value per face in I32x4.
 * The values are 64-bit integers with the bits of the file (see PUMLReader::read).
 */
inline auto boundaryTag(const std::uint64_t* values,
                        std::size_t face,
                        seissol::initializer::parameters::BoundaryFormat format) -> std::uint32_t {
  using seissol::initializer::parameters::BoundaryFormat;
  if (format == BoundaryFormat::I32) {
    return static_cast<std::uint32_t>((values[0] >> (8 * face)) & 0xff);
  }
  if (format == BoundaryFormat::I64) {
    return static_cast<std::uint32_t>((values[0] >> (16 * face)) & 0xffff);
  }
  // I32x4, since PUMLReader::read takes no other format
  return static_cast<std::uint32_t>(values[face]);
}

/// Makes `tag` the boundary condition tag of a face, where boundaryTag() reads it.
inline void setBoundaryTag(std::uint64_t* values,
                           std::size_t face,
                           seissol::initializer::parameters::BoundaryFormat format,
                           std::uint32_t tag) {
  using seissol::initializer::parameters::BoundaryFormat;
  if (format == BoundaryFormat::I32x4) {
    values[face] = tag;
    return;
  }
  const std::uint64_t bits = format == BoundaryFormat::I32 ? 8 : 16;
  const auto mask = (std::uint64_t{1} << bits) - 1;
  values[0] = (values[0] & ~(mask << (bits * face))) | ((tag & mask) << (bits * face));
}

/**
 * The boundary condition tags of the faces of the cells, as a mesh file gives them: one value per
 * cell that packs the tags of its four faces, eight bits each in I32 and 16 in I64, or one value
 * per face in I32x4. Every value is read as a 64-bit integer whose bits are those of the file, so
 * that a tag reads the same whatever integer type the file has (see PUMLReader::read).
 */
struct BoundaryTagsView {
  PUML::DataView<const std::uint64_t> values;
  seissol::initializer::parameters::BoundaryFormat format{
      seissol::initializer::parameters::BoundaryFormat::I32};

  /// the tag of a face of a local cell, the face counted as PUML counts them
  [[nodiscard]] auto tag(std::size_t cell, std::size_t face) const -> std::uint32_t {
    using seissol::initializer::parameters::BoundaryFormat;
    const auto first = format == BoundaryFormat::I32x4 ? cell * Cell::NumFaces : cell;
    return boundaryTag(&values[first], face, format);
  }
};

/// the boundary condition tags of the faces of the cells of a mesh, which PUMLReader read as
/// `arrays`
inline auto boundaryTagsOf(const PumlMesh& mesh, const PumlCellArrays& arrays) -> BoundaryTagsView {
  return BoundaryTagsView{.values = mesh.data(arrays.boundary), .format = arrays.boundaryFormat};
}

/// The local vertex order of a cell: entry k is the slot, in the vertex list of the cell as the
/// mesh file gives it, of the vertex that SeisSol uses as local vertex k.
using VertexOrder = std::array<std::uint8_t, Cell::NumVertices>;

/**
 * The canonical local vertex order of a cell with the global topological vertex ids @p topoVertices
 * and the vertex coordinates @p coords , both in the vertex order of the file: the vertices sorted
 * by their ids, and oriented negatively, as MeshReader::verifyMeshOrientation requires.
 */
VertexOrder canonicalVertexOrder(const std::array<PUML::GlobalId, Cell::NumVertices>& topoVertices,
                                 const std::array<const double*, Cell::NumVertices>& coords);

/// PUML face index -> SeisSol face index for the canonical vertex order @p order .
std::array<std::uint8_t, Cell::NumFaces> canonicalFaceMap(const VertexOrder& order);

/// Where a cell of the layer in front of the absorbing boundary comes from, whose values in
/// PumlCellArrays::extruded start at `values`, with its vertices in the order `order`.
ExtrudedCell extrudedCellOf(const double* values, const VertexOrder& order);

/**
 * The string attribute @p name of the HDF5 object @p object , if it has one. Needs no MPI, unlike
 * the rest of the reader.
 */
std::optional<std::string> stringAttributeOf(hid_t object, const char* name);

/**
 * The boundary format of the open mesh file @p file : the one its attribute boundary-format names,
 * or else the one the rank of /boundary implies (I32 for one dimension, I32x4 for two). Needs no
 * MPI.
 */
auto boundaryFormatOf(hid_t file) -> seissol::initializer::parameters::BoundaryFormat;

/**
 * The topology format of the open mesh file @p file : the one its attribute topology-format names,
 * or else the one that /identify or /topology implies, if the file has one of them. Needs no MPI.
 */
auto topologyFormatOf(hid_t file) -> seissol::initializer::parameters::TopologyFormat;

/**
 * The canonical local vertex order of every local cell of the two meshes, which have to
 * correspond cell by cell and slot by slot (as they do from reading until getMesh(),
 * partitioning included). It needs no communication: the sort key is the global vertex id from
 * the file.
 */
std::vector<VertexOrder> canonicalVertexOrders(const PumlMesh& meshTopology,
                                               const PumlMesh& meshGeometry);

/// What the nodes of a higher order a mesh file gives for its cells say about them, over all ranks.
struct HighOrderGeometrySummary {
  /// the cells of an order above one
  std::uint64_t highOrderCells{0};
  /// those of them whose nodes are not where the straight-sided cell through its vertices has them
  std::uint64_t curvedCells{0};
  /// the highest order of a cell
  std::uint64_t order{1};
  /// how far the nodes of a cell are off the straight-sided one at most, relative to its longest
  /// edge
  double curvature{0};
};

/**
 * Sums up the nodes of a higher order of the cells of a mesh, which
 * PUMLReader::readHighOrderGeometry read as `arrays`, on all ranks; all zero where the file gives
 * none. A cell counts as curved where a node is off by more than PUMLReader::StraightTolerance of
 * its longest edge. Collective, and the mesh has to be generated.
 */
auto summarizeHighOrderGeometry(const PumlMesh& meshGeometry, const HighOrderArrays& arrays)
    -> HighOrderGeometrySummary;

/**
 * The order of the geometry of the cells of `meshGeometry` over all ranks, collectively: the
 * highest order of a cell where the build has curved cells (BuildCurvilinear) and the file gives
 * nodes of a higher order (`arrays`), and one otherwise.
 */
auto geometryOrderOf(const PumlMesh& meshGeometry, const HighOrderArrays& arrays) -> std::size_t;

/**
 * The maps of the cells of `meshGeometry`, with their vertices in the orders `vertexOrders` (see
 * initializer::CellToVertexArray::fromPUML): through their nodes where the build has curved cells
 * and the file gives a cell nodes of a higher order (`arrays`), straight-sided otherwise. The
 * function refers to the mesh and to `vertexOrders`, which therefore have to outlive it.
 */
auto cellTransformsOf(const PumlMesh& meshGeometry,
                      const HighOrderArrays& arrays,
                      const std::vector<VertexOrder>& vertexOrders)
    -> std::function<std::unique_ptr<CellTransform>(std::size_t)>;

/**
 * Reads a PUML mesh from a file, or takes one that is in memory, and distributes it over the ranks.
 * The cells are partitioned with weights that depend on them, hence in two steps: the constructor
 * gives access to the cells as they were read, and only partition() makes a MeshReader of it.
 */
class PUMLReader : public seissol::geometry::MeshReader {
  public:
  /// a cell whose nodes are this close to the straight-sided one, relative to its longest edge, is
  /// the straight-sided one for the scheme
  static constexpr double StraightTolerance = 1e-8;

  /**
   * What the partitioning of the cells takes (see partition()): the weights of the cells, as the
   * partitioner wants them (a block of `weightsPerVertex` per cell), the imbalance it may leave
   * (e.g. 0.05), and what goes along with every cell: its time cluster, its time step, and
   * whether it is weight-adjusted (one byte per cell). Whatever else has a say in where the cells
   * go is the `refinement`.
   */
  struct Partitioning {
    const std::uint64_t* vertexWeights{nullptr};
    int weightsPerVertex{1};
    double imbalance{0};
    const std::size_t* clusterIds{nullptr};
    const double* timesteps{nullptr};
    const std::uint8_t* weightAdjusted{nullptr};
    const std::uint8_t* curved{nullptr};
    /// what each cell needs of the variants of its configuration (GlobalTimestep::variants)
    const std::uint8_t* variants{nullptr};
    PartitionRefinement* refinement{nullptr};
  };

  /**
   * Reads the mesh of `meshFile`: the cells of its geometry, and of its topology if that is not the
   * geometry, with the arrays of the cells and their canonical vertex orders. The composition
   * clusters and weighs the cells from what it has read (see topologyMesh() etc.), and partitions
   * them with partition(); only then is the reader a mesh reader. The positions of the file go
   * through `transform` at once, so that all of that sees them where the run has them; and the mesh
   * gets the layers of cells in front of its absorbing boundary that `layers` describes, if there
   * is to be one. The face map has to live until partition(). Collective.
   */
  PUMLReader(const std::string& meshFile,
             const seissol::FaceMap& faceMap,
             seissol::initializer::parameters::BoundaryFormat boundaryFormat =
                 seissol::initializer::parameters::BoundaryFormat::I32,
             seissol::initializer::parameters::TopologyFormat topologyFormat =
                 seissol::initializer::parameters::TopologyFormat::Geometric,
             const seissol::initializer::parameters::MeshTransform& transform = {},
             const seissol::initializer::parameters::AbsorbingLayerParameters& layers = {});

  /**
   * Takes the mesh `meshGeometry`, which comes from no file: its cells and vertices are given as
   * PUML takes them (see PUML::PUML::setTotalSize(), setConnectivity() and setGeometry()), with the
   * arrays `cellArrays` of its cells, but it is not generated yet. A mesh whose topology is not its
   * geometry, e.g. a periodic one, names the cell array of `meshGeometry` with the vertices of the
   * topology of every cell in `topology` (as /topology of a mesh file does, see
   * TopologyFormat::IdentifyFace). Otherwise as the reader of a mesh file, `transform` and
   * `layers` included. Collective.
   */
  PUMLReader(PumlMesh meshGeometry,
             const PumlCellArrays& cellArrays,
             const seissol::FaceMap& faceMap,
             const std::optional<PUML::DataHandle<PUML::GlobalId>>& topology = std::nullopt,
             const seissol::initializer::parameters::MeshTransform& transform = {},
             const seissol::initializer::parameters::AbsorbingLayerParameters& layers = {});

  /// the mesh of the topology as read (the geometry, if the file has no topology of its own), and
  /// the arrays of its cells; until partition()
  [[nodiscard]] const PumlMesh& topologyMesh() const {
    return separateTopology_ ? meshTopologyExtra_ : meshGeometry_;
  }
  [[nodiscard]] const PumlCellArrays& topologyArrays() const {
    return separateTopology_ ? topologyArrays_ : cellArrays_;
  }
  /// the mesh of the geometry as read, and the arrays of its cells; until partition()
  [[nodiscard]] const PumlMesh& geometryMesh() const { return meshGeometry_; }
  [[nodiscard]] const PumlCellArrays& geometryArrays() const { return cellArrays_; }
  /// the canonical vertex order of every cell, the one the simulation uses later; until partition()
  [[nodiscard]] const std::vector<VertexOrder>& vertexOrders() const { return vertexOrders_; }

  /**
   * Partitions the cells across the ranks as `partitioning` says, with the node weight `tpwgt` of
   * this rank and the library `partitioningLib`, distributes them, and sets up the mesh data
   * structures; the meshes of PUML go then. Collective.
   */
  void
      partition(const Partitioning& partitioning, const std::string& partitioningLib, double tpwgt);

  bool inlineTimestepCompute() const override;
  bool inlineClusterCompute() const override;

  /**
   * Reads the cells and the vertices of a mesh file, with the arrays SeisSol keeps for the cells.
   */
  static auto read(PumlMesh& mesh,
                   const std::string& file,
                   seissol::initializer::parameters::BoundaryFormat boundaryFormat)
      -> PumlCellArrays;

  /**
   * Reads the order of every cell and its nodes beyond the vertices, where the file gives them, as
   * a mesh file of PUMGen does for a mesh of gmsh whose cells are of a higher order: the nodes in
   * /geometry_ho, in the order of gmsh, where those of every cell start in /geometry_ho_offsets,
   * and the order of every cell in /order. The cells have to be read already.
   */
  static auto readHighOrderGeometry(PumlMesh& meshGeometry, const std::string& file)
      -> HighOrderArrays;

  /**
   * Takes the nodes of a higher order a mesh file gives its cells. A build with curved cells
   * (CURVILINEAR) keeps them, and they travel with their cells through the partitioning (see
   * getMesh). Another build takes a mesh whose cells with such nodes are all straight-sided, and
   * then forgets the nodes, so that they do not travel; a mesh with a curved cell it refuses.
   * Collective, and the mesh has to be generated.
   */
  static void acceptHighOrderGeometry(PumlMesh& meshGeometry, const HighOrderArrays& arrays);

  private:
  /// The arrays the partitioning carries along with the cells, for getMesh.
  struct PartitionArrays {
    PUML::DataHandle<std::size_t> clusterIds;
    PUML::DataHandle<double> timesteps;
    PUML::DataHandle<std::uint8_t> weightAdjusted;
    PUML::DataHandle<std::uint8_t> curved;
    PUML::DataHandle<std::uint8_t> variants;
    PUML::DataHandle<std::uint8_t> vertexOrders;
  };

  /// Generates the mesh of the geometry from its cells and vertices, and that of the topology, if
  /// it has one of its own: from the cells that `topology` names there.
  void generateFromCells(const std::optional<PUML::DataHandle<PUML::GlobalId>>& topology);

  /// What comes last for either constructor: the layers in front of the absorbing boundary, if
  /// there are to be any, and the vertex orders of all cells.
  void finishReading(const seissol::initializer::parameters::AbsorbingLayerParameters& layers);

  /**
   * Create the partitioning
   */
  static auto partitionMeshes(PumlMesh& meshTopology,
                              PumlMesh& meshGeometry,
                              const Partitioning& partitioning,
                              const std::vector<VertexOrder>& vertexOrders,
                              double tpwgt,
                              const std::string& partitioningLib) -> PartitionArrays;
  /**
   * Generate the PUML data structure
   */
  static void generatePUML(PumlMesh& meshTopology, PumlMesh& meshGeometry);

  /**
   * Get the mesh
   */
  void getMesh(const PumlMesh& meshTopology,
               const PumlMesh& meshGeometry,
               const PumlCellArrays& cellArrays,
               const PartitionArrays& partitionArrays,
               const FaceMap& faceMap);

  void addMPINeighor(const PumlMesh& meshTopology,
                     int rank,
                     const std::vector<PUML::LocalId>& faces,
                     const std::vector<std::array<std::uint8_t, Cell::NumFaces>>& pumlFaceMaps);

  // what the reading leaves for the partitioning
  PumlMesh meshTopologyExtra_;
  PumlMesh meshGeometry_;
  PumlCellArrays cellArrays_;
  PumlCellArrays topologyArrays_;
  std::vector<VertexOrder> vertexOrders_;
  const FaceMap* faceMap_{nullptr};
  bool separateTopology_{false};
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_
