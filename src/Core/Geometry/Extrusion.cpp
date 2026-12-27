// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Extrusion.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/GmshNodes.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <PUML/DataHandle.h>
#include <PUML/Downward.h>
#include <PUML/Exchange.h>
#include <PUML/Neighbor.h>
#include <PUML/PUML.h>
#include <PUML/Types.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::geometry {

namespace {

using initializer::parameters::BoundaryFormat;
using PUML::GlobalId;

/// The number of cells a prism is cut into.
constexpr std::size_t PrismCells = 3;

/**
 * The cells of a prism, by its corners: 0 to 2 are the vertices of the face it stands on, in the
 * order of their topological ids, and 3 to 5 the ones above them. The diagonal of a side then goes
 * from the vertex of the smaller id at the lower end to the one of the larger id at the upper end,
 * whichever of the two prisms at the side one looks at: they cut it alike.
 */
constexpr std::array<std::array<std::size_t, Cell::NumVertices>, PrismCells> PrismCuts{
    {{0, 1, 2, 5}, {0, 1, 4, 5}, {0, 3, 4, 5}}};

/// The edges of a face, by their vertices.
constexpr std::array<std::array<std::size_t, 2>, Face::NumVertices> FaceEdges{
    {{0, 1}, {1, 2}, {0, 2}}};

/// What a face of a cell of a prism lies on: a side of the prism, by the edge below it (see
/// FaceEdges), one of its ends, or a cut through it.
enum class PrismFace : std::uint8_t { Side0, Side1, Side2, Lower, Upper, Cut };

/// The faces of the cells in PrismCuts, each by the vertex of the cell it is opposite of.
constexpr std::array<std::array<PrismFace, Cell::NumVertices>, PrismCells> PrismFaces{{
    {PrismFace::Side1, PrismFace::Side2, PrismFace::Cut, PrismFace::Lower},
    {PrismFace::Side1, PrismFace::Cut, PrismFace::Cut, PrismFace::Side0},
    {PrismFace::Upper, PrismFace::Cut, PrismFace::Side2, PrismFace::Side0},
}};

Eigen::Vector3d vectorOf(const CoordinateT& xyz) { return {xyz[0], xyz[1], xyz[2]}; }

CoordinateT coordinatesOf(const Eigen::Vector3d& xyz) { return {xyz(0), xyz(1), xyz(2)}; }

/// Hands the blocks of `sent` to their ranks as `exchange` says. Collective.
template <typename T>
std::vector<T> transfer(const PUML::internal::Exchange& exchange, const std::vector<T>& sent) {
  static_assert(std::is_trivially_copyable_v<T>);
  MPI_Datatype type = MPI_DATATYPE_NULL;
  MPI_Type_contiguous(static_cast<int>(sizeof(T)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  std::vector<T> received(exchange.recvTotal());
  exchange.alltoallv(sent.data(), received.data(), type, Mpi::mpi.comm());
  MPI_Type_free(&type);
  return received;
}

/// Items that each go to the rank which looks after them, and which may answer them.
template <typename T>
class Post {
  public:
  /// Sends every item to the rank `rankOf(item)`. Collective.
  template <typename F>
  Post(const std::vector<T>& items, const F& rankOf) : places_(items.size()) {
    std::vector<int> ranks(items.size());
    std::vector<PUML::Size> counts(Mpi::mpi.size());
    for (std::size_t i = 0; i < items.size(); ++i) {
      ranks[i] = rankOf(items[i]);
      ++counts[ranks[i]];
    }
    exchange_ = PUML::internal::Exchange::ofSendCounts(std::move(counts), Mpi::mpi.comm());

    std::vector<PUML::Size> next(Mpi::mpi.size());
    for (int rank = 0; rank < Mpi::mpi.size(); ++rank) {
      next[rank] = exchange_.sendOffset(rank);
    }
    std::vector<T> sent(items.size());
    for (std::size_t i = 0; i < items.size(); ++i) {
      places_[i] = next[ranks[i]]++;
      sent[places_[i]] = items[i];
    }
    received_ = transfer(exchange_, sent);
  }

  /// the items for this rank
  [[nodiscard]] const std::vector<T>& received() const { return received_; }

  /// Sends the answer `given[i]` to where the item i of received() came from, and returns the
  /// answers to the items sent, in their order. Collective.
  template <typename R>
  [[nodiscard]] std::vector<R> answers(const std::vector<R>& given) const {
    const auto returned = transfer(exchange_.reversed(), given);
    std::vector<R> result(places_.size());
    for (std::size_t i = 0; i < places_.size(); ++i) {
      result[i] = returned[places_[i]];
    }
    return result;
  }

  private:
  /// where the items are in what gets sent
  std::vector<std::size_t> places_;
  PUML::internal::Exchange exchange_;
  std::vector<T> received_;
};

/**
 * Goes through groups of items that have the same key: calls `function` with the places of the
 * items of every group, one group after the other in the order of the keys, where the items of a
 * group are in the order of `rest`. So what a rank makes of its items does not depend on where they
 * came from.
 */
template <typename T, typename KeyT, typename RestT, typename F>
void forEachGroup(const std::vector<T>& items,
                  const KeyT& key,
                  const RestT& rest,
                  const F& function) {
  std::vector<std::size_t> places(items.size());
  std::iota(places.begin(), places.end(), 0);
  std::ranges::sort(places, [&](std::size_t a, std::size_t b) {
    return std::make_tuple(key(items[a]), rest(items[a])) <
           std::make_tuple(key(items[b]), rest(items[b]));
  });
  for (std::size_t begin = 0; begin < places.size();) {
    auto end = begin + 1;
    while (end < places.size() && key(items[places[end]]) == key(items[places[begin]])) {
      ++end;
    }
    function(std::vector<std::size_t>(places.begin() + static_cast<std::ptrdiff_t>(begin),
                                      places.begin() + static_cast<std::ptrdiff_t>(end)));
    begin = end;
  }
}

/// A face on the boundary of the geometry, of a cell of this rank.
struct BoundaryFace {
  std::size_t cell{};
  std::size_t cellId{};
  /// as PUML counts the faces of a cell
  std::size_t face{};
  std::uint32_t tag{};
  /// whether the layer stands on it
  bool extruded{};
  /// the ids of its vertices in the topology, in their order, and in the geometry; and where they
  /// are
  std::array<GlobalId, Face::NumVertices> topology{};
  std::array<GlobalId, Face::NumVertices> geometry{};
  std::array<Eigen::Vector3d, Face::NumVertices> positions;
  /// which vertices of the cell they are
  std::array<std::size_t, Face::NumVertices> slots{};
  /// of length one, outwards
  Eigen::Vector3d normal;
  /// the barycenter of the cell
  Eigen::Vector3d center;
};

/// The faces on the boundary of the geometry, in the order of the cells. A periodic mesh has a
/// boundary there, too.
std::vector<BoundaryFace> boundaryFacesOf(const PumlMesh& geometry,
                                          const PumlMesh& topology,
                                          const PumlCellArrays& arrays,
                                          const FaceMap& faceMap) {
  const auto& cells = geometry.cells();
  const auto& faces = geometry.faces();
  const auto& vertices = geometry.vertices();
  const auto geometryIds = geometry.data(geometry.connectivity());
  const auto topologyIds = topology.data(topology.connectivity());
  const auto tags = boundaryTagsOf(geometry, arrays);
  const auto cellIds = geometry.data(arrays.cellIdsAsInFile);

  std::vector<BoundaryFace> result;
  for (std::size_t i = 0; i < cells.size(); ++i) {
    std::array<PUML::LocalId, Cell::NumFaces> faceIds{};
    PUML::Downward::faces(geometry, cells[i], faceIds.data());
    std::array<PUML::LocalId, Cell::NumFaces> neighbors{};
    PUML::Neighbor::face(geometry, i, neighbors.data());
    std::array<PUML::LocalId, Cell::NumVertices> vertexIds{};
    PUML::Downward::vertices(geometry, cells[i], vertexIds.data());

    for (std::size_t j = 0; j < Cell::NumFaces; ++j) {
      if (neighbors[j] != PUML::InvalidLocalId || faces[faceIds[j]].isShared()) {
        continue;
      }
      BoundaryFace face;
      face.cell = i;
      face.cellId = cellIds[i];
      face.face = j;
      face.tag = tags.tag(i, j);
      face.extruded = faceMap.at(face.tag) == FaceType::Outflow;

      auto& slots = face.slots;
      std::size_t count = 0;
      for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
        if (k != PumlFaceMissingVertex[j]) {
          slots[count++] = k;
        }
      }
      std::ranges::sort(slots, [&](std::size_t a, std::size_t b) {
        return topologyIds.entity(i)[a] < topologyIds.entity(i)[b];
      });

      std::array<Eigen::Vector3d, Cell::NumVertices> corners;
      for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
        const auto* xyz = vertices[vertexIds[k]].coordinate();
        corners[k] = Eigen::Vector3d(xyz[0], xyz[1], xyz[2]);
      }
      face.center = (corners[0] + corners[1] + corners[2] + corners[3]) / Cell::NumVertices;
      for (std::size_t k = 0; k < Face::NumVertices; ++k) {
        face.topology[k] = topologyIds.entity(i)[slots[k]];
        face.geometry[k] = geometryIds.entity(i)[slots[k]];
        face.positions[k] = corners[slots[k]];
      }
      const Eigen::Vector3d ab = face.positions[1] - face.positions[0];
      const Eigen::Vector3d ac = face.positions[2] - face.positions[0];
      face.normal = ab.cross(ac).normalized();
      if (face.normal.dot(face.positions[0] - face.center) < 0) {
        face.normal = -face.normal;
      }
      result.emplace_back(face);
    }
  }
  return result;
}

/// The smallest tag of a face inside of the mesh that `format` has room for.
std::uint32_t tagOfInnerFaces(const FaceMap& faceMap, BoundaryFormat format) {
  const std::uint32_t last = format == BoundaryFormat::I32 ? 0xff : 0xffff;
  for (std::uint32_t tag = 0; tag <= last; ++tag) {
    if (faceMap.at(tag) == FaceType::Regular) {
      return tag;
    }
  }
  logError()
      << "The face map has no tag for the faces inside of the mesh, which the cells in front "
         "of the absorbing boundary need.";
  return 0;
}

/// An edge of a face on the boundary of the geometry.
struct BoundaryEdge {
  GlobalId first{};
  GlobalId second{};
  std::size_t cellId{};
  std::size_t face{};
  std::uint32_t tag{};
  bool extruded{};
};

/**
 * The tags of the sides of the prisms on the extruded faces of `boundary`, by their edges (see
 * FaceEdges): `inner` where the layer goes on, and the tag of the other face at the edge where that
 * is a boundary of another kind.
 */
std::vector<std::array<std::uint32_t, Face::NumVertices>>
    tagsOfSides(const std::vector<BoundaryFace>& boundary,
                std::uint32_t inner,
                const PUML::Distributor& vertices) {
  std::vector<BoundaryEdge> edges;
  edges.reserve(boundary.size() * FaceEdges.size());
  for (const auto& face : boundary) {
    for (const auto& edge : FaceEdges) {
      const auto a = face.geometry[edge[0]];
      const auto b = face.geometry[edge[1]];
      edges.push_back({.first = std::min(a, b),
                       .second = std::max(a, b),
                       .cellId = face.cellId,
                       .face = face.face,
                       .tag = face.tag,
                       .extruded = face.extruded});
    }
  }

  const Post<BoundaryEdge> post(
      edges, [&](const BoundaryEdge& edge) { return vertices.rankOfEntity(edge.first); });
  std::vector<std::uint32_t> answers(post.received().size(), inner);
  std::size_t unclear = 0;
  forEachGroup(
      post.received(),
      [](const BoundaryEdge& edge) { return std::make_pair(edge.first, edge.second); },
      [](const BoundaryEdge& edge) { return std::make_pair(edge.cellId, edge.face); },
      [&](const std::vector<std::size_t>& places) {
        const auto extruded = [&](std::size_t place) { return post.received()[place].extruded; };
        if (std::ranges::none_of(places, extruded)) {
          return;
        }
        if (places.size() != 2) {
          ++unclear;
          return;
        }
        for (std::size_t i = 0; i < 2; ++i) {
          if (!extruded(places[1 - i])) {
            answers[places[i]] = post.received()[places[1 - i]].tag;
          }
        }
      });
  if (const auto total = Mpi::mpi.allreduce(unclear, MPI_SUM); total > 0) {
    logError() << "The absorbing boundary cannot get a layer of cells: at" << total
               << "of its edges, other than two faces of the boundary of the mesh meet.";
  }

  const auto tags = post.answers(answers);
  std::vector<std::array<std::uint32_t, Face::NumVertices>> result;
  for (std::size_t i = 0; i < boundary.size(); ++i) {
    if (boundary[i].extruded) {
      auto& sides = result.emplace_back();
      std::copy_n(tags.begin() + static_cast<std::ptrdiff_t>(i * sides.size()),
                  sides.size(),
                  sides.begin());
    }
  }
  return result;
}

/**
 * Stops the run if the prisms on the faces `faces` would have the same vertices in the topology at
 * different places, as they do in a periodic mesh that has two cells along an axis: the two edges
 * along it go between the same two vertices.
 */
void checkEdges(const std::vector<BoundaryFace>& faces, const PUML::Distributor& vertices) {
  using Edge = std::array<GlobalId, 2>;
  std::vector<Edge> edges;
  edges.reserve(faces.size() * FaceEdges.size());
  for (const auto& face : faces) {
    for (const auto& edge : FaceEdges) {
      // in the order of their ids already
      edges.push_back({face.topology[edge[0]], face.topology[edge[1]]});
    }
  }
  const Post<Edge> post(edges, [&](const Edge& edge) { return vertices.rankOfEntity(edge[0]); });
  std::size_t repeated = 0;
  forEachGroup(
      post.received(),
      [](const Edge& edge) { return edge; },
      [](const Edge& /*edge*/) { return 0; },
      [&](const std::vector<std::size_t>& places) { repeated += places.size() > 2 ? 1 : 0; });
  if (const auto total = Mpi::mpi.allreduce(repeated, MPI_SUM); total > 0) {
    logError() << "The absorbing boundary cannot get a layer of cells: between" << total
               << "pairs of its vertices, there is more than one edge. Along a periodic axis, the"
               << "mesh needs three cells at least.";
  }
}

/// The part that a face has in where one of its vertices goes.
struct FaceCorner {
  GlobalId vertex{};
  std::size_t cellId{};
  std::size_t face{};
  CoordinateT normal{};
  double angle{};
};

/// The vertices of the layer above a vertex of the absorbing boundary.
struct Column {
  /// the place of the vertex among those of the absorbing boundary, in the order of their ids
  std::size_t place{};
  /// where it goes for every meter of the layer
  CoordinateT step{};
};

/**
 * Where a vertex goes for every meter of the layer, given the faces around it: such that every face
 * moves by a meter along its normal; as well as possible, if there are more than three different
 * normals, and no farther than that, if there are fewer.
 */
CoordinateT stepOf(const std::vector<FaceCorner>& corners, const std::vector<std::size_t>& around) {
  Eigen::Matrix3d matrix = Eigen::Matrix3d::Zero();
  Eigen::Vector3d rhs = Eigen::Vector3d::Zero();
  for (const auto place : around) {
    const auto normal = vectorOf(corners[place].normal);
    matrix += corners[place].angle * normal * normal.transpose();
    rhs += corners[place].angle * normal;
  }
  // The normals of faces that approximate a smooth surface differ a little. They hardly say then
  // where the vertex should go along the surface: it does not. (Two faces with an angle of 25
  // degrees between them are at the limit.)
  constexpr double Smooth = 0.05;
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(matrix);
  Eigen::Vector3d step = Eigen::Vector3d::Zero();
  for (Eigen::Index i = 0; i < step.size(); ++i) {
    const auto value = solver.eigenvalues()(i);
    if (value > Smooth * solver.eigenvalues()(Cell::Dim - 1)) {
      const Eigen::Vector3d direction = solver.eigenvectors().col(i);
      step += direction * (direction.dot(rhs) / value);
    }
  }
  // what rounding leaves along the other axes, for a boundary that has the direction of one
  constexpr double Rounding = 1e-12;
  for (Eigen::Index i = 0; i < step.size(); ++i) {
    if (std::abs(step(i)) < Rounding * step.norm()) {
      step(i) = 0;
    }
  }
  return coordinatesOf(step);
}

/// The columns above the vertices of the faces `faces`, by their ids in the topology.
std::vector<Column> columnsOf(const std::vector<BoundaryFace>& faces,
                              const PUML::Distributor& vertices) {
  std::vector<FaceCorner> corners;
  corners.reserve(faces.size() * Face::NumVertices);
  for (const auto& face : faces) {
    for (std::size_t k = 0; k < Face::NumVertices; ++k) {
      const Eigen::Vector3d a = face.positions[(k + 1) % Face::NumVertices] - face.positions[k];
      const Eigen::Vector3d b = face.positions[(k + 2) % Face::NumVertices] - face.positions[k];
      corners.push_back({.vertex = face.topology[k],
                         .cellId = face.cellId,
                         .face = face.face,
                         .normal = coordinatesOf(face.normal),
                         .angle = std::atan2(a.cross(b).norm(), a.dot(b))});
    }
  }

  const Post<FaceCorner> post(
      corners, [&](const FaceCorner& corner) { return vertices.rankOfEntity(corner.vertex); });
  std::vector<Column> answers(post.received().size());
  std::size_t count = 0;
  forEachGroup(
      post.received(),
      [](const FaceCorner& corner) { return corner.vertex; },
      [](const FaceCorner& corner) { return std::make_pair(corner.cellId, corner.face); },
      [&](const std::vector<std::size_t>& places) {
        const Column column{.place = count, .step = stepOf(post.received(), places)};
        for (const auto place : places) {
          answers[place] = column;
        }
        ++count;
      });
  // the ranks look after the vertices in the order of their ids
  const auto first = Mpi::mpi.scan(count, MPI_SUM, false);
  for (auto& answer : answers) {
    answer.place += first;
  }
  return post.answers(answers);
}

/// A vertex of the absorbing boundary, and where those above it go.
struct Foot {
  GlobalId vertex{};
  CoordinateT position{};
  CoordinateT step{};
};

/// A vertex of the new mesh.
struct PlacedVertex {
  GlobalId id{};
  CoordinateT position{};
};

CoordinateT above(const CoordinateT& position, const CoordinateT& step, double height) {
  CoordinateT result{};
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    result[d] = position[d] + height * step[d];
  }
  return result;
}

/// The radius of the insphere of a tetrahedron, negative if its vertices are left-handed.
double orientedInsphere(const std::array<CoordinateT, Cell::NumVertices>& vertices) {
  std::array<Eigen::Vector3d, Cell::NumVertices> x;
  std::ranges::transform(vertices, x.begin(), vectorOf);
  double surface = 0;
  for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
    const auto& a = x[k];
    const auto& b = x[(k + 1) % Cell::NumVertices];
    const auto& c = x[(k + 2) % Cell::NumVertices];
    surface += (b - a).cross(c - a).norm() / 2;
  }
  const auto volume = (x[1] - x[0]).cross(x[2] - x[0]).dot(x[3] - x[0]) / 6;
  return surface > 0 ? 3 * volume / surface : 0;
}

/// A node of a cell of the order `order` by its weights: how much of it, in parts of the order,
/// each vertex of the cell has.
std::array<std::size_t, Cell::NumVertices> weightsOf(const LatticePoint& node, std::size_t order) {
  return {order - node[0] - node[1] - node[2], node[0], node[1], node[2]};
}

/**
 * The nodes of a face of a cell with nodes of a higher order, for the cells above it: each of their
 * nodes is above the point of the face that the vertices below them have the same weights at, and
 * as far from it as they are from these vertices, by the same weights. So the layer is as curved as
 * the face is, and two prisms agree at the side between them, below which the faces have an edge in
 * common.
 */
class CurvedFace {
  public:
  /// `nodes`: those of the cell below the face but its vertices, `order` its order (see
  /// HighOrderArrays)
  CurvedFace(const BoundaryFace& face, std::size_t order, const double* nodes)
      : order_(order), lattice_(gmshTetrahedronLattice(order)), nodes_((order + 1) * (order + 1)) {
    double size = 0;
    for (const auto& edge : FaceEdges) {
      size = std::max(size, (face.positions[edge[1]] - face.positions[edge[0]]).norm());
    }
    double offset = 0;
    for (std::size_t i = 0; i < lattice_.size(); ++i) {
      const auto weights = weightsOf(lattice_[i], order);
      std::array<std::size_t, Face::NumVertices> onFace{};
      for (std::size_t k = 0; k < Face::NumVertices; ++k) {
        onFace[k] = weights[face.slots[k]];
      }
      if (onFace[0] + onFace[1] + onFace[2] != order) {
        continue;
      }
      const Eigen::Vector3d straight = (static_cast<double>(onFace[0]) * face.positions[0] +
                                        static_cast<double>(onFace[1]) * face.positions[1] +
                                        static_cast<double>(onFace[2]) * face.positions[2]) /
                                       static_cast<double>(order);
      const auto* node =
          i < Cell::NumVertices ? nullptr : nodes + (i - Cell::NumVertices) * Cell::Dim;
      const Eigen::Vector3d position =
          node == nullptr ? straight : Eigen::Vector3d(node[0], node[1], node[2]);
      nodes_[placeOf(onFace)] = position;
      offset = std::max(offset, (position - straight).norm());
    }
    curved_ = offset > PUMLReader::StraightTolerance * size;
  }

  /// whether the face is curved; else, the cells above it are straight-sided
  [[nodiscard]] bool curved() const { return curved_; }

  /**
   * Writes the nodes of a cell of the layer but its vertices to `nodes`, in the order of
   * HighOrderArrays. Its vertex v is above the vertex `corners[v]` of the face, by `moves[v]`.
   */
  void nodesAbove(const std::array<std::size_t, Cell::NumVertices>& corners,
                  const std::array<Eigen::Vector3d, Cell::NumVertices>& moves,
                  double* nodes) const {
    for (std::size_t i = Cell::NumVertices; i < lattice_.size(); ++i) {
      const auto weights = weightsOf(lattice_[i], order_);
      std::array<std::size_t, Face::NumVertices> onFace{};
      Eigen::Vector3d move = Eigen::Vector3d::Zero();
      for (std::size_t v = 0; v < Cell::NumVertices; ++v) {
        onFace[corners[v]] += weights[v];
        move += static_cast<double>(weights[v]) * moves[v];
      }
      const Eigen::Vector3d position = nodes_[placeOf(onFace)] + move / static_cast<double>(order_);
      std::copy_n(position.data(), Cell::Dim, nodes + (i - Cell::NumVertices) * Cell::Dim);
    }
  }

  private:
  [[nodiscard]] std::size_t
      placeOf(const std::array<std::size_t, Face::NumVertices>& weights) const {
    return weights[0] * (order_ + 1) + weights[1];
  }

  std::size_t order_;
  std::vector<LatticePoint> lattice_;
  /// by the weights of the vertices of the face
  std::vector<Eigen::Vector3d> nodes_;
  bool curved_{false};
};

/// Whether the cell of the order `order` through the given nodes is the image of the reference cell
/// everywhere in it, without folding; one whose vertices are left-handed, if not `positive`.
bool isProper(const std::array<CoordinateT, Cell::NumVertices>& vertices,
              const double* nodes,
              std::size_t order,
              bool positive) {
  std::array<Eigen::Vector3d, Cell::NumVertices> x;
  std::ranges::transform(vertices, x.begin(), vectorOf);
  const IsoparametricTransform transform(
      order, latticeNodesFromGmsh(order, order, x, nodes, {0, 1, 2, 3}));
  // where MeshReader::setCurvedGeometry() looks, too
  return std::ranges::all_of(
      IsoparametricTransform::latticeNodes(2 * order), [&](const Eigen::Vector3d& point) {
        const auto determinant = transform.refToSpaceJacobian(point).determinant();
        return positive ? determinant > 0 : determinant < 0;
      });
}

} // namespace

std::vector<double> extrusionSteps(const initializer::parameters::ExtrusionParameters& parameters,
                                   double width) {
  const auto growth = parameters.growth;
  auto count = parameters.cells;
  if (count == 0) {
    // the number of steps that reach the thickness, if the first one is `width` high; rounded, and
    // not at the whim of the last bit where a simple mesh has it half way between two numbers
    const auto ratio = parameters.thickness / width;
    const auto needed = growth > 1 ? std::log1p(ratio * (growth - 1)) / std::log(growth) : ratio;
    constexpr double Bias = 1e-6;
    count = static_cast<std::size_t>(std::max(1.0, std::floor(needed + 0.5 + Bias)));
  }

  std::vector<double> steps(count);
  double height = 1;
  double end = 0;
  for (auto& step : steps) {
    end += height;
    height *= growth;
    step = end;
  }
  for (auto& step : steps) {
    step /= end;
  }
  return steps;
}

ExtrudedMesh extrude(const PumlMesh& geometry,
                     const PumlMesh& topology,
                     const PumlCellArrays& arrays,
                     const FaceMap& faceMap,
                     const initializer::parameters::ExtrusionParameters& parameters) {
  const auto& oldVertices = geometry.distributor(PUML::DataType::Vertex);
  const auto oldVertexTotal = oldVertices.totalSize();
  const auto oldCellTotal = geometry.distributor(PUML::DataType::Cell).totalSize();
  const auto oldCells = geometry.cells().size();

  const auto boundary = boundaryFacesOf(geometry, topology, arrays, faceMap);
  std::vector<BoundaryFace> faces;
  std::ranges::copy_if(
      boundary, std::back_inserter(faces), [](const auto& face) { return face.extruded; });
  const auto faceTotal = Mpi::mpi.allreduce(faces.size(), MPI_SUM);
  if (faceTotal == 0) {
    logError() << "The mesh is to get a layer of cells in front of its absorbing boundary, but has "
                  "none: no face on its boundary is an outflow one.";
  }

  double width = 0;
  for (const auto& face : faces) {
    for (const auto& edge : FaceEdges) {
      width += (face.positions[edge[1]] - face.positions[edge[0]]).norm();
    }
  }
  width = Mpi::mpi.allreduce(width, MPI_SUM) / static_cast<double>(faceTotal * FaceEdges.size());
  const auto steps = extrusionSteps(parameters, width);
  // the lower end of the first prism is the boundary itself
  const auto heightOf = [&](std::size_t level) {
    return level == 0 ? 0.0 : parameters.thickness * steps[level - 1];
  };

  const auto inner = tagOfInnerFaces(faceMap, arrays.boundaryFormat);
  const auto sides = tagsOfSides(boundary, inner, oldVertices);
  checkEdges(faces, oldVertices);

  // the vertices of the layer, above those of the boundary: once by the ids of the topology, which
  // also say where they go (alike on both sides of a periodic mesh), and once by those of the
  // geometry
  const auto topologyColumns = columnsOf(faces, oldVertices);
  std::vector<Foot> feet(topologyColumns.size());
  for (std::size_t i = 0; i < feet.size(); ++i) {
    const auto& face = faces[i / Face::NumVertices];
    const auto k = i % Face::NumVertices;
    feet[i] = {.vertex = face.geometry[k],
               .position = coordinatesOf(face.positions[k]),
               .step = topologyColumns[i].step};
  }
  std::vector<std::size_t> geometryColumns;
  std::vector<PlacedVertex> placed;
  std::size_t columnTotal = 0;
  {
    const Post<Foot> post(feet,
                          [&](const Foot& foot) { return oldVertices.rankOfEntity(foot.vertex); });
    std::vector<std::size_t> answers(post.received().size());
    std::vector<Foot> columns;
    forEachGroup(
        post.received(),
        [](const Foot& foot) { return foot.vertex; },
        [](const Foot& /*foot*/) { return 0; },
        [&](const std::vector<std::size_t>& places) {
          for (const auto place : places) {
            answers[place] = columns.size();
          }
          columns.push_back(post.received()[places.front()]);
        });
    const auto first = Mpi::mpi.scan(columns.size(), MPI_SUM, false);
    columnTotal = Mpi::mpi.allreduce(columns.size(), MPI_SUM);
    for (auto& answer : answers) {
      answer += first;
    }
    geometryColumns = post.answers(answers);

    placed.reserve(columns.size() * steps.size());
    for (std::size_t i = 0; i < columns.size(); ++i) {
      for (std::size_t level = 1; level <= steps.size(); ++level) {
        placed.push_back(
            {.id = oldVertexTotal + (first + i) * steps.size() + level - 1,
             .position = above(columns[i].position, columns[i].step, heightOf(level))});
      }
    }
  }
  // the id of a vertex of the layer in the topology or in the geometry, above the vertex `id` of
  // the boundary, whose place there is `place`
  const auto vertexAbove = [&](GlobalId id, std::size_t place, std::size_t level) -> GlobalId {
    return level == 0 ? id : oldVertexTotal + place * steps.size() + level - 1;
  };

  const auto cellsPerFace = PrismCells * steps.size();
  const auto newCells = faces.size() * cellsPerFace;
  const bool separateTopology = &topology != &geometry;

  ExtrudedMesh result;
  auto& mesh = result.mesh;
  mesh.setComm(Mpi::mpi.comm());
  mesh.setSize(PUML::DataType::Cell, oldCells + newCells);
  mesh.setTotalSize(PUML::DataType::Vertex, oldVertexTotal + columnTotal * steps.size());

  // the vertices, old and new, where the new mesh has them
  {
    const auto old = geometry.data(geometry.geometry());
    const auto firstOld = oldVertices.offsetAndSize(Mpi::mpi.rank()).first;
    placed.reserve(placed.size() + old.entities());
    for (std::size_t i = 0; i < old.entities(); ++i) {
      const auto* xyz = old.entity(i);
      placed.push_back({.id = firstOld + i, .position = {xyz[0], xyz[1], xyz[2]}});
    }
    const auto& newVertices = mesh.distributor(PUML::DataType::Vertex);
    const auto firstNew = newVertices.offsetAndSize(Mpi::mpi.rank()).first;
    const Post<PlacedVertex> post(
        placed, [&](const PlacedVertex& vertex) { return newVertices.rankOfEntity(vertex.id); });
    const auto handle = mesh.allocateData<double>("geometry", PUML::DataType::Vertex, {Cell::Dim});
    const auto positions = mesh.data(handle);
    for (const auto& vertex : post.received()) {
      std::ranges::copy(vertex.position, positions.entity(vertex.id - firstNew));
    }
    mesh.setGeometry(handle);
  }

  // the cells, the old ones first
  const auto connectivityHandle =
      mesh.allocateData<GlobalId>("connectivity", PUML::DataType::Cell, {Cell::NumVertices});
  mesh.setConnectivity(connectivityHandle);
  if (separateTopology) {
    result.topology =
        mesh.allocateData<GlobalId>(pumldata::Topology, PUML::DataType::Cell, {Cell::NumVertices});
  }
  auto& newArrays = result.arrays;
  newArrays.boundaryFormat = arrays.boundaryFormat;
  newArrays.group = mesh.allocateData<int>(pumldata::Group, PUML::DataType::Cell, {});
  newArrays.boundary = mesh.allocateData<std::uint64_t>(
      pumldata::Boundary,
      PUML::DataType::Cell,
      arrays.boundaryFormat == BoundaryFormat::I32x4 ? std::vector<std::size_t>{Cell::NumFaces}
                                                     : std::vector<std::size_t>{});
  newArrays.cellIdsAsInFile =
      mesh.allocateData<std::size_t>(pumldata::CellIdsAsInFile, PUML::DataType::Cell, {});
  std::vector<PUML::Size> extrudedCounts(oldCells + newCells, 0);
  std::fill(extrudedCounts.begin() + static_cast<std::ptrdiff_t>(oldCells),
            extrudedCounts.end(),
            ExtrudedCellValues);
  newArrays.extruded = mesh.allocateRaggedData<double>(pumldata::Extruded, extrudedCounts);

  // the nodes of a higher order, where the build has curved cells: the cells above a curved face
  // get as many as the one below it
  std::vector<CurvedFace> curvedFaces;
  // by the faces
  std::vector<OptionalSize> curvedFaceOf(faces.size());
  if (BuildCurvilinear && arrays.highOrder.order.valid()) {
    const auto oldOrders = geometry.data(arrays.highOrder.order);
    const auto oldNodes = geometry.raggedData(arrays.highOrder.nodes);
    std::vector<PUML::Size> nodeCounts(oldCells + newCells, 0);
    for (std::size_t i = 0; i < oldCells; ++i) {
      nodeCounts[i] = oldNodes.count(i);
    }
    newArrays.highOrder.order =
        mesh.allocateData<std::uint8_t>(pumldata::Order, PUML::DataType::Cell, {});
    const auto orders = mesh.data(newArrays.highOrder.order);
    std::copy_n(oldOrders.data(), oldCells, orders.data());
    std::fill_n(orders.data() + oldCells, newCells, std::uint8_t{1});
    for (std::size_t i = 0; i < faces.size(); ++i) {
      const auto cell = faces[i].cell;
      if (oldOrders[cell] <= 1) {
        continue;
      }
      CurvedFace curvedFace(faces[i], oldOrders[cell], oldNodes.begin(cell));
      if (curvedFace.curved()) {
        curvedFaceOf[i] = curvedFaces.size();
        curvedFaces.emplace_back(std::move(curvedFace));
        for (std::size_t j = 0; j < cellsPerFace; ++j) {
          const auto newCell = oldCells + i * cellsPerFace + j;
          orders[newCell] = oldOrders[cell];
          nodeCounts[newCell] = oldNodes.count(cell);
        }
      }
    }
    newArrays.highOrder.nodes =
        mesh.allocateRaggedData<double>(pumldata::HighOrderNodes, nodeCounts);
    const auto nodes = mesh.raggedData(newArrays.highOrder.nodes);
    for (std::size_t i = 0; i < oldCells; ++i) {
      std::copy_n(oldNodes.begin(i), oldNodes.count(i), nodes.begin(i));
    }
  }

  const auto copyOld = [&](const auto& from, const auto& to) {
    std::copy_n(from.data(), oldCells * from.elemCount(), to.data());
  };
  copyOld(geometry.data(geometry.connectivity()), mesh.data(connectivityHandle));
  copyOld(geometry.data(arrays.group), mesh.data(newArrays.group));
  copyOld(geometry.data(arrays.boundary), mesh.data(newArrays.boundary));
  copyOld(geometry.data(arrays.cellIdsAsInFile), mesh.data(newArrays.cellIdsAsInFile));
  if (separateTopology) {
    copyOld(topology.data(topology.connectivity()), mesh.data(result.topology.value()));
  }

  const auto groups = mesh.data(newArrays.group);
  const auto boundaries = mesh.data(newArrays.boundary);
  const auto cellIds = mesh.data(newArrays.cellIdsAsInFile);
  const auto extruded = mesh.raggedData(newArrays.extruded);
  const auto connectivity = mesh.data(connectivityHandle);
  const auto firstFace = Mpi::mpi.scan(faces.size(), MPI_SUM, false);

  std::size_t folded = 0;
  Eigen::Vector3d foldedAt = Eigen::Vector3d::Zero();
  // the radii of the inspheres, which the time steps go with
  double smallest = std::numeric_limits<double>::infinity();
  double smallestBelow = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < faces.size(); ++i) {
    const auto& face = faces[i];
    setBoundaryTag(boundaries.entity(face.cell), face.face, arrays.boundaryFormat, inner);

    const auto* column = &topologyColumns[i * Face::NumVertices];
    const auto* geometryPlace = &geometryColumns[i * Face::NumVertices];
    // whether the vertices of the face go around its normal
    const bool positive = (face.positions[1] - face.positions[0])
                              .cross(face.positions[2] - face.positions[0])
                              .dot(face.normal) > 0;

    // a model that ends where the mesh does has something at the boundary, but not outside of it:
    // rounding must not take the places at which it gets asked there
    constexpr double Inwards = 1e-6;
    std::array<CoordinateT, Face::NumVertices> origins{};
    for (std::size_t k = 0; k < Face::NumVertices; ++k) {
      origins[k] = coordinatesOf(face.positions[k] + Inwards * (face.center - face.positions[k]));
    }

    for (std::size_t j = 0; j < cellsPerFace; ++j) {
      const auto cell = oldCells + i * cellsPerFace + j;
      const auto step = j / PrismCells;
      const auto cut = j % PrismCells;
      groups[cell] = groups[face.cell];
      cellIds[cell] = oldCellTotal + (firstFace + i) * cellsPerFace + j;

      std::array<CoordinateT, Cell::NumVertices> vertices{};
      std::array<std::size_t, Cell::NumVertices> corners{};
      std::array<Eigen::Vector3d, Cell::NumVertices> moves;
      for (std::size_t v = 0; v < Cell::NumVertices; ++v) {
        const auto corner = PrismCuts[cut][v];
        const auto level = step + corner / Face::NumVertices;
        const auto k = corner % Face::NumVertices;
        corners[v] = k;
        moves[v] = heightOf(level) * vectorOf(column[k].step);
        connectivity.entity(cell)[v] = vertexAbove(face.geometry[k], geometryPlace[k], level);
        if (separateTopology) {
          mesh.data(result.topology.value()).entity(cell)[v] =
              vertexAbove(face.topology[k], column[k].place, level);
        }
        vertices[v] = above(coordinatesOf(face.positions[k]), column[k].step, heightOf(level));

        auto* values = extruded.begin(cell) + v * (Cell::Dim + 1);
        std::ranges::copy(origins[k], values);
        values[Cell::Dim] = heightOf(level) / parameters.thickness;
      }

      for (std::size_t p = 0; p < Cell::NumFaces; ++p) {
        const auto kind = PrismFaces[cut][PumlFaceMissingVertex[p]];
        auto tag = inner;
        if (kind == PrismFace::Upper && step + 1 == steps.size()) {
          tag = face.tag;
        } else if (kind <= PrismFace::Side2) {
          tag = sides[i][static_cast<std::size_t>(kind)];
        }
        setBoundaryTag(boundaries.entity(cell), p, arrays.boundaryFormat, tag);
      }

      // the second cell of a prism has the other orientation
      const bool cellPositive = positive == (cut != 1);
      const auto insphere = orientedInsphere(vertices) * (cellPositive ? 1 : -1);
      smallest = std::min(smallest, insphere);
      bool proper = insphere > 0;
      if (curvedFaceOf[i].hasValue()) {
        auto* nodes = mesh.raggedData(newArrays.highOrder.nodes).begin(cell);
        curvedFaces[curvedFaceOf[i].value()].nodesAbove(corners, moves, nodes);
        const auto order = mesh.data(newArrays.highOrder.order)[cell];
        proper = proper && isProper(vertices, nodes, order, cellPositive);
      }
      if (!proper) {
        foldedAt = face.positions[0];
        ++folded;
      }
    }

    // the cell below the face, whose fourth vertex its barycenter gives
    const Eigen::Vector3d fourth =
        4 * face.center - face.positions[0] - face.positions[1] - face.positions[2];
    smallestBelow = std::min(smallestBelow,
                             std::abs(orientedInsphere({coordinatesOf(face.positions[0]),
                                                        coordinatesOf(face.positions[1]),
                                                        coordinatesOf(face.positions[2]),
                                                        coordinatesOf(fourth)})));
  }

  if (folded > 0) {
    logWarning(true) << "The layer in front of the absorbing boundary folds over itself at the face"
                     << "next to" << foldedAt(0) << foldedAt(1) << foldedAt(2) << ".";
  }
  if (const auto total = Mpi::mpi.allreduce(folded, MPI_SUM); total > 0) {
    logError() << "A layer of the thickness" << parameters.thickness
               << "in front of the absorbing boundary would fold over itself in" << total
               << "of its cells. It is too thick for the places where the boundary turns inwards.";
  }

  logInfo() << "Put a layer of the thickness" << parameters.thickness
            << "in front of the absorbing boundary:" << faceTotal * cellsPerFace << "cells on"
            << faceTotal << "faces," << steps.size() << "across the layer. The insphere of the"
            << "smallest one has the radius" << Mpi::mpi.allreduce(smallest, MPI_MIN)
            << "(that of the smallest cell below the layer:"
            << Mpi::mpi.allreduce(smallestBelow, MPI_MIN) << ").";
  return result;
}

} // namespace seissol::geometry
