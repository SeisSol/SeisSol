// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "ParameterDB.h"

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Physics/viscoacoustic/Datastructures.h"
#include "WavePropagation/Physics/viscoelastic/Datastructures.h"
#include "easi/ResultAdapter.h"
#include "easi/YAMLParser.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <easi/Component.h>
#include <easi/Query.h>
#include <exception>
#include <functional>
#include <iterator>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef USE_HDF
// PUML.h needs to be included before Downward.h

#include "GeneratedCode/kernel.h"

#include <PUML/Downward.h>
#endif

#ifdef USE_ASAGI
#include "Core/IO/Easi/AsagiReader.h"
#endif

using namespace seissol::model;

namespace seissol::initializer {

namespace {

template <typename SurrogateMaterialT>
bool canEvaluateFor(const std::set<std::string>& parameters) {
  return std::all_of(
      SurrogateMaterialT::ParameterMap.begin(),
      SurrogateMaterialT::ParameterMap.end(),
      [&](const auto& ptr) { return parameters.find(ptr.first) != parameters.end(); });
}

template <typename MaterialT, typename SurrogateMaterialT, typename... SurrogatesT>
bool surrogateEvaluate(const std::string& fileName,
                       const QueryGenerator& queryGen,
                       std::vector<MaterialT>* materials,
                       const std::set<std::string>& parameters) {
  if constexpr (std::is_constructible_v<MaterialT, SurrogateMaterialT>) {
    if (canEvaluateFor<SurrogateMaterialT>(parameters)) {
      MaterialParameterDB<SurrogateMaterialT> edb;
      std::vector<SurrogateMaterialT> preMaterials;
      edb.setMaterialVector(&preMaterials);
      edb.evaluateModel(fileName, queryGen);

      // the surrogate database sizes its own vector; callers that pre-size the target expect one
      // material per query, so a mismatch here means query and evaluation disagree
      assert(materials->empty() || materials->size() == preMaterials.size());
      materials->resize(preMaterials.size());
      for (std::size_t i = 0; i < materials->size(); i++) {
        materials->at(i) = MaterialT(preMaterials[i]);
      }

      return true;
    }
  }
  if constexpr (sizeof...(SurrogatesT) > 0) {
    return surrogateEvaluate<MaterialT, SurrogatesT...>(fileName, queryGen, materials, parameters);
  } else {
    return false;
  }
}

void easiEvalSafe(easi::Component* model,
                  easi::Query& query,
                  easi::ResultAdapter& adapter,
                  const std::string& hint) {
  try {
    model->evaluate(query, adapter);
  } catch (const std::exception& error) {
    logError() << "Error while evaluating an easi model for" << hint.c_str() << ":"
               << std::string(error.what());
  }
}

easi::Component* loadEasiModel(const std::string& fileName) {
  logInfo() << "Loading easi file" << fileName;
#ifdef USE_ASAGI
  seissol::asagi::AsagiReader asagiReader;
  easi::YAMLParser parser(3, &asagiReader);
#else
  easi::YAMLParser parser(3);
#endif
  try {
    return parser.parse(fileName);
  } catch (const std::exception& error) {
    logError() << "Error while parsing easi file" << fileName << ":" << std::string(error.what());
    // silence no-return warnings
    return nullptr;
  }
}

} // namespace

CellToVertexArray::CellToVertexArray(size_t size,
                                     const CellToVertexFunction& elementCoordinates,
                                     const CellToGroupFunction& elementGroups,
                                     const CellToTransformFunction& elementTransform)
    : size(size), elementCoordinates(elementCoordinates), elementGroups(elementGroups),
      elementTransform(elementTransform) {
  if (!this->elementTransform) {
    this->elementTransform = [coordinates = this->elementCoordinates](size_t index) {
      return std::unique_ptr<seissol::geometry::CellTransform>(
          std::make_unique<seissol::geometry::AffineTransform>(coordinates(index)));
    };
  }
}

CellToVertexArray
    CellToVertexArray::fromMeshReader(const seissol::geometry::MeshReader& meshReader) {
  const auto& elements = meshReader.getElements();
  const auto& vertices = meshReader.getVertices();

  return CellToVertexArray(
      elements.size(),
      [&](size_t index) {
        std::array<Eigen::Vector3d, 4> verts;
        for (size_t i = 0; i < Cell::NumVertices; ++i) {
          auto vindex = elements[index].vertices[i];
          const auto& vertex = vertices[vindex];
          verts[i] << vertex.coords[0], vertex.coords[1], vertex.coords[2];
        }
        return verts;
      },
      [&](size_t index) { return elements[index].group; },
      [&](size_t index) { return seissol::geometry::cellTransformOf(index, meshReader); });
}

#ifdef USE_HDF
CellToVertexArray
    CellToVertexArray::fromPUML(const seissol::geometry::PumlMesh& mesh,
                                const std::vector<seissol::geometry::VertexOrder>& vertexOrders) {
  const int* groups = seissol::geometry::groupsOf(mesh);
  const auto& elements = mesh.cells();
  const auto& vertices = mesh.vertices();
  assert(vertexOrders.size() == elements.size());
  return CellToVertexArray(
      elements.size(),
      [&](size_t cell) {
        std::array<Eigen::Vector3d, 4> x;
        PUML::LocalId vertLids[Cell::NumVertices]{};
        PUML::Downward::vertices(mesh, elements[cell], vertLids);
        const auto& order = vertexOrders[cell];
        for (std::size_t vtx = 0; vtx < Cell::NumVertices; ++vtx) {
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            x[vtx](d) = vertices[vertLids[order[vtx]]].coordinate()[d];
          }
        }
        return x;
      },
      [groups](size_t cell) { return groups[cell]; },
      seissol::geometry::cellTransformsOf(mesh, vertexOrders));
}
#endif

CellToVertexArray CellToVertexArray::fromVectors(
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>>& vertices,
    const std::vector<int>& groups) {
  assert(vertices.size() == groups.size());

  return CellToVertexArray(
      vertices.size(),
      [&](size_t idx) {
        std::array<Eigen::Vector3d, Cell::NumVertices> verts;
        for (size_t i = 0; i < Cell::NumVertices; ++i) {
          verts[i] << vertices[idx][i][0], vertices[idx][i][1], vertices[idx][i][2];
        }
        return verts;
      },
      [&](size_t i) { return groups[i]; });
}

CellToVertexArray CellToVertexArray::fromVectors(
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>>& vertices,
    const std::vector<int>& groups,
    std::size_t order,
    const std::vector<std::vector<CoordinateT>>& nodes) {
  auto array = fromVectors(vertices, groups);
  if (order > 1) {
    assert(nodes.size() == vertices.size());
    array.elementTransform = [order, &nodes](size_t index) {
      std::vector<seissol::geometry::CellTransform::VectorEigenT> eigenNodes;
      eigenNodes.reserve(nodes[index].size());
      for (const auto& node : nodes[index]) {
        eigenNodes.emplace_back(node[0], node[1], node[2]);
      }
      return std::unique_ptr<seissol::geometry::CellTransform>(
          std::make_unique<seissol::geometry::IsoparametricTransform>(order, eigenNodes));
    };
  }
  return array;
}

CellToVertexArray CellToVertexArray::join(std::vector<CellToVertexArray> arrays) {
  std::size_t totalSize = 0;
  std::vector<std::size_t> sizes(arrays.size());
  std::vector<std::size_t> offsets(arrays.size());
  for (std::size_t i = 0; i < arrays.size(); ++i) {
    offsets[i] = totalSize;
    totalSize += arrays[i].size;
    sizes[i] = totalSize;
  }
  return CellToVertexArray(
      totalSize,
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].elementCoordinates(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      },
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].elementGroups(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      },
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].elementTransform(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      });
}

easi::Query ElementBarycenterGenerator::generate() const {
  easi::Query query(cellToVertex_.size, Cell::Dim);

#pragma omp parallel for schedule(static)
  for (std::size_t elem = 0; elem < cellToVertex_.size; ++elem) {
    auto vertices = cellToVertex_.elementCoordinates(elem);
    Eigen::Vector3d barycenter = (vertices[0] + vertices[1] + vertices[2] + vertices[3]) * 0.25;
    query.x(elem, 0) = barycenter(0);
    query.x(elem, 1) = barycenter(1);
    query.x(elem, 2) = barycenter(2);
    query.group(elem) = cellToVertex_.elementGroups(elem);
  }
  return query;
}

ElementAverageGenerator::ElementAverageGenerator(const CellToVertexArray& cellToVertex)
    : cellToVertex_(cellToVertex) {
  const auto [quadraturePoints, quadratureWeights] =
      seissol::quadrature::simplexRule<3>(ConvergenceOrder);

  std::copy(
      std::begin(quadratureWeights), std::end(quadratureWeights), std::begin(quadratureWeights_));
  for (std::size_t i = 0; i < NumQuadpoints; ++i) {
    std::copy(std::begin(quadraturePoints[i]),
              std::end(quadraturePoints[i]),
              std::begin(quadraturePoints_[i]));
  }
}

easi::Query ElementAverageGenerator::generate() const {
  // Generate query using quadrature points for each element
  easi::Query query(cellToVertex_.size * NumQuadpoints, Cell::Dim);

// Transform quadrature points to global coordinates for all elements
#pragma omp parallel for schedule(static)
  for (std::size_t elem = 0; elem < cellToVertex_.size; ++elem) {
    const auto transform = cellToVertex_.elementTransform(elem);
    for (std::size_t i = 0; i < NumQuadpoints; ++i) {
      const auto transformed = transform->refToSpace(quadraturePoints_[i]);
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        query.x(elem * NumQuadpoints + i, d) = transformed[d];
      }
      query.group(elem * NumQuadpoints + i) = cellToVertex_.elementGroups(elem);
    }
  }

  return query;
}

namespace {
//! Reads a point set out of a generated tensor, whatever layout it is stored in.
//!
//! The set has as many points as the tensor has rows. Its stored extent may
//! differ in both directions: an aligned layout pads the rows beyond the last
//! point, and a layout that is not aligned starts at the first row holding a
//! nonzero, which for the nodal set is not the point at the origin. A row
//! outside the stored extent reads as zero, which is what it holds.
template <typename InitT>
NodalPointGenerator::PointSet pointsOf() {
  const auto nodes = InitT::view::create(InitT::Values);
  return {[nodes](std::size_t i) {
            std::array<double, Cell::Dim> point{};
            for (std::size_t j = 0; j < Cell::Dim; ++j) {
              if (nodes.isInRange(i, j)) {
                point[j] = nodes(i, j);
              }
            }
            return point;
          },
          InitT::Shape[0]};
}
} // namespace

NodalPointGenerator::PointSet NodalPointGenerator::plasticityPoints() {
  return pointsOf<init::vNodes>();
}

NodalPointGenerator::PointSet NodalPointGenerator::materialPoints() {
  return pointsOf<init::materialNodes>();
}

NodalPointGenerator::PointSet NodalPointGenerator::plasticityMaterialPoints() {
  auto points = plasticityPoints();
  points.point = [nodes = points.point](std::size_t i) {
    auto point = nodes(i);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      point[d] = (1 - InwardPull) * point[d] + InwardPull * Cell::ReferenceBarycenter[d];
    }
    return point;
  };
  return points;
}

bool NodalPointGenerator::samePoints(const PointSet& first, const PointSet& second) {
  if (first.count != second.count) {
    return false;
  }
  for (std::size_t i = 0; i < first.count; ++i) {
    const auto a = first.point(i);
    const auto b = second.point(i);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      if (std::abs(a[d] - b[d]) > 1e-10) {
        return false;
      }
    }
  }
  return true;
}

std::size_t NodalPointGenerator::outputPerCell() const { return pointwise_ ? points_.count : 1; }

easi::Query NodalPointGenerator::generate() const {

  const auto pointsPerCell = outputPerCell();

  // Generate query using nodal points for each element
  easi::Query query(cellToVertex_.size * pointsPerCell, Cell::Dim);

// Transform nodal points to global coordinates for all elements
#pragma omp parallel for schedule(static)
  for (std::size_t elem = 0; elem < cellToVertex_.size; ++elem) {

    const auto transform = cellToVertex_.elementTransform(elem);

    for (std::size_t i = 0; i < pointsPerCell; ++i) {

      std::array<double, Cell::Dim> point{};

      if (pointwise_) {
        point = points_.point(i);
      } else {
        point = {1 / 4., 1 / 4., 1 / 4.};
      }

      const auto pointIdx = elem * pointsPerCell + i;

      const auto transformed = transform->refToSpace(point);

      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        query.x(pointIdx, d) = transformed[d];
      }
      query.group(pointIdx) = cellToVertex_.elementGroups(elem);
    }
  }

  return query;
}

FacePointGenerator::PointSet FacePointGenerator::fluxPoints() {
  const auto points = init::faceQuadPoints::view::create(init::faceQuadPoints::Values);
  return {[points](std::size_t i) {
            std::array<double, Face::Dim> point{};
            for (std::size_t j = 0; j < Face::Dim; ++j) {
              if (points.isInRange(i, j)) {
                point[j] = points(i, j);
              }
            }
            return point;
          },
          init::faceQuadPoints::Shape[0]};
}

std::size_t FacePointGenerator::outputPerCell() const { return Cell::NumFaces * points_.count; }

std::array<double, Cell::Dim>
    FacePointGenerator::referencePoint(const PointSet& points, std::size_t side, std::size_t i) {
  const seissol::geometry::CellTransform::VectorEigenT barycenter(Cell::ReferenceBarycenter.data());
  const auto point = points.point(i);
  const auto onFace = seissol::geometry::ReferenceFaceMap(side).faceToCell(
      seissol::geometry::FaceTransform::FaceVectorT(point[0], point[1]));
  const seissol::geometry::CellTransform::VectorEigenT inside =
      (1 - InwardPull) * onFace + InwardPull * barycenter;
  return {inside[0], inside[1], inside[2]};
}

easi::Query FacePointGenerator::generate() const {
  const auto pointsPerCell = outputPerCell();
  easi::Query query(cellToVertex_.size * pointsPerCell, Cell::Dim);

  // the points in the reference cell, the same for every cell
  std::vector<seissol::geometry::CellTransform::VectorEigenT> reference(pointsPerCell);
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    for (std::size_t i = 0; i < points_.count; ++i) {
      const auto inside = referencePoint(points_, side, i);
      reference[side * points_.count + i] =
          seissol::geometry::CellTransform::VectorEigenT(inside[0], inside[1], inside[2]);
    }
  }

#pragma omp parallel for schedule(static)
  for (std::size_t elem = 0; elem < cellToVertex_.size; ++elem) {
    const auto transform = cellToVertex_.elementTransform(elem);
    for (std::size_t point = 0; point < pointsPerCell; ++point) {
      const auto transformed = transform->refToSpace(reference[point]);

      const auto pointIdx = elem * pointsPerCell + point;
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        query.x(pointIdx, d) = transformed[d];
      }
      query.group(pointIdx) = cellToVertex_.elementGroups(elem);
    }
  }

  return query;
}

easi::Query PointListGenerator::generate() const {
  easi::Query query(points_.size(), Cell::Dim);
  for (std::size_t i = 0; i < points_.size(); ++i) {
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      query.x(i, d) = points_[i](d);
    }
    query.group(i) = groups_[i];
  }
  return query;
}

std::size_t FaultSidesGenerator::pointsPerSide() { return dr::misc::NumBoundaryGaussPoints; }

easi::Query FaultSidesGenerator::generate() const {
  const std::vector<Fault>& fault = meshReader_.getFault();
  const std::vector<Element>& elements = meshReader_.getElements();
  const std::vector<Vertex>& vertices = meshReader_.getVertices();

  constexpr std::size_t NumPoints = dr::misc::NumBoundaryGaussPoints;
  const auto pointsView = init::quadpoints::view::create(init::quadpoints::Values);

  // the barycentre and the group of the cell on one side of a fault face, given by the element
  // on this rank that has the face and the side of it; the cell across is a ghost cell where the
  // element has no neighbour on this rank there
  struct SideCell {
    Eigen::Vector3d barycenter;
    int group;
  };
  const auto ownCell = [&](std::size_t element) {
    SideCell cell{Eigen::Vector3d::Zero(), elements[element].group};
    for (const auto vertex : elements[element].vertices) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        cell.barycenter(d) += vertices[vertex].coords[d] / Cell::NumVertices;
      }
    }
    return cell;
  };
  const auto cellAcross = [&](std::size_t element, std::int8_t side) {
    const auto& own = elements[element];
    if (own.neighbors[side].hasValue()) {
      return ownCell(own.neighbors[side].value());
    }
    const auto linear =
        meshReader_.toLinearGhostlayer().at({own.neighborRanks[side], own.mpiIndices[side]});
    const auto& ghost = meshReader_.linearGhostlayer()[linear];
    const auto& metadata =
        meshReader_.getGhostlayerMetadata().at(ghost.rank)[ghost.inRankIndices[0]];
    SideCell cell{Eigen::Vector3d::Zero(), metadata.group};
    for (const auto& vertex : metadata.vertices) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        cell.barycenter(d) += vertex[d] / Cell::NumVertices;
      }
    }
    return cell;
  };

  easi::Query query(2 * NumPoints * fault.size(), Cell::Dim);
  std::size_t q = 0;
  for (const Fault& f : fault) {
    // the points as the fault places them (see FaultGPGenerator): through the face of the plus
    // side where that side is on this rank, otherwise through the face of the minus side, whose
    // orientation the canonical vertex numbering pins to zero
    std::size_t element = 0;
    std::int8_t side = 0;
    auto sideOrientation = seissol::geometry::FaceOrientation::Local;
    std::array<SideCell, 2> cells{};
    if (f.element.hasValue()) {
      element = f.element.value();
      side = f.side;
      cells[0] = ownCell(element);
      cells[1] = cellAcross(element, side);
    } else {
      assert(f.neighborElement.hasValue());
      element = f.neighborElement.value();
      side = f.neighborSide;
      sideOrientation = seissol::geometry::FaceOrientation::Rotate0;
      cells[0] = cellAcross(element, side);
      cells[1] = ownCell(element);
    }
    const auto face =
        seissol::geometry::faceTransformOf(element, side, meshReader_, sideOrientation);

    for (const auto& cell : cells) {
      for (std::size_t n = 0; n < NumPoints; ++n, ++q) {
        const auto onFace = face->refToSpace(seissol::geometry::FaceTransform::FaceVectorT(
            seissol::multisim::multisimTranspose(pointsView, n, 0),
            seissol::multisim::multisimTranspose(pointsView, n, 1)));
        const Eigen::Vector3d inside = (1 - InwardPull) * onFace + InwardPull * cell.barycenter;
        for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
          query.x(q, dim) = inside(dim);
        }
        query.group(q) = cell.group;
      }
    }
  }
  return query;
}

easi::Query FaultBarycenterGenerator::generate() const {
  const std::vector<Fault>& fault = meshReader_.getFault();
  const std::vector<Element>& elements = meshReader_.getElements();

  easi::Query query(numberOfPoints_ * fault.size(), Cell::Dim);
  std::size_t q = 0;
  for (const Fault& f : fault) {
    std::size_t element = 0;
    std::int8_t side = 0;
    if (f.element.hasValue()) {

      element = f.element.value();
      side = f.side;
    } else {

      assert(f.neighborElement.hasValue());

      element = f.neighborElement.value();
      side = f.neighborSide;
    }

    const auto barycenter = seissol::geometry::faceTransformOf(element, side, meshReader_)
                                ->refToSpace(seissol::geometry::FaceTransform::FaceVectorT(
                                    Face::ReferenceBarycenter.data()));
    for (std::size_t n = 0; n < numberOfPoints_; ++n, ++q) {
      for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
        query.x(q, dim) = barycenter(dim);
      }
      query.group(q) = elements[element].faultTags[side];
    }
  }
  return query;
}

easi::Query FaultGPGenerator::generate() const {
  const std::vector<Fault>& fault = meshReader_.getFault();
  const std::vector<Element>& elements = meshReader_.getElements();

  constexpr size_t NumPoints = dr::misc::NumPaddedPointsSingleSim;
  const auto pointsView = init::quadpoints::view::create(init::quadpoints::Values);
  easi::Query query(NumPoints * faceIDs_.size(), Cell::Dim);
  std::size_t q = 0;
  // loop over all fault elements which are managed by this generator
  // note: we have one generator per LTS layer
  for (const auto& faultId : faceIDs_) {
    const Fault& f = fault.at(faultId);
    std::size_t element = 0;
    std::int8_t side = 0;
    auto sideOrientation = seissol::geometry::FaceOrientation::Local;
    if (f.element.hasValue()) {
      element = f.element.value();
      side = f.side;
    } else {
      assert(f.neighborElement.hasValue());

      element = f.neighborElement.value();
      side = f.neighborSide;
      // the canonical vertex numbering pins the face orientation index to zero
      sideOrientation = seissol::geometry::FaceOrientation::Rotate0;
    }

    // through the map of the face, which is curved where the cell is
    const auto face =
        seissol::geometry::faceTransformOf(element, side, meshReader_, sideOrientation);
    for (std::size_t n = 0; n < NumPoints; ++n, ++q) {
      auto localPoints = seissol::geometry::FaceTransform::FaceVectorT(
          seissol::multisim::multisimTranspose(pointsView, n, 0),
          seissol::multisim::multisimTranspose(pointsView, n, 1));
      // padded points are in the middle of the tetrahedron
      if (n >= dr::misc::NumBoundaryGaussPoints) {
        localPoints =
            seissol::geometry::FaceTransform::FaceVectorT(Face::ReferenceBarycenter.data());
      }

      const auto xyz = face->refToSpace(localPoints);
      for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
        query.x(q, dim) = xyz(dim);
      }
      query.group(q) = elements[element].faultTags[side];
    }
  }
  return query;
}

namespace {

template <typename T>
struct MaterialAverager {
  [[maybe_unused]] static constexpr bool Implemented = false;
  static T computeAveragedMaterial(std::size_t elementIdx,
                                   const std::vector<double>& quadratureWeights,
                                   const std::function<const T&(std::size_t)>& materialsFromQuery) {
    const auto numQuadPoints = quadratureWeights.size();
    return materialsFromQuery(elementIdx * numQuadPoints);
  }
};

// Computes the averaged material, assuming that materialsFromQuery, stores
// NUM_QUADPOINTS material samples per mesh element.
// We assume that materialsFromQuery[i * NUM_QUADPOINTS, ..., (i+1)*NUM_QUADPOINTS-1]
// stores samples from element i.

template <>
struct MaterialAverager<AcousticMaterial> {
  [[maybe_unused]] static constexpr bool Implemented = true;
  static AcousticMaterial computeAveragedMaterial(
      std::size_t elementIdx,
      const std::vector<double>& quadratureWeights,
      const std::function<const AcousticMaterial&(std::size_t)>& materialsFromQuery) {

    // (code originally extracted from the ElasticMaterial specialization below)

    double rhoMean = 0.0;

    // Average of the bulk modulus, used for acoustic material
    double kMeanInv = 0.0;

    for (std::size_t quadPointIdx = 0; quadPointIdx < NumQuadpoints; ++quadPointIdx) {
      // Divide by volume of reference tetrahedron (1/6)
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = NumQuadpoints * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      rhoMean += elementMaterial.rho * quadWeight;
      kMeanInv += 1.0 / elementMaterial.lambda * quadWeight;
    }

    AcousticMaterial result{};
    result.rho = rhoMean;

    // Harmonic average is used for mu/K, so take the reciprocal
    result.lambda = 1.0 / kMeanInv;

    return result;
  }
};

template <>
struct MaterialAverager<ElasticMaterial> {
  [[maybe_unused]] static constexpr bool Implemented = true;
  static ElasticMaterial computeAveragedMaterial(
      std::size_t elementIdx,
      const std::vector<double>& quadratureWeights,
      const std::function<const ElasticMaterial&(std::size_t)>& materialsFromQuery) {
    double muMeanInv = 0.0;
    double rhoMean = 0.0;
    // Average of v / E with v: Poisson's ratio, E: Young's modulus
    double vERatioMean = 0.0;

    // Average of the bulk modulus, used for acoustic material
    double kMeanInv = 0.0;

    // Acoustic material has zero mu. This is a special case because the harmonic mean of a set
    // of numbers that includes zero is defined as zero.
    // Hence: If part of the element is acoustic, the entire element is considered to be acoustic.
    bool isAcoustic = false;

    // important: scan for acousticity _first_.
    for (std::size_t quadPointIdx = 0; quadPointIdx < NumQuadpoints; ++quadPointIdx) {
      const std::size_t globalPointIdx = NumQuadpoints * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      isAcoustic |= elementMaterial.mu == 0.0;
    }

    for (std::size_t quadPointIdx = 0; quadPointIdx < NumQuadpoints; ++quadPointIdx) {
      // Divide by volume of reference tetrahedron (1/6)
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = NumQuadpoints * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      if (!isAcoustic) {
        muMeanInv += 1.0 / elementMaterial.mu * quadWeight;
      }
      rhoMean += elementMaterial.rho * quadWeight;
      vERatioMean +=
          elementMaterial.lambda /
          (2.0 * elementMaterial.mu * (3.0 * elementMaterial.lambda + 2.0 * elementMaterial.mu)) *
          quadWeight;
      kMeanInv += 1.0 / (elementMaterial.lambda + (2.0 / 3.0) * elementMaterial.mu) * quadWeight;
    }

    ElasticMaterial result{};
    result.rho = rhoMean;

    // Harmonic average is used for mu/K, so take the reciprocal
    if (isAcoustic) {
      result.lambda = 1.0 / kMeanInv;
      result.mu = 0.0;
    } else {
      const auto muMean = 1.0 / muMeanInv;
      // Derive lambda from averaged mu and (Poisson ratio / elastic modulus)
      result.lambda =
          (4.0 * std::pow(muMean, 2) * vERatioMean) / (1.0 - 6.0 * muMean * vERatioMean);
      result.mu = muMean;
    }

    return result;
  }
};

template <std::size_t Mechanisms>
struct MaterialAverager<ViscoElasticMaterial<Mechanisms>> {
  [[maybe_unused]] static constexpr bool Implemented = true;
  static ViscoElasticMaterial<Mechanisms> computeAveragedMaterial(
      std::size_t elementIdx,
      const std::vector<double>& quadratureWeights,
      const std::function<const ViscoElasticMaterial<Mechanisms>&(std::size_t)>&
          materialsFromQuery) {
    double qpMean = 0.0;
    double qsMean = 0.0;

    for (std::size_t quadPointIdx = 0; quadPointIdx < NumQuadpoints; ++quadPointIdx) {
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = NumQuadpoints * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      qpMean += elementMaterial.qp * quadWeight;
      qsMean += elementMaterial.qs * quadWeight;
    }

    const auto base = MaterialAverager<ElasticMaterial>::computeAveragedMaterial(
        elementIdx,
        quadratureWeights,
        [materialsFromQuery](std::size_t index) -> const ElasticMaterial& {
          return materialsFromQuery(index);
        });

    auto result = ViscoElasticMaterial<Mechanisms>(base);
    result.qp = qpMean;
    result.qs = qsMean;

    return result;
  }
};

template <std::size_t Mechanisms>
struct MaterialAverager<ViscoAcousticMaterial<Mechanisms>> {
  [[maybe_unused]] static constexpr bool Implemented = true;
  static ViscoAcousticMaterial<Mechanisms> computeAveragedMaterial(
      std::size_t elementIdx,
      const std::vector<double>& quadratureWeights,
      const std::function<const ViscoAcousticMaterial<Mechanisms>&(std::size_t)>&
          materialsFromQuery) {
    double qpMean = 0.0;

    for (std::size_t quadPointIdx = 0; quadPointIdx < NumQuadpoints; ++quadPointIdx) {
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = NumQuadpoints * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      qpMean += elementMaterial.qp * quadWeight;
    }

    const auto base = MaterialAverager<AcousticMaterial>::computeAveragedMaterial(
        elementIdx,
        quadratureWeights,
        [materialsFromQuery](std::size_t index) -> const AcousticMaterial& {
          return materialsFromQuery(index);
        });

    auto result = ViscoAcousticMaterial<Mechanisms>(base);
    result.qp = qpMean;

    return result;
  }
};
} // namespace

template <class T>
void MaterialParameterDB<T>::evaluateModel(const std::string& fileName,
                                           const QueryGenerator& queryGen) {
  // NOLINTNEXTLINE(misc-const-correctness)
  easi::Component* const model = loadEasiModel(fileName);
  auto suppliedParameters = model->suppliedParameters();

  // the following code does:
  // * try to evaluate the model just normally
  // * if not (e.g. poroelastic or anisotropic with just elastic parameters), parse elastic or
  // acoustic first, then convert to the target material

  const auto evaluateModel = [&]() {
    easi::Query query = queryGen.generate();
    const std::size_t numPoints = query.numPoints();

    std::vector<T> materialsFromQuery(numPoints);
    easi::ArrayOfStructsAdapter<T> adapter(materialsFromQuery.data());
    for (const auto& [name, pointer] : T::ParameterMap) {
      adapter.addBindingPoint(name, pointer);
    }

    easiEvalSafe(model, query, adapter, "volume material:" + T::Text);

    return materialsFromQuery;
  };

  if (canEvaluateFor<T>(suppliedParameters)) {
    const auto materialsFromQuery = evaluateModel();
    const std::size_t numPoints = materialsFromQuery.size();

    // Only use homogenization when ElementAverageGenerator has been supplied
    if (const auto* gen = dynamic_cast<const ElementAverageGenerator*>(&queryGen)) {
      const std::size_t numElems = numPoints / NumQuadpoints;
      const std::vector<double> quadratureWeights(gen->getQuadratureWeights().begin(),
                                                  gen->getQuadratureWeights().end());

      // allocate output array
      materials_->resize(numElems);

      // Compute homogenized material parameters for every element in a specialization for the
      // particular material

#pragma omp parallel for schedule(static)
      for (std::size_t elementIdx = 0; elementIdx < numElems; ++elementIdx) {
        materials_->at(elementIdx) = MaterialAverager<T>::computeAveragedMaterial(
            elementIdx, quadratureWeights, [&materialsFromQuery](std::size_t index) -> const T& {
              return materialsFromQuery[index];
            });
      }
    } else {
      // allocate output array
      materials_->resize(numPoints);

      // Usual behavior without homogenization
      for (std::size_t i = 0; i < numPoints; ++i) {
        materials_->at(i) = T(materialsFromQuery[i]);
      }
    }
  } else {
    // hard-code tests for elastic or acoustic material here (only if a conversion constructor
    // exists)
    if (!surrogateEvaluate<T, ElasticMaterial, AcousticMaterial>(
            fileName, queryGen, materials_, suppliedParameters)) {

      // no surrogate worked
      // fail gracefully by just trying to evaluate the original model and fail there
      (void)evaluateModel();
    }
  }
  delete model;
}

void FaultParameterDB::evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) {
  // NOLINTNEXTLINE(misc-const-correctness)
  easi::Component* const model = loadEasiModel(fileName);
  easi::Query query = queryGen.generate();

  easi::ArraysAdapter<real> adapter;
  for (auto& kv : parameters_) {
    adapter.addBindingPoint(
        kv.first, kv.second.first + simid_, kv.second.second * multisim::NumSimulations);
  }

  easiEvalSafe(model, query, adapter, "fault material");

  delete model;
}

std::set<std::string> FaultParameterDB::faultProvides(const std::string& fileName) {
  if (fileName.empty()) {
    return {};
  }

  // NOLINTNEXTLINE(misc-const-correctness)
  easi::Component* const model = loadEasiModel(fileName);
  std::set<std::string> supplied = model->suppliedParameters();
  delete model;
  return supplied;
}

DirichletCondition::DirichletCondition(const std::string& fileName)
    : model_(loadEasiModel(fileName)) {}

// the model is owned by one condition at a time, and the one moved from no longer deletes it
DirichletCondition::DirichletCondition(DirichletCondition&& other) noexcept
    : model_(std::exchange(other.model_, nullptr)) {}

DirichletCondition& DirichletCondition::operator=(DirichletCondition&& other) noexcept {
  std::swap(model_, other.model_);
  return *this;
}

DirichletCondition::~DirichletCondition() { delete model_; }

BoundaryFrame DirichletCondition::query(const double* barycenter,
                                        real* mapTermsData,
                                        real* constantTermsData) const {
  if (model_ == nullptr) {
    logError() << "Model for easi-provided boundary is not initialized.";
  }
  assert(mapTermsData != nullptr);
  assert(constantTermsData != nullptr);

  // The boundary condition is constant over the face, so it is sampled at the
  // face barycenter.
  auto query = easi::Query{1, 3};
  query.x(0, 0) = barycenter[0];
  query.x(0, 1) = barycenter[1];
  query.x(0, 2) = barycenter[2];
  query.group(0) = 1;

  const auto& supplied = model_->suppliedParameters();

  // The ghost cell state is an affine function of the interior state, given in
  // global coordinates: q_ghost = A q_inside + b. The entries of A are named
  // map_{to}_{from}, those of b const_{to}, where the quantity names are the
  // ones of the material at hand. Mirroring the x velocity at the ghost cell is
  // therefore map_v1_v1: -1.
  const auto& varNames = model::MaterialT::Quantities;

  auto mapTerms = init::dirichletMapGlobal::view::create(mapTermsData);
  auto constantTerms = init::dirichletOffsetGlobal::view::create(constantTermsData);

  easi::ArraysAdapter<real> adapter{};
  std::unordered_set<std::string> known;

  // easi supplies numbers, so the frame is stated as one: 0 for global, 1 for face-aligned.
  real frame = 0.0;
  known.insert("frame");
  if (supplied.count("frame") > 0) {
    adapter.addBindingPoint("frame", &frame);
  }

  for (size_t i = 0; i < varNames.size(); ++i) {
    const auto termName = std::string{"const_"} + varNames[i];
    known.insert(termName);
    auto& term = multisim::multisimWrap(constantTerms, 0, i);
    if (supplied.count(termName) > 0) {
      adapter.addBindingPoint(termName, &term);
    } else {
      term = 0.0;
    }
  }
  for (size_t i = 0; i < varNames.size(); ++i) {
    for (size_t j = 0; j < varNames.size(); ++j) {
      auto termName = std::string{"map_"};
      termName += varNames[i];
      termName += "_";
      termName += varNames[j];
      known.insert(termName);
      if (supplied.count(termName) > 0) {
        adapter.addBindingPoint(termName, &mapTerms(i, j));
      } else {
        // Default: Extrapolate
        mapTerms(i, j) = (i == j) ? 1.0 : 0.0;
      }
    }
  }

  for (const auto& termName : supplied) {
    if (known.count(termName) == 0) {
      std::ostringstream valid;
      for (size_t i = 0; i < varNames.size(); ++i) {
        valid << (i == 0 ? "" : ", ") << varNames[i];
      }
      logError() << "The boundary condition file supplies" << termName
                 << "which is not a term of the boundary condition. Terms are named"
                 << "map_{to}_{from} and const_{to}, where both quantity names are one of:"
                 << valid.str() << ".";
    }
  }

  easiEvalSafe(model_, query, adapter, "Dirichlet BC data");

  if (frame != 0.0 && frame != 1.0) {
    logError() << "The boundary condition file supplies a frame of" << frame
               << "-- it has to be 0 for a condition stated in global coordinates, or 1 for one "
                  "stated in the face-aligned basis.";
  }

  // The condition does not depend on the simulation index, so every fused
  // simulation gets the same one.
  for (std::size_t sim = 1; sim < multisim::NumSimulations; ++sim) {
    for (size_t i = 0; i < varNames.size(); ++i) {
      multisim::multisimWrap(constantTerms, sim, i) = multisim::multisimWrap(constantTerms, 0, i);
    }
  }

  return frame == 0.0 ? BoundaryFrame::Global : BoundaryFrame::FaceAligned;
}

std::shared_ptr<QueryGenerator> getBestQueryGenerator(bool useCellHomogenizedMaterial,
                                                      const CellToVertexArray& cellToVertex) {
  std::shared_ptr<QueryGenerator> queryGen;
  if (!useCellHomogenizedMaterial) {
    queryGen = std::make_shared<ElementBarycenterGenerator>(cellToVertex);
  } else {
    if (!MaterialAverager<MaterialT>::Implemented) {
      logWarning() << "Material Averaging is not implemented for " << MaterialT::Text
                   << " materials. Falling back to "
                      "material properties sampled from the element barycenters instead.";
      queryGen = std::make_shared<ElementBarycenterGenerator>(cellToVertex);
    } else {
      queryGen = std::make_shared<ElementAverageGenerator>(cellToVertex);
    }
  }
  return queryGen;
}

template class MaterialParameterDB<seissol::model::MaterialT>;
template class MaterialParameterDB<seissol::model::Plasticity>;

} // namespace seissol::initializer
