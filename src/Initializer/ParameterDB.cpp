// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "ParameterDB.h"

#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Common/Real.h"
#include "Config.h"
#include "DynamicRupture/Misc.h"
#include "Equations/Datastructures.h"
#include "Equations/acoustic/Model/Datastructures.h"
#include "Equations/elastic/Model/Datastructures.h"
#include "Equations/viscoacoustic/Model/Datastructures.h"
#include "Equations/viscoelastic/Model/Datastructures.h"
#include "Expr/Backend.h"
#include "GeneratedCode/init.h"
#include "Geometry/CellTransform.h"
#include "Geometry/FaceTransform.h"
#include "Geometry/MeshDefinition.h"
#include "Geometry/PUMLReader.h"
#include "Initializer/MaterialCheck.h"
#include "Model/CommonDatastructures.h"
#include "Model/ScriptParameters.h"
#include "Numerical/Quadrature.h"
#include "Parallel/MPI.h"
#include "Physics/ScriptScope.h"
#include "Reader/Datafield/CellData.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/CompiledReader.h"
#include "Reader/Scripting/DataReader.h"
#include "Reader/Scripting/DataTable.h"
#include "Reader/Scripting/ReaderBuilder.h"
#include "SeisSol.h"
#include "Solver/MultipleSimulations.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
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

#include <PUML/Downward.h>
#include <PUML/Types.h>
#endif

using namespace seissol::model;

namespace seissol::initializer {

namespace {

template <typename SurrogateMaterialT>
bool canEvaluateFor(const std::set<std::string>& parameters) {
  return std::all_of(
      SurrogateMaterialT::ParameterList.begin(),
      SurrogateMaterialT::ParameterList.end(),
      [&](const auto& ptr) { return parameters.find(ptr.first) != parameters.end(); });
}

/// The parameters of `MaterialT` that a file supplying `parameters` is asked for, if it supplies
/// all that the material needs.
template <typename MaterialT>
std::optional<MaterialSource> sourceFrom(const std::set<std::string>& parameters) {
  if (!canEvaluateFor<MaterialT>(parameters)) {
    return std::nullopt;
  }
  MaterialSource source{.type = MaterialT::Type, .parameters = {}};
  for (const auto& parameter : MaterialT::ParameterList) {
    source.parameters.push_back(parameter.first);
  }
  if constexpr (requires { MaterialT::OptionalParameterMap; }) {
    for (const auto& parameter : MaterialT::OptionalParameterMap) {
      if (parameters.contains(parameter.first)) {
        source.parameters.push_back(parameter.first);
      }
    }
  }
  return source;
}

/// That of the first of the materials `SurrogateMaterialT`, `SurrogatesT`... which the file
/// supplies and `MaterialT` can be made of, as surrogateEvaluate() takes it.
template <typename MaterialT, typename SurrogateMaterialT, typename... SurrogatesT>
std::optional<MaterialSource> surrogateSource(const std::set<std::string>& parameters) {
  if constexpr (std::is_constructible_v<MaterialT, SurrogateMaterialT>) {
    if (auto source = sourceFrom<SurrogateMaterialT>(parameters); source.has_value()) {
      return source;
    }
  }
  if constexpr (sizeof...(SurrogatesT) > 0) {
    return surrogateSource<MaterialT, SurrogatesT...>(parameters);
  } else {
    return std::nullopt;
  }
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

void evaluateSafe(reader::scripting::DataReader& model,
                  const reader::scripting::DataTable& table,
                  const std::string& hint) {
  try {
    model.call(table);
  } catch (const std::exception& error) {
    logError() << "Error while evaluating a model for" << hint.c_str() << ":"
               << std::string(error.what());
  }
}

/// Ends the run if one of the materials cannot be computed with (describeViolation()). The
/// parameters of the plasticity are not checked: they need not be valid where nothing yields.
template <typename T>
void checkMaterials(const std::vector<T>& materials,
                    const reader::scripting::DataTable& table,
                    const std::string& fileName,
                    std::size_t pointsPerMaterial = 1) {
  if constexpr (std::derived_from<T, Material>) {
    const auto violation = describeViolation(materials, table, fileName, pointsPerMaterial);
    if (!violation.empty()) {
      logError() << violation.c_str();
    }
  }
}

/// Binds the components of the data on the mesh that `model` reads, `d.c`, at the points of
/// `queryGen`: the value of the cell of every point, from the store loadCellData() filled.
void bindCellData(reader::scripting::DataTable& table,
                  reader::scripting::DataReader& model,
                  const QueryGenerator& queryGen) {
  const auto datasets = model.cellDatasets();
  if (datasets.empty()) {
    return;
  }
  const CellToVertexArray* cells = queryGen.cells();
  if (cells == nullptr || !cells->elementIds) {
    logError() << "The script reads data on the mesh (" << datasets.front().name.c_str()
               << "), a value per cell, but its points are on no cell of the mesh.";
  }
  const auto& store = reader::datafield::sharedCellDataStore();
  const std::size_t perCell = std::max<std::size_t>(1, queryGen.pointsPerCell());
  for (const auto& desc : datasets) {
    // every cell read, before a point is evaluated
    try {
      for (std::size_t cell = 0; cell < cells->size; ++cell) {
        static_cast<void>(store.row(desc, cells->elementIds(cell)));
      }
    } catch (const std::exception& error) {
      logError() << error.what();
    }
    for (std::size_t c = 0; c < desc.componentNames.size(); ++c) {
      table.bindComputedBatch<double>(
          desc.name + "." + desc.componentNames[c],
          [&store, desc, cells, perCell, c](std::size_t first, std::size_t count, double* out) {
            for (std::size_t i = 0; i < count; ++i) {
              out[i] = store.row(desc, cells->elementIds((first + i) / perCell))[c];
            }
          });
    }
  }
}

/// Adds to the evaluation record of the program of `model` the material of the cells at the points
/// of its sample: what averaging made of the values of the program (the third layer of the
/// record); `pointsPerCell` points of `table` per material of `materials`.
template <typename T>
void recordMaterial(reader::scripting::DataReader& model,
                    const reader::scripting::DataTable& table,
                    const std::vector<T>& materials,
                    std::size_t pointsPerCell) {
  const auto* compiled = dynamic_cast<const reader::scripting::CompiledReader*>(&model);
  if (compiled == nullptr || pointsPerCell == 0) {
    return;
  }
  const auto& program = compiled->boundProgram();
  const auto identities = expr::recordedIdentities(program);
  if (identities.empty()) {
    return;
  }
  const std::set<std::uint64_t> wanted(identities.begin(), identities.end());
  const auto names = model::scriptParameterNames<T>();
  std::map<std::uint64_t, std::vector<double>> rows;
  const auto& identity = table.identity();
  for (std::size_t point = 0; point < table.numPoints(); ++point) {
    const std::uint64_t id = identity ? identity(point) : static_cast<std::uint64_t>(point);
    const std::size_t cell = point / pointsPerCell;
    if (wanted.count(id) == 0 || cell >= materials.size()) {
      continue;
    }
    std::vector<double> values(names.size());
    model::fillScriptParameters(materials[cell], values.data());
    rows.emplace(id, std::move(values));
  }
  expr::recordConsumer(program, "material", names, rows);
}

std::set<std::string> suppliedParameters(reader::scripting::DataReader& model) {
  const auto& outputs = model.outputVars();
  return {outputs.begin(), outputs.end()};
}

/// Binds the point set of a query, computed a range of points at a time: `coordinates(first,
/// count, xyz)` writes the coordinates of the points [first, first + count) to xyz[i * 3 + d], and
/// `groups(first, count, out)` their groups. Nothing is materialised; the table refers to whatever
/// the two callbacks capture. `sim` is left to the consumer, which knows the simulation.
template <typename CoordinateFn, typename GroupFn>
void bindPointSet(reader::scripting::DataTable& table, CoordinateFn coordinates, GroupFn groups) {
  const auto shared = std::make_shared<CoordinateFn>(std::move(coordinates));
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    table.bindComputedBatch<double>(std::string(1, "xyz"[d]),
                                    [shared, d](std::size_t first, std::size_t count, double* out) {
                                      thread_local std::vector<double> xyz;
                                      xyz.resize(count * Cell::Dim);
                                      (*shared)(first, count, xyz.data());
                                      for (std::size_t i = 0; i < count; ++i) {
                                        out[i] = xyz[i * Cell::Dim + d];
                                      }
                                    });
  }
  table.bindComputedBatch<std::int32_t>("group", std::move(groups));
}

/// Points given per cell in reference coordinates, `pointsPerCell` of them for every cell of
/// `cells`: the transformation of a cell is set up once per range and cell rather than per point.
void cellPointCoordinates(const CellToVertexArray& cells,
                          const std::vector<std::array<double, Cell::Dim>>& referencePoints,
                          std::size_t first,
                          std::size_t count,
                          double* xyz) {
  const auto pointsPerCell = referencePoints.size();
  std::optional<seissol::geometry::AffineTransform> transform;
  std::size_t transformCell = 0;
  for (std::size_t i = 0; i < count; ++i) {
    const auto point = first + i;
    const auto cell = point / pointsPerCell;
    if (!transform.has_value() || transformCell != cell) {
      transform.emplace(cells.elementCoordinates(cell));
      transformCell = cell;
    }
    const auto transformed = transform->refToSpace(referencePoints[point % pointsPerCell]);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      xyz[i * Cell::Dim + d] = transformed[d];
    }
  }
}

} // namespace

void loadCellData(const std::vector<std::string>& files, const CellToVertexArray& cells) {
  // the data on the mesh the scripts read: the same on every rank, which all read them alike
  std::vector<reader::datafield::GridDesc> datasets;
  for (const auto& file : files) {
    if (file.empty()) {
      continue;
    }
    const auto program = reader::scripting::buildProgram(file);
    if (!program.has_value()) {
      continue;
    }
    for (const auto& desc : program->grids()) {
      if (!reader::datafield::sampledAtCoordinates(desc.kind)) {
        datasets.push_back(desc);
      }
    }
  }
  if (datasets.empty()) {
    return;
  }
  if (!cells.elementIds) {
    logError() << "The scripts read data on the mesh, but the cells have no ids.";
  }
  std::vector<std::size_t> ids(cells.size);
  for (std::size_t cell = 0; cell < cells.size; ++cell) {
    ids[cell] = static_cast<std::size_t>(cells.elementIds(cell));
  }
  for (const auto& desc : datasets) {
    logInfo() << "Reading the data on the mesh" << desc.name.c_str() << "(the variable"
              << desc.variable.c_str() << "of" << desc.path.c_str() << ").";
    try {
      reader::datafield::sharedCellDataStore().load(desc, ids, seissol::Mpi::mpi.comm());
    } catch (const std::exception& error) {
      logError() << error.what();
    }
  }
}

void loadGrids(const std::vector<std::string>& files) {
  for (const auto& file : files) {
    if (!file.empty()) {
      ParameterDB::loadModel(file)->loadGrids();
    }
  }
}

std::unique_ptr<reader::scripting::DataReader> ParameterDB::loadModel(const std::string& fileName) {
  return reader::scripting::buildReader(fileName, {"x", "y", "z"});
}

CellToVertexArray::CellToVertexArray(size_t size,
                                     CellToVertexFunction elementCoordinates,
                                     CellToGroupFunction elementGroups)
    : size(size), elementCoordinates(std::move(elementCoordinates)),
      elementGroups(std::move(elementGroups)) {}

CellToVertexArray
    CellToVertexArray::fromMeshReader(const seissol::geometry::MeshReader& meshReader) {
  const auto& elements = meshReader.getElements();
  const auto& vertices = meshReader.getVertices();

  auto array = CellToVertexArray(
      elements.size(),
      [&](size_t index) {
        std::array<Eigen::Vector3d, 4> verts;
        for (size_t i = 0; i < Cell::NumVertices; ++i) {
          const auto vindex = elements[index].vertices[i];
          const auto& vertex = vertices[vindex];
          verts[i] << vertex.coords[0], vertex.coords[1], vertex.coords[2];
        }
        return verts;
      },
      [&](size_t index) { return elements[index].group; });
  array.elementIds = [&](size_t index) {
    return static_cast<std::uint64_t>(elements[index].globalId);
  };
  return array;
}

#ifdef USE_HDF
CellToVertexArray
    CellToVertexArray::fromPUML(const seissol::geometry::PumlMesh& mesh,
                                const seissol::geometry::PumlCellArrays& arrays,
                                const std::vector<seissol::geometry::VertexOrder>& vertexOrders) {
  const auto groups = mesh.data(arrays.group);
  const auto& elements = mesh.cells();
  const auto& vertices = mesh.vertices();
  assert(vertexOrders.size() == elements.size());
  auto array = CellToVertexArray(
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
      [groups](size_t cell) { return groups[cell]; });
  array.elementIds = [&](size_t cell) { return static_cast<std::uint64_t>(elements[cell].gid()); };
  return array;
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

CellToVertexArray CellToVertexArray::join(std::vector<CellToVertexArray> arrays) {
  std::size_t totalSize = 0;
  std::vector<std::size_t> sizes(arrays.size());
  std::vector<std::size_t> offsets(arrays.size());
  for (std::size_t i = 0; i < arrays.size(); ++i) {
    offsets[i] = totalSize;
    totalSize += arrays[i].size;
    sizes[i] = totalSize;
  }
  auto result = CellToVertexArray(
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
      });
  // the cells are identified only if the cells of every part are
  const bool identified = std::all_of(arrays.begin(), arrays.end(), [](const auto& array) {
    return static_cast<bool>(array.elementIds);
  });
  if (identified) {
    result.elementIds = [=](size_t idx) {
      for (std::size_t i = 0; i < sizes.size(); ++i) {
        if (idx < sizes[i]) {
          return arrays[i].elementIds(idx - offsets[i]);
        }
      }
      throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
    };
  }
  return result;
}

CellToVertexArray CellToVertexArray::subset(const CellToVertexArray& array,
                                            std::vector<std::size_t> indices) {
  const auto shared = std::make_shared<const std::vector<std::size_t>>(std::move(indices));
  auto result = CellToVertexArray(
      shared->size(),
      [array, shared](size_t idx) { return array.elementCoordinates((*shared)[idx]); },
      [array, shared](size_t idx) { return array.elementGroups((*shared)[idx]); });
  if (array.elementIds) {
    result.elementIds = [array, shared](size_t idx) { return array.elementIds((*shared)[idx]); };
  }
  return result;
}

namespace {

/// The identity of the points of `table`, `pointsPerCell` of them per cell of `cells` in order:
/// the global id of the cell and the index of the point in it.
void identify(reader::scripting::DataTable& table,
              const CellToVertexArray& cells,
              std::size_t pointsPerCell) {
  if (!cells.elementIds) {
    return;
  }
  table.setIdentity([ids = cells.elementIds, pointsPerCell](std::size_t point) {
    return ids(point / pointsPerCell) * pointsPerCell + point % pointsPerCell;
  });
}

} // namespace

reader::scripting::DataTable ElementBarycenterGenerator::generate() const {
  reader::scripting::DataTable table(cellToVertex_.size);
  identify(table, cellToVertex_, 1);
  bindPointSet(
      table,
      [this](std::size_t first, std::size_t count, double* xyz) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto vertices = cellToVertex_.elementCoordinates(first + i);
          const Eigen::Vector3d barycenter =
              (vertices[0] + vertices[1] + vertices[2] + vertices[3]) * 0.25;
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            xyz[i * Cell::Dim + d] = barycenter(d);
          }
        }
      },
      [this](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups(first + i);
        }
      });
  return table;
}

ElementAverageGenerator::ElementAverageGenerator(CellToVertexArray cellToVertex,
                                                 std::size_t convergenceOrder)
    : cellToVertex_(std::move(cellToVertex)) {
  const auto [quadraturePoints, quadratureWeights] =
      seissol::quadrature::simplexRule<3>(convergenceOrder);

  quadratureWeights_.assign(std::begin(quadratureWeights), std::end(quadratureWeights));
  quadraturePoints_.resize(quadratureWeights_.size());
  for (std::size_t i = 0; i < quadraturePoints_.size(); ++i) {
    std::copy(std::begin(quadraturePoints[i]),
              std::end(quadraturePoints[i]),
              std::begin(quadraturePoints_[i]));
  }
}

reader::scripting::DataTable ElementAverageGenerator::generate() const {
  const auto numQuadpoints = quadraturePoints_.size();

  // the quadrature points of every element
  reader::scripting::DataTable table(cellToVertex_.size * numQuadpoints);
  identify(table, cellToVertex_, numQuadpoints);
  bindPointSet(
      table,
      [this](std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, quadraturePoints_, first, count, xyz);
      },
      [this, numQuadpoints](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / numQuadpoints);
        }
      });
  return table;
}

std::size_t PlasticityPointGenerator::outputPerCell() const {
  return pointwise_ ? nodes_.size() : 1;
}

reader::scripting::DataTable PlasticityPointGenerator::generate() const {
  const auto pointsPerCell = outputPerCell();

  // the plasticity nodes of every element, or its barycenter only
  auto referencePoints =
      pointwise_ ? nodes_ : std::vector<std::array<double, Cell::Dim>>{{1 / 4., 1 / 4., 1 / 4.}};

  reader::scripting::DataTable table(cellToVertex_.size * pointsPerCell);
  identify(table, cellToVertex_, pointsPerCell);
  bindPointSet(
      table,
      [this, referencePoints = std::move(referencePoints)](
          std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, referencePoints, first, count, xyz);
      },
      [this, pointsPerCell](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / pointsPerCell);
        }
      });
  return table;
}

template <typename Cfg>
reader::scripting::DataTable FaultGPGenerator<Cfg>::generate() const {
  constexpr size_t NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;

  // element, side and the face transform of each fault face managed by this generator (we have
  // one generator per LTS layer), set up once rather than per point and column
  struct FaultFace {
    std::size_t element{0};
    std::int8_t side{0};
    seissol::geometry::AffineFaceTransform transform;
    /// the face by its plus element and side, as every rank that has it names it
    std::uint64_t identity{0};
  };
  const std::vector<Fault>& fault = meshReader_.getFault();
  const auto cellToVertex = CellToVertexArray::fromMeshReader(meshReader_);
  auto faces = std::make_shared<std::vector<FaultFace>>();
  faces->reserve(faceIDs_.size());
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
    faces->push_back(
        FaultFace{.element = element,
                  .side = side,
                  .transform = seissol::geometry::AffineFaceTransform(
                      seissol::geometry::AffineTransform(cellToVertex.elementCoordinates(element)),
                      seissol::geometry::ReferenceFaceMap(side, sideOrientation)),
                  .identity = static_cast<std::uint64_t>(f.globalId) * Cell::NumFaces +
                              static_cast<std::uint64_t>(f.side)});
  }

  reader::scripting::DataTable table(NumPoints * faceIDs_.size());
  table.setIdentity([faces](std::size_t point) {
    return (*faces)[point / NumPoints].identity * NumPoints + point % NumPoints;
  });
  bindPointSet(
      table,
      [faces](std::size_t first, std::size_t count, double* xyz) {
        const auto pointsView = init::quadpoints<Cfg>::view::create(init::quadpoints<Cfg>::Values);
        for (std::size_t i = 0; i < count; ++i) {
          const auto q = first + i;
          const auto n = q % NumPoints;
          auto localPoints = seissol::geometry::FaceTransform::FaceVectorT(
              seissol::multisim::multisimTranspose<Cfg>(pointsView, n, 0),
              seissol::multisim::multisimTranspose<Cfg>(pointsView, n, 1));
          // padded points are in the middle of the tetrahedron
          if (n >= dr::misc::NumBoundaryGaussPoints<Cfg>) {
            localPoints =
                seissol::geometry::FaceTransform::FaceVectorT(Face::ReferenceBarycenter.data());
          }
          const auto point = (*faces)[q / NumPoints].transform.refToSpace(localPoints);
          for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
            xyz[i * Cell::Dim + dim] = point(dim);
          }
        }
      },
      [faces, &elements = meshReader_.getElements()](
          std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto& face = (*faces)[(first + i) / NumPoints];
          out[i] = elements[face.element].faultTags[face.side];
        }
      });
  return table;
}

#define SEISSOL_INSTANTIATE(Cfg) template class FaultGPGenerator<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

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

    for (std::size_t quadPointIdx = 0; quadPointIdx < quadratureWeights.size(); ++quadPointIdx) {
      // Divide by volume of reference tetrahedron (1/6)
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = quadratureWeights.size() * elementIdx + quadPointIdx;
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
    for (std::size_t quadPointIdx = 0; quadPointIdx < quadratureWeights.size(); ++quadPointIdx) {
      const std::size_t globalPointIdx = quadratureWeights.size() * elementIdx + quadPointIdx;
      const auto& elementMaterial = materialsFromQuery(globalPointIdx);
      isAcoustic |= elementMaterial.mu == 0.0;
    }

    for (std::size_t quadPointIdx = 0; quadPointIdx < quadratureWeights.size(); ++quadPointIdx) {
      // Divide by volume of reference tetrahedron (1/6)
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = quadratureWeights.size() * elementIdx + quadPointIdx;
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

    for (std::size_t quadPointIdx = 0; quadPointIdx < quadratureWeights.size(); ++quadPointIdx) {
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = quadratureWeights.size() * elementIdx + quadPointIdx;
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

    for (std::size_t quadPointIdx = 0; quadPointIdx < quadratureWeights.size(); ++quadPointIdx) {
      const double quadWeight = 6.0 * quadratureWeights[quadPointIdx];
      const std::size_t globalPointIdx = quadratureWeights.size() * elementIdx + quadPointIdx;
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

template <typename MaterialT>
std::optional<MaterialSource> materialSourceOf(const std::set<std::string>& supplied) {
  auto source = sourceFrom<MaterialT>(supplied);
  return source.has_value()
             ? source
             : surrogateSource<MaterialT, ElasticMaterial, AcousticMaterial>(supplied);
}

template <class T>
void MaterialParameterDB<T>::evaluateModel(const std::string& fileName,
                                           const QueryGenerator& queryGen) {
  const auto model = ParameterDB::loadModel(fileName);
  const auto supplied = suppliedParameters(*model);

  // the following code does:
  // * try to evaluate the model just normally
  // * if not (e.g. poroelastic or anisotropic with just elastic parameters), parse elastic or
  // acoustic first, then convert to the target material

  const auto evaluateModel = [&](reader::scripting::DataTable* kept = nullptr) {
    auto table = queryGen.generate();
    const std::size_t numPoints = table.numPoints();
    // materials do not depend on the fused simulation
    table.bindConstant("sim", std::int32_t{0});
    // the value of the cell of every point, of the data on the mesh the model reads
    bindCellData(table, *model, queryGen);

    std::vector<T> materialsFromQuery(numPoints);
    for (const auto& [name, pointer] : T::ParameterList) {
      table.bindMemberView(
          name, reader::scripting::Direction::Out, materialsFromQuery.data(), pointer);
    }
    // a parameter the material file may leave out keeps its default where it does
    if constexpr (requires { T::OptionalParameterMap; }) {
      for (const auto& [name, pointer] : T::OptionalParameterMap) {
        if (supplied.contains(name)) {
          table.bindMemberView(
              name, reader::scripting::Direction::Out, materialsFromQuery.data(), pointer);
        }
      }
    }

    evaluateSafe(*model, table, "volume material:" + T::Text);
    checkMaterials(materialsFromQuery, table, fileName);
    if (kept != nullptr) {
      *kept = std::move(table);
    }

    return materialsFromQuery;
  };

  if (canEvaluateFor<T>(supplied)) {
    reader::scripting::DataTable table(0);
    const auto materialsFromQuery = evaluateModel(&table);
    const std::size_t numPoints = materialsFromQuery.size();

    // Only use homogenization when ElementAverageGenerator has been supplied
    if (const auto* gen = dynamic_cast<const ElementAverageGenerator*>(&queryGen)) {
      const auto& quadratureWeights = gen->getQuadratureWeights();
      const std::size_t numElems = numPoints / quadratureWeights.size();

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
      // valid at every point need not be valid on average, with a negative bulk modulus
      checkMaterials(*materials_, table, fileName, quadratureWeights.size());
    } else {
      // allocate output array
      materials_->resize(numPoints);

      // Usual behavior without homogenization
      for (std::size_t i = 0; i < numPoints; ++i) {
        materials_->at(i) = T(materialsFromQuery[i]);
      }
    }
    // what the material of a cell is, at the points of the record of the program
    recordMaterial(
        *model, table, *materials_, numPoints / std::max<std::size_t>(1, materials_->size()));
  } else {
    // hard-code tests for elastic or acoustic material here (only if a conversion constructor
    // exists)
    if (!surrogateEvaluate<T, ElasticMaterial, AcousticMaterial>(
            fileName, queryGen, materials_, supplied)) {

      // no surrogate worked
      // fail gracefully by just trying to evaluate the original model and fail there
      (void)evaluateModel();
    }
  }
}

template <typename T>
void FaultParameterDB<T>::evaluateModel(const std::string& fileName,
                                        const QueryGenerator& queryGen) {
  const auto model = ParameterDB::loadModel(fileName);
  auto table = queryGen.generate();
  table.bindConstant("sim", static_cast<std::int32_t>(simid_));

  for (const auto& kv : parameters_) {
    table.bindView(kv.first,
                   reader::scripting::Direction::Out,
                   kv.second.first,
                   static_cast<std::size_t>(kv.second.second) * numSimulations_,
                   simid_);
  }

  evaluateSafe(*model, table, "fault material");
}

template class FaultParameterDB<float>;
template class FaultParameterDB<double>;

std::set<std::string> faultProvides(const std::string& fileName) {
  if (fileName.empty()) {
    return {};
  }

  const auto model = ParameterDB::loadModel(fileName);
  return suppliedParameters(*model);
}

OutputRegions::OutputRegions(const std::string& fileName) : fileName_(fileName) {
  if (fileName.empty()) {
    return;
  }
  const auto model = ParameterDB::loadModel(fileName);
  supplied_ = suppliedParameters(*model);
  for (const auto& name : supplied_) {
    if (name != WaveField && name != Surface) {
      logError() << "The output region file" << fileName << "supplies" << name
                 << "; it supplies the region of an output:" << WaveField << "or" << Surface << ".";
    }
  }
}

bool OutputRegions::restricts(const std::string& name) const { return supplied_.contains(name); }

std::vector<bool> OutputRegions::select(const std::string& name,
                                        std::size_t count,
                                        std::size_t corners,
                                        const CornerFunction& corner,
                                        const GroupFunction& group,
                                        const Parameters& parameters) const {
  std::vector<bool> selected(count, true);
  if (!restricts(name)) {
    return selected;
  }

  // the grids it samples, on all ranks, whether one has any of the items or not
  const auto model = ParameterDB::loadModel(fileName_);
  model->loadGrids();
  if (count == 0) {
    return selected;
  }

  // one point per corner of an item, the corners of an item one after the other
  std::vector<double> values(count * corners, 0.0);
  reader::scripting::DataTable table(values.size());
  bindPointSet(
      table,
      [&](std::size_t first, std::size_t pointCount, double* xyz) {
        for (std::size_t i = 0; i < pointCount; ++i) {
          const auto position = corner((first + i) / corners, (first + i) % corners);
          std::copy_n(position.data(), Cell::Dim, xyz + i * Cell::Dim);
        }
      },
      [&](std::size_t first, std::size_t pointCount, std::int32_t* out) {
        for (std::size_t i = 0; i < pointCount; ++i) {
          out[i] = group((first + i) / corners);
        }
      });
  // the parameters of the material the model reads, the same at all corners of an item
  for (const auto& input : model->inputVars()) {
    if (input == "x" || input == "y" || input == "z" || input == "group") {
      continue;
    }
    if (!model::parameterIndexOf(parameters.names, input).has_value()) {
      logError() << "The output region file" << fileName_ << "reads" << input
                 << ", which a region does not have; it reads x, y, z, group and the parameters "
                    "of the materials:"
                 << model::parameterList(parameters.names);
    }
    const auto itemValues = std::make_shared<std::vector<double>>(parameters.values(input));
    table.bindComputedBatch<double>(
        input, [itemValues, corners](std::size_t first, std::size_t pointCount, double* out) {
          for (std::size_t i = 0; i < pointCount; ++i) {
            out[i] = (*itemValues)[(first + i) / corners];
          }
        });
  }
  table.bindView(name, reader::scripting::Direction::Out, values.data());
  evaluateSafe(*model, table, "the output region " + name);

  for (std::size_t item = 0; item < count; ++item) {
    selected[item] = std::any_of(values.begin() + static_cast<std::ptrdiff_t>(item * corners),
                                 values.begin() + static_cast<std::ptrdiff_t>((item + 1) * corners),
                                 [](double value) { return value > 0.0; });
  }
  return selected;
}

DirichletCondition::DirichletCondition(const std::string& fileName,
                                       const std::vector<ConfigId>& configs)
    : fileName_(fileName), configs_(configs), model_(ParameterDB::loadModel(fileName)) {
  // the grids it samples, on all ranks, whether one has a face of the boundary or not
  model_->loadGrids();
}

DirichletCondition::DirichletCondition(DirichletCondition&& other) noexcept = default;

DirichletCondition& DirichletCondition::operator=(DirichletCondition&& other) noexcept = default;

DirichletCondition::~DirichletCondition() = default;

namespace {

/// The terms of the Dirichlet condition of the configuration `config`: map_{to}_{from} and
/// const_{to}, with the quantities of its material.
std::vector<std::string> dirichletTermsOf(ConfigId config) {
  const auto quantities = physics::quantityNamesOf(config);
  std::vector<std::string> terms;
  for (const auto& to : quantities) {
    terms.push_back("const_" + to);
    for (const auto& from : quantities) {
      std::string term = "map_";
      term.append(to).append("_").append(from);
      terms.push_back(std::move(term));
    }
  }
  return terms;
}

} // namespace

struct DirichletCondition::Query {
  /// the model of the configuration, if it is not the one of the file: what a script computes
  /// there
  std::unique_ptr<reader::scripting::DataReader> model;
  reader::scripting::DataTable table{1};
  std::array<double, 3> barycenter{};
  std::int32_t group{0};
  /// the parameters of the material of the cell, as scripts read them
  std::vector<double> parameters;
  /// the terms as the model gives them, or their defaults: A row by row (map_{to}_{from}), b
  std::vector<double> map;
  std::vector<double> offset;
  /// a model supplies numbers, so the frame is stated as one: 0 for global, 1 for face-aligned
  double frame{0.0};
};

template <typename Cfg>
std::unique_ptr<DirichletCondition::Query> DirichletCondition::makeQuery() const {
  // The ghost cell state is an affine function of the interior state, given in
  // global coordinates: q_ghost = A q_inside + b. The entries of A are named
  // map_{to}_{from}, those of b const_{to}, where the quantity names are the
  // ones of the material at hand. Mirroring the x velocity at the ghost cell is
  // therefore map_v1_v1: -1.
  const auto& varNames = model::MaterialOf<Cfg>::Quantities;
  const auto count = varNames.size();

  // in a run of several materials, a script gives the terms of each, and what reads the parameters
  // of each: in this configuration, what it computes there
  const physics::ScriptScope scope(configs_,
                                   physics::knowsAmong(configs_, physics::parameterNamesOf),
                                   physics::knowsAmong(configs_, dirichletTermsOf));
  auto query = std::make_unique<Query>();
  if (const auto* compiled = dynamic_cast<const reader::scripting::CompiledReader*>(model_.get())) {
    auto restricted = scope.restrictProgram(compiled->program(), configIdOf<Cfg>(), fileName_);
    if (restricted.outputs().size() != compiled->program().outputs().size()) {
      query->model =
          std::make_unique<reader::scripting::CompiledReader>(std::move(restricted), nullptr);
    }
  }
  auto& model = query->model != nullptr ? *query->model : *model_;

  // Default: extrapolate
  query->map.assign(count * count, 0.0);
  for (std::size_t i = 0; i < count; ++i) {
    query->map[i * count + i] = 1.0;
  }
  query->offset.assign(count, 0.0);

  // The boundary condition is constant over the face, so it is sampled at the
  // face barycenter.
  auto& table = query->table;
  table.bindViewConst("x", reader::scripting::Direction::In, query->barycenter.data(), 3, 0);
  table.bindViewConst("y", reader::scripting::Direction::In, query->barycenter.data(), 3, 1);
  table.bindViewConst("z", reader::scripting::Direction::In, query->barycenter.data(), 3, 2);
  table.bindViewConst("group", reader::scripting::Direction::In, &query->group);
  table.bindConstant("sim", std::int32_t{0});

  // the parameters of the material the model reads
  const auto parameterNames = model::scriptParameterNames<model::MaterialOf<Cfg>>();
  query->parameters.assign(parameterNames.size(), 0.0);
  for (const auto& input : model.inputVars()) {
    if (input == "x" || input == "y" || input == "z" || input == "group" || input == "sim") {
      continue;
    }
    const auto parameter = model::parameterIndexOf(parameterNames, input);
    if (!parameter.has_value()) {
      logError() << "The boundary condition file reads" << input
                 << ", which a Dirichlet boundary does not have; it reads x, y, z, group, sim and "
                    "the parameters of the material:"
                 << model::parameterList(parameterNames);
    }
    table.bindViewConst(
        input, reader::scripting::Direction::In, query->parameters.data() + parameter.value_or(0));
  }

  const auto supplied = suppliedParameters(model);
  std::unordered_set<std::string> known;

  known.insert("frame");
  if (supplied.contains("frame")) {
    table.bindView("frame", reader::scripting::Direction::Out, &query->frame);
  }
  for (std::size_t i = 0; i < count; ++i) {
    const auto termName = std::string{"const_"} + varNames[i];
    known.insert(termName);
    if (supplied.contains(termName)) {
      table.bindView(termName, reader::scripting::Direction::Out, &query->offset[i]);
    }
  }
  for (std::size_t i = 0; i < count; ++i) {
    for (std::size_t j = 0; j < count; ++j) {
      auto termName = std::string{"map_"};
      termName += varNames[i];
      termName += '_';
      termName += varNames[j];
      known.insert(termName);
      if (supplied.contains(termName)) {
        table.bindView(termName, reader::scripting::Direction::Out, &query->map[i * count + j]);
      }
    }
  }

  for (const auto& termName : supplied) {
    // a term of the material of another configuration of the run is that one's
    if (!known.contains(termName) && scope.keepsOutput(configIdOf<Cfg>(), termName)) {
      std::ostringstream valid;
      for (std::size_t i = 0; i < count; ++i) {
        valid << (i == 0 ? "" : ", ") << varNames[i];
      }
      logError() << "The boundary condition file supplies" << termName
                 << "which is not a term of the boundary condition. Terms are named"
                 << "map_{to}_{from} and const_{to}, where both quantity names are one of:"
                 << valid.str() << ".";
    }
  }
  return query;
}

template <typename Cfg>
BoundaryFrame DirichletCondition::query(const double* barycenter,
                                        int group,
                                        const double* parameters,
                                        Real<Cfg>* mapTermsData,
                                        Real<Cfg>* constantTermsData) const {
  using real = Real<Cfg>;
  if (model_ == nullptr) {
    logError() << "The model of the Dirichlet boundary condition is not initialized.";
  }
  assert(mapTermsData != nullptr);
  assert(constantTermsData != nullptr);

  auto& query = queries_[static_cast<std::size_t>(configIdOf<Cfg>())];
  if (query == nullptr) {
    query = makeQuery<Cfg>();
  }
  std::copy_n(barycenter, Cell::Dim, query->barycenter.data());
  query->group = group;
  std::copy_n(parameters, query->parameters.size(), query->parameters.data());

  evaluateSafe(
      query->model != nullptr ? *query->model : *model_, query->table, "Dirichlet BC data");

  if (query->frame != 0.0 && query->frame != 1.0) {
    logError() << "The boundary condition file supplies a frame of" << query->frame
               << "-- it has to be 0 for a condition stated in global coordinates, or 1 for one "
                  "stated in the face-aligned basis.";
  }

  const auto count = model::MaterialOf<Cfg>::Quantities.size();
  auto mapTerms = init::dirichletMapGlobal<Cfg>::view::create(mapTermsData);
  auto constantTerms = init::dirichletOffsetGlobal<Cfg>::view::create(constantTermsData);
  for (std::size_t i = 0; i < count; ++i) {
    for (std::size_t j = 0; j < count; ++j) {
      mapTerms(i, j) = static_cast<real>(query->map[i * count + j]);
    }
  }
  // The condition does not depend on the simulation index, so every fused
  // simulation gets the same one.
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    for (std::size_t i = 0; i < count; ++i) {
      multisim::multisimWrap<Cfg>(constantTerms, sim, i) = static_cast<real>(query->offset[i]);
    }
  }

  return query->frame == 0.0 ? BoundaryFrame::Global : BoundaryFrame::FaceAligned;
}

#define SEISSOL_CONFIG_INSTANTIATE(Cfg)                                                            \
  template BoundaryFrame DirichletCondition::query<Cfg>(                                           \
      const double*, int, const double*, Real<Cfg>*, Real<Cfg>*) const;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_CONFIG_INSTANTIATE)
#undef SEISSOL_CONFIG_INSTANTIATE

template <typename MaterialT>
std::shared_ptr<QueryGenerator> getBestQueryGenerator(bool useCellHomogenizedMaterial,
                                                      const CellToVertexArray& cellToVertex,
                                                      std::size_t convergenceOrder) {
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
      queryGen = std::make_shared<ElementAverageGenerator>(cellToVertex, convergenceOrder);
    }
  }
  return queryGen;
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_MATERIAL_INSTANTIATE(Cfg)                                                          \
  template std::shared_ptr<QueryGenerator> getBestQueryGenerator<seissol::model::MaterialOf<Cfg>>( \
      bool, const CellToVertexArray&, std::size_t);                                                \
  template std::optional<MaterialSource> materialSourceOf<seissol::model::MaterialOf<Cfg>>(        \
      const std::set<std::string>&);                                                               \
  template class MaterialParameterDB<seissol::model::MaterialOf<Cfg>>;
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_MATERIAL(SEISSOL_MATERIAL_INSTANTIATE)
#undef SEISSOL_MATERIAL_INSTANTIATE
template class MaterialParameterDB<seissol::model::Plasticity>;

} // namespace seissol::initializer
