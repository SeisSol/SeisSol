// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_INITIALIZER_PARAMETERDB_H_
#define SEISSOL_SRC_INITIALIZER_PARAMETERDB_H_

#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Common/Real.h"
#include "Equations/Datastructures.h"
#include "GeneratedCode/init.h"
#include "Geometry/MeshReader.h"
#include "Geometry/PUMLReader.h"
#include "Initializer/Typedefs.h"
#include "Model/MaterialType.h"
#include "Reader/Scripting/DataReader.h"
#include "Reader/Scripting/DataTable.h"

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef USE_HDF
#include <PUML/PUML.h>
#endif

#include <Eigen/Dense>

namespace seissol::initializer {

class QueryGenerator;

// temporary struct until we have something like a lazy vector/iterator "map" (as in on-demand,
// element-wise function application)
struct CellToVertexArray {
  using CellToVertexFunction = std::function<std::array<Eigen::Vector3d, 4>(size_t)>;
  using CellToGroupFunction = std::function<int(size_t)>;

  CellToVertexArray(size_t size,
                    CellToVertexFunction elementCoordinates,
                    CellToGroupFunction elementGroups);

  size_t size;
  CellToVertexFunction elementCoordinates;
  CellToGroupFunction elementGroups;
  /// The global id of each cell, where the mesh gives it: what the points evaluated in a cell are
  /// identified by across the partition (DataTable::setIdentity()).
  std::function<std::uint64_t(size_t)> elementIds;

  static CellToVertexArray fromMeshReader(const seissol::geometry::MeshReader& meshReader);
#ifdef USE_HDF
  /// The cells of a PUML mesh before PUMLReader::getMesh(), which PUMLReader::read read with
  /// `arrays`, with their vertices in the given (canonical) order rather than in the order of the
  /// mesh file. The array refers to vertexOrders, which therefore has to outlive it.
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               const seissol::geometry::PumlCellArrays& arrays,
               const std::vector<seissol::geometry::VertexOrder>& vertexOrders);
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               const seissol::geometry::PumlCellArrays& arrays,
               std::vector<seissol::geometry::VertexOrder>&& vertexOrders) = delete;
#endif
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups);
  static CellToVertexArray join(std::vector<CellToVertexArray> arrays);
  /// The cells of `array` at `indices`, in that order.
  static CellToVertexArray subset(const CellToVertexArray& array, std::vector<std::size_t> indices);
};

/**
 * The query generator for the material `MaterialT`: if useCellHomogenizedMaterial and the material
 * can be averaged, the average over each cell with the quadrature for the given convergence order;
 * otherwise, the barycenter of each cell.
 */
template <typename MaterialT>
std::shared_ptr<QueryGenerator> getBestQueryGenerator(bool useCellHomogenizedMaterial,
                                                      const CellToVertexArray& cellToVertex,
                                                      std::size_t convergenceOrder);

class QueryGenerator {
  public:
  virtual ~QueryGenerator() = default;
  [[nodiscard]] virtual reader::scripting::DataTable generate() const = 0;
  [[nodiscard]] virtual std::size_t outputPerCell() const { return 1; }
  /// The cells of the points, where they are points of cells: those of cell i are the points
  /// [i * pointsPerCell(), (i + 1) * pointsPerCell()). Data on the mesh is bound by them (the
  /// ids of the cells); null for points on no cell.
  [[nodiscard]] virtual const CellToVertexArray* cells() const { return nullptr; }
  [[nodiscard]] virtual std::size_t pointsPerCell() const { return 1; }
};

class ElementBarycenterGenerator : public QueryGenerator {
  public:
  explicit ElementBarycenterGenerator(CellToVertexArray cellToVertex)
      : cellToVertex_(std::move(cellToVertex)) {}
  [[nodiscard]] reader::scripting::DataTable generate() const override;
  [[nodiscard]] const CellToVertexArray* cells() const override { return &cellToVertex_; }

  private:
  CellToVertexArray cellToVertex_;
};

/// Queries the points of the quadrature for the given convergence order in each cell.
class ElementAverageGenerator : public QueryGenerator {
  public:
  ElementAverageGenerator(CellToVertexArray cellToVertex, std::size_t convergenceOrder);
  [[nodiscard]] reader::scripting::DataTable generate() const override;
  [[nodiscard]] const std::vector<double>& getQuadratureWeights() const {
    return quadratureWeights_;
  };
  [[nodiscard]] const CellToVertexArray* cells() const override { return &cellToVertex_; }
  [[nodiscard]] std::size_t pointsPerCell() const override { return quadraturePoints_.size(); }

  private:
  CellToVertexArray cellToVertex_;
  std::vector<double> quadratureWeights_;
  std::vector<std::array<double, Cell::Dim>> quadraturePoints_;
};

/// Queries the nodes of the plasticity of a configuration in each cell, given in reference
/// coordinates, or only the barycenter if not pointwise.
class PlasticityPointGenerator : public QueryGenerator {
  public:
  PlasticityPointGenerator(CellToVertexArray cellToVertex,
                           std::vector<std::array<double, Cell::Dim>> nodes,
                           bool pointwise = true)
      : cellToVertex_(std::move(cellToVertex)), nodes_(std::move(nodes)), pointwise_(pointwise) {}
  [[nodiscard]] reader::scripting::DataTable generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;
  [[nodiscard]] const CellToVertexArray* cells() const override { return &cellToVertex_; }
  [[nodiscard]] std::size_t pointsPerCell() const override { return outputPerCell(); }

  private:
  CellToVertexArray cellToVertex_;
  std::vector<std::array<double, Cell::Dim>> nodes_;
  bool pointwise_{true};
};

/// The quadrature points of the given fault faces, in the quadrature rule of the configuration
/// `Cfg`.
template <typename Cfg>
class FaultGPGenerator : public QueryGenerator {
  public:
  FaultGPGenerator(const seissol::geometry::MeshReader& meshReader,
                   const std::vector<std::size_t>& faceIDs)
      : meshReader_(meshReader), faceIDs_(faceIDs) {}
  [[nodiscard]] reader::scripting::DataTable generate() const override;

  private:
  const seissol::geometry::MeshReader& meshReader_;
  const std::vector<std::size_t>& faceIDs_;
};

/// What MaterialParameterDB asks a material file for: the parameters of a material of the type
/// `type`, those it needs and those of the others that the file supplies.
struct MaterialSource {
  model::MaterialType type{model::MaterialType::Elastic};
  std::vector<std::string> parameters;
};

/// What MaterialParameterDB<MaterialT> asks a file for that supplies the parameters `supplied`:
/// those of the material itself, or else of an elastic or an acoustic one it can be made of.
/// Nothing if the file gives none of them.
template <typename MaterialT>
std::optional<MaterialSource> materialSourceOf(const std::set<std::string>& supplied);

class ParameterDB {
  public:
  virtual ~ParameterDB() = default;
  virtual void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) = 0;
  static std::unique_ptr<reader::scripting::DataReader> loadModel(const std::string& fileName);
};

/// Reads the data on the mesh that the scripts `files` read (datasets of the kind cells), for the
/// cells `cells` of this rank, into the store the materials bind it from
/// (reader::datafield::sharedCellDataStore()). Collective: every rank calls it with the same files
/// and its own cells, the ghost cells too, before it evaluates the materials of its cells -- some
/// ranks evaluate a configuration, some do not.
void loadCellData(const std::vector<std::string>& files, const CellToVertexArray& cells);

/// Loads the grids that the models `files` sample. Collective: every rank calls it with the same
/// files, before the ranks evaluate them at points that some of them may have none of -- in a run
/// of several configurations, not every rank has cells of each. Loading a grid is collective
/// (expr::internGrids()), and a model evaluated at no points loads none.
void loadGrids(const std::vector<std::string>& files);

template <class T>
class MaterialParameterDB : public ParameterDB {
  public:
  void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) override;
  void setMaterialVector(std::vector<T>* materials) { materials_ = materials; }

  private:
  std::vector<T>* materials_{};
};

/**
 * The parameters of the fault faces of the simulation `simulation` of `numSimulations` fused ones,
 * written into arrays of `T`.
 */
template <typename T>
class FaultParameterDB : public ParameterDB {
  public:
  FaultParameterDB(std::size_t simulation, std::size_t numSimulations)
      : simid_(simulation), numSimulations_(numSimulations) {}
  ~FaultParameterDB() override = default;
  void addParameter(const std::string& parameter, T* memory, unsigned stride = 1) {
    parameters_[parameter] = std::make_pair(memory, stride);
  }
  void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) override;

  private:
  std::size_t simid_;
  std::size_t numSimulations_;
  std::unordered_map<std::string, std::pair<T*, unsigned>> parameters_;
};

/// The parameters a fault parameter file provides.
std::set<std::string> faultProvides(const std::string& fileName);

/// The regions the mesh outputs are restricted to by a model (an easi file, or a script): the
/// output of the wave field writes the cells at one of whose vertices the model gives a positive
/// `wavefield`, the one of the free surface the faces where it gives a positive `surface`. The
/// model reads the position x, y, z, the group of the cell and the parameters of its material.
class OutputRegions {
  public:
  static constexpr const char* WaveField = "wavefield";
  static constexpr const char* Surface = "surface";

  /// The position of corner `corner` of item `item`.
  using CornerFunction = std::function<std::array<double, 3>(std::size_t item, std::size_t corner)>;
  /// The group of item `item`.
  using GroupFunction = std::function<int(std::size_t item)>;

  /// The parameters of the materials of the items: the names of those of the materials of the run
  /// (model::scriptParameterNames), and `values(name)`, the parameter `name` of the material of
  /// the cell of every item, NaN for one whose material has none of that name.
  struct Parameters {
    std::vector<std::string> names;
    std::function<std::vector<double>(const std::string& name)> values;
  };

  OutputRegions() = default;

  /// The regions of the model in `fileName`; none for an empty name. A model that gives anything
  /// else than the regions is an error.
  explicit OutputRegions(const std::string& fileName);

  /// Whether the model restricts the output `name`.
  [[nodiscard]] bool restricts(const std::string& name) const;

  /// Which of `count` items with `corners` corners each lie in the region of the output `name`:
  /// those where it is positive at one of their corners; all if the model does not restrict it. A
  /// model that reads what an item does not have is an error. Collective, as the grids the model
  /// samples are loaded: every rank calls it, also with no items.
  [[nodiscard]] std::vector<bool> select(const std::string& name,
                                         std::size_t count,
                                         std::size_t corners,
                                         const CornerFunction& corner,
                                         const GroupFunction& group,
                                         const Parameters& parameters) const;

  private:
  std::string fileName_;
  std::set<std::string> supplied_;
};

/**
 * The frame the affine boundary condition is stated in. Global is the default; face-aligned
 * lets a condition be stated in terms of the face normal, which a condition that mirrors or
 * fixes a direction needs on a boundary that is not axis-aligned.
 */
enum class BoundaryFrame { Global, FaceAligned };

class DirichletCondition {
  public:
  /// The condition of the file `fileName`, for the configurations `configs` of a run: in each, a
  /// script that compiles gives the terms of its material and what reads its parameters, and leaves
  /// out those of the others (see physics::ScriptScope). Collective, as the grids it samples are
  /// loaded: every rank reads the file, also one without a face of the boundary.
  explicit DirichletCondition(const std::string& fileName,
                              const std::vector<ConfigId>& configs = {});

  DirichletCondition() = default;
  DirichletCondition(const DirichletCondition&) = delete;
  DirichletCondition& operator=(const DirichletCondition&) = delete;
  DirichletCondition(DirichletCondition&& other) noexcept;
  DirichletCondition& operator=(DirichletCondition&& other) noexcept;

  ~DirichletCondition();

  /// Samples the condition at the barycenter of a face of a cell of the configuration `Cfg`, in
  /// the group `group`, whose material has the parameters `parameters` (in the order of
  /// model::scriptParameterNames). Not thread-safe: the queries of a configuration share one table.
  template <typename Cfg>
  [[nodiscard]] BoundaryFrame query(const double* barycenter,
                                    int group,
                                    const double* parameters,
                                    Real<Cfg>* mapTermsData,
                                    Real<Cfg>* constantTermsData) const;

  private:
  struct Query;

  template <typename Cfg>
  std::unique_ptr<Query> makeQuery() const;

  std::string fileName_;
  std::vector<ConfigId> configs_;
  std::unique_ptr<reader::scripting::DataReader> model_;
  /// The table of the queries of a configuration, bound once: a model binds to the columns of a
  /// table, which a table per face would move every time.
  mutable std::map<std::size_t, std::unique_ptr<Query>> queries_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_PARAMETERDB_H_
