// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_SIMULATION_PARAMETERDB_H_
#define SEISSOL_SRC_SIMULATION_PARAMETERDB_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Memory/Typedefs.h"
#include "GeneratedCode/init.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "easi/Query.h"
#include "easi/ResultAdapter.h"

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef USE_HDF
#include <PUML/PUML.h>
#endif

#include <Eigen/Dense>

namespace easi {
class Component;
} // namespace easi

namespace seissol::initializer {
constexpr auto NumQuadpoints = ConvergenceOrder * ConvergenceOrder * ConvergenceOrder;

class QueryGenerator;

// temporary struct until we have something like a lazy vector/iterator "map" (as in on-demand,
// element-wise function application)
struct CellToVertexArray {
  using CellToVertexFunction = std::function<std::array<Eigen::Vector3d, 4>(size_t)>;
  using CellToGroupFunction = std::function<int(size_t)>;
  using CellToTransformFunction =
      std::function<std::unique_ptr<seissol::geometry::CellTransform>(size_t)>;

  /// `elementTransform` maps the reference cell onto a cell; left out, the cell is the
  /// straight-sided one through its vertices
  CellToVertexArray(size_t size,
                    const CellToVertexFunction& elementCoordinates,
                    const CellToGroupFunction& elementGroups,
                    const CellToTransformFunction& elementTransform = {});

  size_t size;
  CellToVertexFunction elementCoordinates;
  CellToGroupFunction elementGroups;
  /// what is sampled inside a cell is sampled through this map, which is curved where the cell is
  CellToTransformFunction elementTransform;

  static CellToVertexArray fromMeshReader(const seissol::geometry::MeshReader& meshReader);
#ifdef USE_HDF
  /// The cells of a PUML mesh before PUMLReader::getMesh(), with their vertices in the given
  /// (canonical) order rather than in the order of the mesh file, and curved where the file gives
  /// them nodes of a higher order and the build has curved cells. The array refers to the mesh and
  /// to vertexOrders, which therefore have to outlive it.
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               const std::vector<seissol::geometry::VertexOrder>& vertexOrders);
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               std::vector<seissol::geometry::VertexOrder>&& vertexOrders) = delete;
#endif
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups);
  /// The same for cells that may be curved: where `order` is above one, a cell maps through its
  /// `nodes` on the lattice of that order (see geometry::MeshReader::cellNodes). The array refers
  /// to the vectors, which therefore have to outlive it.
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups,
                  std::size_t order,
                  const std::vector<std::vector<CoordinateT>>& nodes);
  static CellToVertexArray join(std::vector<CellToVertexArray> arrays);
};

std::shared_ptr<QueryGenerator> getBestQueryGenerator(bool useCellHomogenizedMaterial,
                                                      const CellToVertexArray& cellToVertex);

class QueryGenerator {
  public:
  virtual ~QueryGenerator() = default;
  [[nodiscard]] virtual easi::Query generate() const = 0;
  [[nodiscard]] virtual std::size_t outputPerCell() const { return 1; }
};

class ElementBarycenterGenerator : public QueryGenerator {
  public:
  explicit ElementBarycenterGenerator(const CellToVertexArray& cellToVertex)
      : cellToVertex_(cellToVertex) {}
  [[nodiscard]] easi::Query generate() const override;

  private:
  CellToVertexArray cellToVertex_;
};

class ElementAverageGenerator : public QueryGenerator {
  public:
  explicit ElementAverageGenerator(const CellToVertexArray& cellToVertex);
  [[nodiscard]] easi::Query generate() const override;
  [[nodiscard]] const std::array<double, NumQuadpoints>& getQuadratureWeights() const {
    return quadratureWeights_;
  };

  private:
  CellToVertexArray cellToVertex_;
  std::array<double, NumQuadpoints> quadratureWeights_{};
  std::array<std::array<double, 3>, NumQuadpoints> quadraturePoints_{};
};

// samples at the nodal points of the volume basis (vNodes); with pointwise
// disabled, it falls back to a single sample at the element barycenter
class NodalPointGenerator : public QueryGenerator {
  public:
  //! The points, in the coordinates of the reference tetrahedron. The
  //! generated tensors are stored compressed, so the coordinates come through
  //! an accessor that knows the layout rather than as a raw array.
  struct PointSet {
    std::function<std::array<double, Cell::Dim>(std::size_t)> point;
    std::size_t count{0};
  };

  //! The set the plastic strain lives on (@c vNodes ).
  static PointSet plasticityPoints();
  //! The set the material is sampled at (@c materialNodes ): the points of a quadrature
  //! rule, all of them inside the cell.
  static PointSet materialPoints();
  //! The material at the points the plastic strain lives on: those points, pulled into the cell
  //! by InwardPull, since some sets have points on the faces and at the vertices.
  static PointSet plasticityMaterialPoints();
  //! Whether two sets are the same points, in the same order.
  static bool samePoints(const PointSet& first, const PointSet& second);

  explicit NodalPointGenerator(const CellToVertexArray& cellToVertex, bool pointwise = true)
      : NodalPointGenerator(cellToVertex, plasticityPoints(), pointwise) {}
  NodalPointGenerator(const CellToVertexArray& cellToVertex,
                      const PointSet& points,
                      bool pointwise = true)
      : cellToVertex_(cellToVertex), points_(points), pointwise_(pointwise) {}
  [[nodiscard]] easi::Query generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;

  private:
  CellToVertexArray cellToVertex_;
  PointSet points_;
  bool pointwise_{true};
};

/// How far a point on a face of a cell is pulled into the cell before the material is queried
/// there, as a fraction of the way to the barycentre of the cell. A point on a face of the mesh
/// lies on the boundary between two cells, and which side easi answers with there is a matter of
/// convention and of rounding, not of the cell -- where the material jumps across the face, a
/// layer boundary the mesh follows, say. Pulled inside, the point reads the material of the cell it
/// is asked for, which is what each side of the face sees, while a smooth material moves by far
/// less than the discretization sees.
constexpr double InwardPull = 1e-6;

// samples the four faces of every cell at the given points of the reference face, each pulled
// into the cell by InwardPull; per cell, the points of face 0 come first, then those of face 1,
// and so on
class FacePointGenerator : public QueryGenerator {
  public:
  //! The points, in the coordinates of the reference face.
  struct PointSet {
    std::function<std::array<double, Face::Dim>(std::size_t)> point;
    std::size_t count{0};
  };

  //! The points the flux of a face is integrated at (@c faceQuadPoints ).
  static PointSet fluxPoints();
  //! Where point @p i of @p points on face @p side of the reference cell lies in that cell, pulled
  //! into it by InwardPull: the point the material is asked at, before the cell is mapped to space.
  static std::array<double, Cell::Dim>
      referencePoint(const PointSet& points, std::size_t side, std::size_t i);

  FacePointGenerator(const CellToVertexArray& cellToVertex, const PointSet& points)
      : cellToVertex_(cellToVertex), points_(points) {}
  [[nodiscard]] easi::Query generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;

  private:
  CellToVertexArray cellToVertex_;
  PointSet points_;
};

// samples points given in space, each with the group of the cell it is asked for
class PointListGenerator : public QueryGenerator {
  public:
  PointListGenerator(std::vector<Eigen::Vector3d> points, std::vector<int> groups)
      : points_(std::move(points)), groups_(std::move(groups)) {}
  [[nodiscard]] easi::Query generate() const override;

  private:
  std::vector<Eigen::Vector3d> points_;
  std::vector<int> groups_;
};

// samples both sides of every fault face of the mesh at the points of the fault rule: per fault
// face, in the order of MeshReader::getFault(), the points on its plus side, then the same points
// on its minus side, each pulled by InwardPull into the cell of that side and asked for with the
// group of that cell, which may be a ghost cell
class FaultSidesGenerator : public QueryGenerator {
  public:
  explicit FaultSidesGenerator(const seissol::geometry::MeshReader& meshReader)
      : meshReader_(meshReader) {}
  [[nodiscard]] easi::Query generate() const override;

  //! how many points one side of a fault face is sampled at
  static std::size_t pointsPerSide();

  private:
  const seissol::geometry::MeshReader& meshReader_;
};

class FaultBarycenterGenerator : public QueryGenerator {
  public:
  FaultBarycenterGenerator(const seissol::geometry::MeshReader& meshReader,
                           std::size_t numberOfPoints)
      : meshReader_(meshReader), numberOfPoints_(numberOfPoints) {}
  [[nodiscard]] easi::Query generate() const override;

  private:
  const seissol::geometry::MeshReader& meshReader_;
  std::size_t numberOfPoints_;
};

class FaultGPGenerator : public QueryGenerator {
  public:
  FaultGPGenerator(const seissol::geometry::MeshReader& meshReader,
                   const std::vector<std::size_t>& faceIDs)
      : meshReader_(meshReader), faceIDs_(faceIDs) {}
  [[nodiscard]] easi::Query generate() const override;

  private:
  const seissol::geometry::MeshReader& meshReader_;
  const std::vector<std::size_t>& faceIDs_;
};

class ParameterDB {
  public:
  virtual ~ParameterDB() = default;
  virtual void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) = 0;
  static easi::Component* loadModel(const std::string& fileName);
};

template <class T>
class MaterialParameterDB : public ParameterDB {
  public:
  void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) override;
  void setMaterialVector(std::vector<T>* materials) { materials_ = materials; }

  private:
  std::vector<T>* materials_{};
};

class FaultParameterDB : public ParameterDB {
  public:
  explicit FaultParameterDB(std::size_t simulation) : simid_(simulation) {}
  ~FaultParameterDB() override = default;
  void addParameter(const std::string& parameter, real* memory, unsigned stride = 1) {
    parameters_[parameter] = std::make_pair(memory, stride);
  }
  void evaluateModel(const std::string& fileName, const QueryGenerator& queryGen) override;
  static std::set<std::string> faultProvides(const std::string& fileName);

  private:
  std::size_t simid_;
  std::unordered_map<std::string, std::pair<real*, unsigned>> parameters_;
};

/**
 * The frame the affine boundary condition is stated in. Global is the default; face-aligned
 * lets a condition be stated in terms of the face normal, which a condition that mirrors or
 * fixes a direction needs on a boundary that is not axis-aligned.
 */
enum class BoundaryFrame { Global, FaceAligned };

class DirichletCondition {
  public:
  explicit DirichletCondition(const std::string& fileName);

  DirichletCondition() : model_(nullptr) {};
  DirichletCondition(const DirichletCondition&) = delete;
  DirichletCondition& operator=(const DirichletCondition&) = delete;
  DirichletCondition(DirichletCondition&& other) noexcept;
  DirichletCondition& operator=(DirichletCondition&& other) noexcept;

  ~DirichletCondition();

  [[nodiscard]] BoundaryFrame
      query(const double* barycenter, real* mapTermsData, real* constantTermsData) const;

  private:
  easi::Component* model_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_SIMULATION_PARAMETERDB_H_
