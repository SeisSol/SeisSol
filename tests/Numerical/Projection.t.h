// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "doctest.h"

#include "Common/Constants.h"
#include "Common/Real.h"
#include "Config.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Geometry/FaceTransform.h"
#include "IO/Instance/Geometry/Points.h"
#include "IO/Instance/Geometry/Refinement.h"
#include "Numerical/Functions.h"
#include "Numerical/Projection.h"
#include "Solver/MultipleSimulations.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

namespace seissol::unit_test {

using namespace seissol::numerical;
namespace projection = seissol::numerical::projection;

constexpr double Tolerance = 1e-10;
// The nodes of the plastic correction (which the build option PLASTICITY_METHOD chooses) and those
// of the faces, as the code generator ships them.
template <typename Cfg>
std::vector<std::array<double, 3>> cellNodes() {
  const auto nodes = init::vNodes<Cfg>::view::create(init::vNodes<Cfg>::Values);
  std::vector<std::array<double, 3>> points(nodes.shape(0));
  for (std::size_t p = 0; p < points.size(); ++p) {
    for (std::size_t d = 0; d < 3; ++d) {
      points[p][d] = nodes.isInRange(p, d) ? nodes(p, d) : 0.0;
    }
  }
  return points;
}

// For fused simulations, the code generator transposes everything in the `nodal` namespace.
template <typename Cfg, typename ViewT>
double faceEntry(const ViewT& view, std::size_t row, std::size_t column) {
  return multisim::multisimTranspose<Cfg>(
      [&](std::size_t i, std::size_t j) {
        return view.isInRange(i, j) ? static_cast<double>(view(i, j)) : 0.0;
      },
      row,
      column);
}

template <typename Cfg>
std::vector<std::array<double, 2>> faceNodes() {
  const auto nodes = nodal::init::nodes2D<Cfg>::view::create(nodal::init::nodes2D<Cfg>::Values);
  std::vector<std::array<double, 2>> points(nodes.shape(multisim::BasisDim<Cfg>));
  for (std::size_t p = 0; p < points.size(); ++p) {
    for (std::size_t d = 0; d < 2; ++d) {
      points[p][d] = faceEntry<Cfg>(nodes, p, d);
    }
  }
  return points;
}

// The matrices from the values at these nodes to the coefficients of the basis.
template <typename Cfg>
DenseMatrix cellNodalToModal() {
  const auto generated = init::vInv<Cfg>::view::create(init::vInv<Cfg>::Values);
  DenseMatrix matrix(generated.shape(0), generated.shape(1));
  for (std::size_t b = 0; b < matrix.rows(); ++b) {
    for (std::size_t n = 0; n < matrix.cols(); ++n) {
      matrix(b, n) = generated.isInRange(b, n) ? generated(b, n) : 0.0;
    }
  }
  return matrix;
}

template <typename Cfg>
DenseMatrix faceNodalToModal() {
  const auto generated =
      nodal::init::MV2nTo2m<Cfg>::view::create(nodal::init::MV2nTo2m<Cfg>::Values);
  DenseMatrix matrix(generated.shape(0), generated.shape(1));
  for (std::size_t b = 0; b < matrix.rows(); ++b) {
    for (std::size_t n = 0; n < matrix.cols(); ++n) {
      matrix(b, n) = faceEntry<Cfg>(generated, b, n);
    }
  }
  return matrix;
}

using Tet = std::array<std::array<double, 3>, 4>;

//! @brief The reference tetrahedron, i.e. element.vertices[0..3] in reference coordinates.
constexpr Tet ReferenceTet{std::array<double, 3>{0, 0, 0},
                           std::array<double, 3>{1, 0, 0},
                           std::array<double, 3>{0, 1, 0},
                           std::array<double, 3>{0, 0, 1}};

inline std::array<double, 3> midpoint(const std::array<double, 3>& a,
                                      const std::array<double, 3>& b) {
  return {0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])};
}

// Transcriptions of the legacy refinement::DivideTetrahedronBy4 and ...By8. The legacy
// refinement::MeshRefiner passed element.vertices[0..3] as a, b, c, d, so evaluating these on
// ReferenceTet gives the subcells the refined output mesh used to consist of.
inline std::vector<Tet> legacyRefine4(const Tet& in) {
  const auto& [a, b, c, d] = in;
  const auto center = midpoint(midpoint(a, b), midpoint(c, d));
  return {Tet{a, b, c, center}, Tet{a, b, d, center}, Tet{a, c, d, center}, Tet{b, c, d, center}};
}

inline std::vector<Tet> legacyRefine8(const Tet& in) {
  const auto& [a, b, c, d] = in;
  const auto ab = midpoint(a, b);
  const auto ac = midpoint(a, c);
  const auto ad = midpoint(a, d);
  const auto bc = midpoint(b, c);
  const auto bd = midpoint(b, d);
  const auto cd = midpoint(c, d);
  return {Tet{a, ab, ac, ad},
          Tet{b, ab, bc, bd},
          Tet{c, ac, bc, cd},
          Tet{d, ad, bd, cd},
          Tet{ab, ac, ad, bd},
          Tet{ab, ac, bc, bd},
          Tet{ac, ad, bd, cd},
          Tet{ac, bc, bd, cd}};
}

//! @brief Swaps the last two vertices of a negatively oriented tetrahedron, as the tables do.
inline Tet orientedTet(const Tet& in) {
  const std::array<double, 3> u{in[1][0] - in[0][0], in[1][1] - in[0][1], in[1][2] - in[0][2]};
  const std::array<double, 3> v{in[2][0] - in[0][0], in[2][1] - in[0][1], in[2][2] - in[0][2]};
  const std::array<double, 3> w{in[3][0] - in[0][0], in[3][1] - in[0][1], in[3][2] - in[0][2]};
  const auto determinant = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) +
                           u[2] * (v[0] * w[1] - v[1] * w[0]);
  return determinant > 0 ? in : Tet{in[0], in[1], in[3], in[2]};
}

inline Tet subcellVertices(const AffineMap<3, 3>& map) {
  Tet vertices{};
  for (std::size_t d = 0; d < 3; ++d) {
    vertices[0][d] = map.offset[d];
    for (std::size_t j = 0; j < 3; ++j) {
      vertices[j + 1][d] = map.offset[d] + map.matrix[d][j];
    }
  }
  return vertices;
}

inline double signedVolume(const AffineMap<3, 3>& map) {
  const auto& m = map.matrix;
  return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
         m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
         m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

// Compares two tetrahedra as vertex sets, i.e. up to the vertex order inside the cell. All
// coordinates involved are dyadic rationals, so sorting them exactly is safe.
inline void requireSameCell(const Tet& actual, const Tet& expected) {
  auto lhs = actual;
  auto rhs = expected;
  std::ranges::sort(lhs);
  std::ranges::sort(rhs);
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      REQUIRE(lhs[i][d] == AbsApprox(rhs[i][d]).epsilon(Tolerance).delta(Tolerance));
    }
  }
}

inline seissol::numerical::AffineMap<2, 3> faceEmbedding(std::size_t side) {
  const std::array<std::array<double, 2>, 3> corners = {
      std::array<double, 2>{0, 0}, std::array<double, 2>{1, 0}, std::array<double, 2>{0, 1}};
  const seissol::geometry::ReferenceFaceMap faceMap(side);
  std::vector<std::array<double, 3>> vertices;
  for (const auto& chiTau : corners) {
    const auto xez =
        faceMap.faceToCell(seissol::geometry::ReferenceFaceMap::FaceVectorT(chiTau[0], chiTau[1]));
    vertices.push_back(std::array<double, 3>{xez(0), xez(1), xez(2)});
  }
  return seissol::numerical::AffineMap<2, 3>::fromVertices(vertices);
}

// Data at the nodes of a cell or a face are output through the generated matrix from their values
// to the coefficients of the basis, and through what this module computes from the basis. So both
// have to agree about the basis, the order of its functions and the nodes.
template <typename Cfg, std::size_t Dim>
void checkOutputFromNodes(const std::vector<std::array<double, Dim>>& nodes,
                          const DenseMatrix& nodalToModal,
                          const std::vector<std::array<double, Dim>>& points,
                          std::size_t degree) {
  const auto indices = projection::modalIndices<Dim>(Cfg::ConvergenceOrder);
  REQUIRE(nodalToModal.rows() == indices.size());
  REQUIRE(nodalToModal.cols() == nodes.size());

  projection::Spec spec;
  spec.order = Cfg::ConvergenceOrder;
  spec.nodalToModal = std::make_shared<const DenseMatrix>(nodalToModal);
  const auto matrix = projection::build<Dim, Dim>(points, degree, AffineMap<Dim>::identity(), spec);
  REQUIRE(matrix.rows() == points.size());
  REQUIRE(matrix.cols() == nodes.size());

  // the entries come in the precision of the configuration, and there are hundreds of them in a sum
  const double tolerance = std::max(Tolerance, 1e3 * std::numeric_limits<Real<Cfg>>::epsilon());
  for (const auto& index : indices) {
    for (std::size_t p = 0; p < points.size(); ++p) {
      double value = 0;
      for (std::size_t n = 0; n < nodes.size(); ++n) {
        value += matrix(p, n) * functions::dubinerP<Dim>(index, nodes[n]);
      }
      REQUIRE(value == AbsApprox(functions::dubinerP<Dim>(index, points[p])).epsilon(tolerance));
    }
  }
}

TEST_CASE_TEMPLATE("Numerical/Projection: values at the generated nodes give the function",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr int Degree = 3;
  SUBCASE("in a cell") {
    checkOutputFromNodes<Cfg, 3>(cellNodes<Cfg>(),
                                 cellNodalToModal<Cfg>(),
                                 io::instance::geometry::pointsTetrahedron(Degree),
                                 Degree);
  }
  SUBCASE("on a face") {
    checkOutputFromNodes<Cfg, 2>(faceNodes<Cfg>(),
                                 faceNodalToModal<Cfg>(),
                                 io::instance::geometry::pointsTriangle(Degree),
                                 Degree);
  }
}

TEST_CASE_TEMPLATE("Numerical/Projection: L2 projection reproduces interpolation when exact",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // If the target space contains the source space, the L2 projection and the pointwise evaluation
  // have to agree -- this exercises the quadrature, the mass matrix and the Vandermonde inversion
  // in one go.
  const auto degree = Cfg::ConvergenceOrder - 1;
  const auto points = io::instance::geometry::pointsTetrahedron(static_cast<int>(degree));

  AffineMap<3, 3> subcell;
  subcell.offset = {0.25, 0.125, 0.5};
  subcell.matrix = {{{0.5, 0, 0}, {0, 0.5, 0}, {0, 0, 0.5}}};

  projection::Spec interpolate;
  interpolate.order = Cfg::ConvergenceOrder;
  auto project = interpolate;
  project.target = projection::Target::Project;

  const auto a = projection::build<3, 3>(points, degree, subcell, interpolate);
  const auto b = projection::build<3, 3>(points, degree, subcell, project);

  REQUIRE(a.rows() == b.rows());
  REQUIRE(a.cols() == b.cols());

  // the values of the basis functions grow with the order: at 16, they reach a million
  double largest = 0;
  for (std::size_t r = 0; r < a.rows(); ++r) {
    for (std::size_t c = 0; c < a.cols(); ++c) {
      largest = std::max(largest, std::abs(a(r, c)));
    }
  }
  const double tolerance = std::max(1e-9, 1e-12 * largest);
  for (std::size_t r = 0; r < a.rows(); ++r) {
    for (std::size_t c = 0; c < a.cols(); ++c) {
      REQUIRE(b(r, c) == AbsApprox(a(r, c)).epsilon(tolerance).delta(1e-9));
    }
  }
}

TEST_CASE_TEMPLATE("Numerical/Projection: derivatives match finite differences",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr std::size_t Degree = 2;
  const auto points = io::instance::geometry::pointsTetrahedron(Degree);

  AffineMap<3, 3> subcell;
  subcell.offset = {0.1, 0.2, 0.05};
  subcell.matrix = {{{0.25, 0.125, 0}, {0, 0.25, 0.0625}, {0, 0, 0.25}}};

  projection::Spec spec;
  spec.order = Cfg::ConvergenceOrder;

  const double h = 1e-5;
  for (std::size_t direction = 0; direction < Cell::Dim; ++direction) {
    auto derivativeSpec = spec;
    derivativeSpec.derivative = direction;
    const auto derivative = projection::build<3, 3>(points, Degree, subcell, derivativeSpec);

    auto plus = subcell;
    auto minus = subcell;
    plus.offset[direction] += h;
    minus.offset[direction] -= h;
    const auto valuePlus = projection::build<3, 3>(points, Degree, plus, spec);
    const auto valueMinus = projection::build<3, 3>(points, Degree, minus, spec);

    for (std::size_t r = 0; r < derivative.rows(); ++r) {
      for (std::size_t c = 0; c < derivative.cols(); ++c) {
        const auto finiteDifference = (valuePlus(r, c) - valueMinus(r, c)) / (2 * h);
        REQUIRE(derivative(r, c) == AbsApprox(finiteDifference).epsilon(1e-5).delta(1e-5));
      }
    }
  }
}

TEST_CASE_TEMPLATE("Numerical/Projection: the table matches build() in the generated layout",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr std::size_t Degree = 3;
  const auto points = io::instance::geometry::pointsTetrahedron(Degree);

  auto subcells = io::instance::geometry::unrefined<3>();
  subcells =
      io::instance::geometry::subdivideMaps(subcells, io::instance::geometry::TetrahedronRefine4);

  const auto index = tensor::collvv<Cfg>::index(Cfg::ConvergenceOrder, Degree);
  const std::size_t stride =
      tensor::collvv<Cfg>::Size[index] / tensor::collvv<Cfg>::Shape[index][1];
  REQUIRE(stride >= points.size());

  projection::Spec spec;
  spec.order = Cfg::ConvergenceOrder;
  const projection::Table<3, 3, Real<Cfg>> table(subcells, points, Degree, stride, spec);
  REQUIRE(table.subcellCount() == subcells.size());

  for (std::size_t subcell = 0; subcell < subcells.size(); ++subcell) {
    const auto reference = projection::build<3, 3>(points, Degree, subcells[subcell], spec);
    REQUIRE(table.size() == subcells.size() * stride * reference.cols());
    const auto* stored = table(subcell);
    for (std::size_t p = 0; p < reference.rows(); ++p) {
      for (std::size_t b = 0; b < reference.cols(); ++b) {
        REQUIRE(
            stored[p + b * stride] ==
            AbsApprox(static_cast<Real<Cfg>>(reference(p, b))).epsilon(Tolerance).delta(Tolerance));
      }
    }
  }
}

TEST_CASE("Numerical/Projection: subcells tile the reference cell without inverting") {
  // The union of the subcell volumes has to be the reference cell. Note that the volumes are
  // summed signed on purpose: an inverted subcell would still tile the reference cell, but it
  // would be written out as a tetrahedron with a negative Jacobian.
  for (const auto& refine :
       {io::instance::geometry::TetrahedronRefine4, io::instance::geometry::TetrahedronRefine8}) {
    const auto subcells =
        io::instance::geometry::subdivideMaps(io::instance::geometry::unrefined<3>(), refine);
    double total = 0;
    for (const auto& subcell : subcells) {
      REQUIRE(signedVolume(subcell) > Tolerance);
      total += signedVolume(subcell);
    }
    REQUIRE(total == AbsApprox(1.0).epsilon(Tolerance).delta(Tolerance));
  }

  const auto faceRefine = io::instance::geometry::subdivideMaps(
      io::instance::geometry::unrefined<2>(), io::instance::geometry::TriangleRefine4);
  double area = 0;
  for (const auto& subcell : faceRefine) {
    const auto& m = subcell.matrix;
    const auto subarea = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    REQUIRE(subarea > Tolerance);
    area += subarea;
  }
  REQUIRE(area == AbsApprox(1.0).epsilon(Tolerance).delta(Tolerance));
}

// The subdivision tables have to be read in the vertex order of the reference simplex that
// AffineMap::fromVertices reconstructs from -- not in the (rotated) vertex order of the legacy
// refinement::Tetrahedron::unitTetrahedron(). Getting that wrong is invisible in the volumes:
// the relabeling is an even permutation, so the subcells still tile the reference cell, they
// just pick a different diagonal of the inner octahedron.
TEST_CASE("Numerical/Projection: tetrahedron subdivisions match the legacy refiner") {
  const auto check = [](const std::vector<AffineMap<3, 3>>& subcells,
                        const std::vector<Tet>& legacy) {
    REQUIRE(subcells.size() == legacy.size());
    for (std::size_t i = 0; i < subcells.size(); ++i) {
      requireSameCell(subcellVertices(subcells[i]), legacy[i]);
    }
  };

  const auto refine4 = io::instance::geometry::subdivideMaps(
      io::instance::geometry::unrefined<3>(), io::instance::geometry::TetrahedronRefine4);
  check(refine4, legacyRefine4(ReferenceTet));

  const auto refine8 = io::instance::geometry::subdivideMaps(
      io::instance::geometry::unrefined<3>(), io::instance::geometry::TetrahedronRefine8);
  check(refine8, legacyRefine8(ReferenceTet));

  // refinement::DivideTetrahedronBy32 divided by 8 first and split each of those subcells by
  // its center point afterwards, in the ordering 4*i + j. The center split enumerates the four
  // faces of the cell it subdivides, so it depends on that cell's vertex order: for the four
  // outer subcells the legacy By8 table had inverted, reorienting them swaps the first two of
  // the four cells the split produces. That is unavoidable -- no odd permutation leaves the
  // enumeration fixed -- and it only renumbers cells within a block of four; the resulting set
  // of 32 cells is the legacy one either way.
  std::vector<Tet> legacy32;
  for (const auto& outer : legacyRefine8(ReferenceTet)) {
    for (const auto& inner : legacyRefine4(orientedTet(outer))) {
      legacy32.push_back(inner);
    }
  }
  const auto refine32 =
      io::instance::geometry::subdivideMaps(refine8, io::instance::geometry::TetrahedronRefine4);
  check(refine32, legacy32);
}

TEST_CASE("Numerical/Projection: face embedding is consistent with ReferenceFaceMap") {
  const auto points = io::instance::geometry::pointsTriangle(4);
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const auto embedding = faceEmbedding(side);
    const seissol::geometry::ReferenceFaceMap faceMap(side);
    for (const auto& point : points) {
      const auto expected =
          faceMap.faceToCell(seissol::geometry::ReferenceFaceMap::FaceVectorT(point[0], point[1]));
      const auto actual = embedding(point);
      for (std::size_t d = 0; d < 3; ++d) {
        REQUIRE(actual[d] == AbsApprox(expected(d)).epsilon(Tolerance).delta(Tolerance));
      }
    }
  }
}

} // namespace seissol::unit_test
