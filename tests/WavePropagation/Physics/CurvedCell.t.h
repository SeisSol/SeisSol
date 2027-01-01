// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDCELL_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDCELL_T_H_

// What a cell that may be curved carries, and what the kernels make of it.
//
// - A straight-sided cell evaluated at every point carries what it carries as one cell: the
//   metric and the Jacobian determinant at every operator point, the scaled normal at every point
//   of a face.
// - On a curved face, the scaled normal is the outward normal times the surface Jacobian at the
//   point -- here measured by differencing the map.
// - A field that is linear in space is a polynomial on a curved cell of order two, and the
//   volume term of the predictor has to give its derivative exactly. With the metric of one point
//   for the whole cell it does not, so this is what checks that the metric is the one at the
//   point.
// - The corrector of a curved cell (kernels::CurvedSplit, initializer::InterfaceFace): on a
//   straight-sided cell, the split form with the weight applied, and the source term that comes
//   with it, are the strong form; on a curved cell, the split volume term does no work in the
//   energy, and a constant state stays constant where the material varies, in a cell of the highest
//   order the rules integrate exactly as well.
//
// They run for every configuration whose cells may be curved (Curvilinear). What the volume term
// and the faces of a cell lift into is the field, or the extended one of the anelastic solver
// (weightadjusted::Lifted).

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/MassMatrix.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Setup/Variants.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/CurvedSplit.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace curvedcell {

using VectorT = seissol::geometry::CellTransform::VectorEigenT;
using FaceVectorT = seissol::geometry::FaceTransform::FaceVectorT;

inline auto straightVertices() -> std::array<VectorT, Cell::NumVertices> {
  return {VectorT(0.1, 0.2, -0.3),
          VectorT(2.1, 0.0, 0.4),
          VectorT(-0.2, 1.7, 0.1),
          VectorT(0.3, 0.1, 2.2)};
}

/// the cell with every edge bent off the straight line by a few percent of its length
inline auto curvedCell() -> seissol::geometry::IsoparametricTransform {
  const auto vertices = straightVertices();
  constexpr std::array<std::array<std::size_t, 2>, 6> Edges{
      {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
  std::array<VectorT, 6> midpoints{};
  for (std::size_t edge = 0; edge < Edges.size(); ++edge) {
    midpoints[edge] = 0.5 * (vertices[Edges[edge][0]] + vertices[Edges[edge][1]]) +
                      0.06 * VectorT(1.0 - 0.3 * edge, 0.2 * edge - 0.5, 0.1 * edge * edge - 0.4);
  }
  return seissol::geometry::IsoparametricTransform::fromEdgeMidpoints(vertices, midpoints);
}

/// the cell of the order `order` through the nodes of the straight one, each moved by a few percent
/// of the length of its edges, in a direction of its own
inline auto curvedCell(std::size_t order) -> seissol::geometry::IsoparametricTransform {
  const auto straight = seissol::geometry::AffineTransform(straightVertices());
  std::vector<VectorT> nodes;
  for (const auto& node : seissol::geometry::IsoparametricTransform::latticeNodes(order)) {
    const VectorT x = straight.refToSpace(node);
    nodes.emplace_back(x + 0.06 * VectorT(std::sin(1.9 * x(1) + x(2)),
                                          std::sin(2.3 * x(2) - x(0)),
                                          std::cos(1.7 * x(0) + 1.3 * x(1))));
  }
  return {order, nodes};
}

template <typename Cfg>
void straightCell() {
  using real = Real<Cfg>;
  using CurvedCell = initializer::CurvedCell<Cfg>;
  // for what the cell stores in the precision of the configuration
  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-13 : 1e-6;
  const auto cell = seissol::geometry::AffineTransform(straightVertices());
  LocalIntegrationData<Cfg> pointwise{};
  LocalIntegrationData<Cfg> constant{};
  CurvedCell::setGradients(cell, pointwise.referenceGradients);
  CurvedCell::setConstantGradients(
      cell.refToSpaceJacobianInverse(VectorT(Cell::ReferenceBarycenter.data())),
      constant.referenceGradients);
  for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
    for (std::size_t i = 0; i < sizeof(pointwise.referenceGradients[dim]) / sizeof(real); ++i) {
      REQUIRE(pointwise.referenceGradients[dim][i] == constant.referenceGradients[dim][i]);
    }
  }

  // the cell carries 1 / J in its weight and J in its volume term, and its faces the surface
  // Jacobian alone
  CurvedCell::setWeightScale(cell, pointwise.weightScale);
  CurvedCell::setJacobian(cell, pointwise.jacobian);
  const double jacobian = std::abs(cell.determinant());
  for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
    REQUIRE(pointwise.weightScale[point] == doctest::Approx(1.0 / jacobian).epsilon(Tolerance));
    REQUIRE(pointwise.jacobian[point] == doctest::Approx(jacobian).epsilon(Tolerance));
  }

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::AffineFaceTransform face(cell,
                                                      seissol::geometry::ReferenceFaceMap(side));
    const VectorT expected = 2.0 * face.area() * face.faceAlignedBasis()[0].normalized();
    for (const auto& normal : initializer::InterfaceFace<Cfg>::curvedNormals(face)) {
      REQUIRE((normal - expected).norm() <= 1e-13 * expected.norm());
    }
  }
}

template <typename Cfg>
void curvedFace() {
  using CurvedCell = initializer::CurvedCell<Cfg>;
  const auto cell = curvedCell();
  const VectorT center = cell.refToSpace(VectorT(Cell::ReferenceBarycenter.data()));
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::IsoparametricFaceTransform face(
        cell, seissol::geometry::ReferenceFaceMap(side));
    const auto normals = initializer::InterfaceFace<Cfg>::curvedNormals(face);
    LocalIntegrationData<Cfg> local{};
    initializer::InterfaceFace<Cfg>::setNormals(normals, &local.faceNormal[side][0][0]);
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      const VectorT reference = CurvedCell::faceNode(side, node);
      const FaceVectorT point = face.map().cellToFace(reference);
      REQUIRE(cell.refToSpaceJacobian(reference).determinant() > 0);

      // the normal, with the surface Jacobian, by differencing the map of the face
      constexpr double Step = 1e-6;
      const VectorT alongChi = (face.refToSpace(FaceVectorT(point + FaceVectorT(Step, 0))) -
                                face.refToSpace(FaceVectorT(point - FaceVectorT(Step, 0)))) /
                               (2 * Step);
      const VectorT alongTau = (face.refToSpace(FaceVectorT(point + FaceVectorT(0, Step))) -
                                face.refToSpace(FaceVectorT(point - FaceVectorT(0, Step)))) /
                               (2 * Step);
      const VectorT normal = alongChi.cross(alongTau);
      REQUIRE((normals[node] - normal).norm() <= 1e-8 * normal.norm());

      // it points away from the cell
      REQUIRE(normal.dot(face.refToSpace(point) - center) > 0);

      // and the kernels read it component after component
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        REQUIRE(local.faceNormal[side][d][node] == static_cast<Real<Cfg>>(normals[node](d)));
      }
    }
  }
}

/// The values of `quantities` quantities of a field at the quadrature points the initial state is
/// read at, back to the modes of `view`.
template <typename Cfg, typename FieldT, typename ViewT>
void project(const seissol::geometry::CellTransform& cell,
             const FieldT& field,
             std::size_t quantities,
             ViewT& view) {
  using real = Real<Cfg>;
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  const auto rule = seissol::quadrature::simplexRule<Cell::Dim>(Cfg::ConvergenceOrder + 1);
  std::vector<Eigen::VectorXd> values;
  values.reserve(rule.first.size());
  for (const auto& point : rule.first) {
    values.emplace_back(field(cell.refToSpace(VectorT(point.data()))));
  }
  const auto projection =
      init::projectQP<Cfg>::view::create(const_cast<real*>(init::projectQP<Cfg>::Values));
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    for (std::size_t quantity = 0; quantity < quantities; ++quantity) {
      double value = 0;
      for (std::size_t point = 0; point < values.size(); ++point) {
        if (projection.isInRange(mode, point)) {
          value += projection(mode, point) * values[point](quantity);
        }
      }
      view(mode, quantity) = static_cast<real>(value);
    }
  }
}

/// The global matrices of a build that bundles simulations are stored the other way round, and
/// the projection reads them as they are; so this one runs with one simulation alone.
template <typename Cfg>
void linearField() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t NQ = tensor::star<Cfg>::Shape[0][0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  // the field has the degree of the map, which a basis of this order has to hold
  static_assert(Cfg::ConvergenceOrder >= 3, "The basis does not hold a field of degree two.");

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261008);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto cell = curvedCell();
  const auto material = coefficients::configuredMaterial<Material>(rng);

  LocalIntegrationData<Cfg> local{};
  initializer::CurvedCell<Cfg>::setGradients(cell, local.referenceGradients);
  const auto coefficients = seissol::model::getStarCoefficients<Cfg>(material);
  for (std::size_t i = 0; i < coefficients.size(); ++i) {
    for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
      local.materialCoefficients[i][point] = coefficients[i];
    }
  }

  // q(x) = a + B x, quantity by quantity
  Eigen::VectorXd offset(NQ);
  Eigen::MatrixXd slope(NQ, Cell::Dim);
  for (std::size_t quantity = 0; quantity < NQ; ++quantity) {
    offset(quantity) = gauss(rng);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      slope(quantity, d) = gauss(rng);
    }
  }
  const auto field = [&](const VectorT& x) -> Eigen::VectorXd { return offset + slope * x; };

  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
  auto viewI = init::I<Cfg>::view::create(dofs.data());
  project<Cfg>(cell, field, NQ, viewI);
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};

  // (without a source term, whose scalars at the points are zero here)
  Lifted::addVolume(dofs.data(), update.data(), local);

  // what the strong form gives for it: the derivative applied with the star of every
  // direction, which is a constant, with the sign of the term
  Eigen::RowVectorXd constant = Eigen::RowVectorXd::Zero(Columns);
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> data{};
    auto star = init::star<Cfg>::template view<0>::create(data.data());
    seissol::model::getTransposedCoefficientMatrix<Cfg>(material, d, star);
    for (std::size_t row = 0; row < NQ; ++row) {
      for (std::size_t column = 0; column < Columns; ++column) {
        if (star.isInRange(row, column)) {
          constant(column) -= slope(row, d) * star(row, column);
        }
      }
    }
  }
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> expected{};
  auto viewExpected = Lifted::Init::view::create(expected.data());
  project<Cfg>(
      cell,
      [&](const VectorT& /*x*/) -> Eigen::VectorXd { return constant.transpose(); },
      Columns,
      viewExpected);

  auto viewUpdate = Lifted::Init::view::create(update.data());
  const double scale = std::max(1.0, constant.cwiseAbs().maxCoeff());
  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-9 : 1e-5;
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    for (std::size_t quantity = 0; quantity < Columns; ++quantity) {
      REQUIRE(viewUpdate(mode, quantity) ==
              doctest::Approx(viewExpected(mode, quantity)).epsilon(Tolerance).scale(scale));
    }
  }
}

/// A material that varies smoothly in space around `base`, every parameter with a phase of its own.
template <typename MaterialT>
auto smoothMaterial(const MaterialT& base) {
  return [base](const VectorT& x) {
    MaterialT material = base;
    double phase = 0.0;
    for (const auto& [name, member] : MaterialT::ParameterMap) {
      material.*member =
          base.*member * (1.0 + 0.2 * std::sin(0.9 * x(0) - 0.7 * x(1) + 1.1 * x(2) + phase));
      phase += 1.3;
    }
    return material;
  };
}

/// The data the corrector of a cell that may be curved reads, as the setup gives it
/// (initializer::initializeCellLocalMatrices), with the material `materialAt` gives at a position,
/// and every face regular, next to a neighbor of the same material there. `FaceT` is the map of a
/// face of `cell`.
template <typename Cfg, typename FaceT, typename CellT, typename FieldT>
void setupSplitCell(const CellT& cell, const FieldT& materialAt, LocalIntegrationData<Cfg>& local) {
  using CurvedCell = initializer::CurvedCell<Cfg>;
  for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
    const auto material = materialAt(cell.refToSpace(CurvedCell::operatorPoint(point)));
    const auto coefficients = seissol::model::getStarCoefficients<Cfg>(material);
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
      local.materialCoefficients[i][point] = coefficients[i];
    }
    if constexpr (NodalSource<Cfg>) {
      const auto source = seissol::model::getSourceCoefficients<Cfg>(material);
      for (std::size_t i = 0; i < source.size(); ++i) {
        local.sourceCoefficients[i][point] = source[i];
      }
    }
  }
  CurvedCell::setGradients(cell, local.referenceGradients);
  CurvedCell::setWeightScale(cell, local.weightScale);
  CurvedCell::setJacobian(cell, local.jacobian);

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const FaceT face(cell, seissol::geometry::ReferenceFaceMap(side));
    FaceMaterials<Cfg> atFace{};
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      atFace[node] = materialAt(cell.refToSpace(CurvedCell::faceNode(side, node)));
    }
    setInterfaceFace<Cfg>(initializer::InterfaceFace<Cfg>::curvedNormals(face),
                          atFace,
                          atFace,
                          FaceType::Regular,
                          side,
                          local);
  }
}

/// Adds the volume term of a cell in the split form (kernels::CurvedSplit), from the time integral
/// `dofs`, to `buffer`, and the source term that comes with it to `field`.
template <typename Cfg>
void addSplitVolume(const Real<Cfg>* dofs,
                    const LocalIntegrationData<Cfg>& local,
                    Real<Cfg>* buffer,
                    Real<Cfg>* field) {
  kernels::CurvedSplitT<Cfg> split{};
  split.bindGlobals(seissol::Pool<Cfg>::host());
  split.apply(dofs, local, buffer, field);
}

/// The same with the correctors of the faces, for a state that is continuous across every face:
/// the neighbor's trace is then the cell's own, in the neighbor's parametrisation of the face. What
/// such a face lifts is the traction of the cell, into the rows of the momentum.
template <typename Cfg>
void addSplit(const Real<Cfg>* dofs,
              const LocalIntegrationData<Cfg>& local,
              Real<Cfg>* buffer,
              Real<Cfg>* field) {
  addSplitVolume<Cfg>(dofs, local, buffer, field);
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    alignas(Alignment) FaceTraceT<Cfg> own{};
    alignas(Alignment) FaceTraceT<Cfg> across{};
    writeFaceTrace<Cfg>(dofs, side, own.data());
    reflectFaceTrace<Cfg>(own.data(), across.data());
    applyFaceCorrector<Cfg>(own.data(), across.data(), local, side, buffer);
  }
}

/// Fills a time integral with random values, simulation by simulation, its stresses `impedance`
/// times as large as its velocities.
template <typename Cfg>
void randomField(Real<Cfg>* dofs, std::mt19937& rng, double impedance = 1.0) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  auto view = init::I<Cfg>::view::create(dofs);
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    auto field = multisim::simtensor<Cfg>(view, simulation);
    for (std::size_t quantity = 0; quantity < field.shape(1); ++quantity) {
      const double scale = isVelocity<model::MaterialOf<Cfg>>(quantity) ? 1.0 : impedance;
      for (std::size_t mode = 0; mode < field.shape(0); ++mode) {
        field(mode, quantity) = static_cast<Real<Cfg>>(scale * gauss(rng));
      }
    }
  }
}

/// Requires `got` to be `expected`, quantity by quantity against the largest value of the quantity
/// in `scaleOf`; a quantity that is zero there against the smallest of the others, since the
/// quantities of a medium differ by the orders of magnitude of its material.
template <typename Cfg>
void requireColumnsClose(const Real<Cfg>* got,
                         const Real<Cfg>* expected,
                         const Real<Cfg>* scaleOf,
                         double tolerance) {
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t Columns = Lifted::Quantities;
  constexpr std::size_t Basis = Lifted::Basis;
  auto viewGot = Lifted::Init::view::create(got);
  auto viewExpected = Lifted::Init::view::create(expected);
  auto viewScale = Lifted::Init::view::create(scaleOf);
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    auto slicedGot = multisim::simtensor<Cfg>(viewGot, simulation);
    auto slicedExpected = multisim::simtensor<Cfg>(viewExpected, simulation);
    auto slicedScale = multisim::simtensor<Cfg>(viewScale, simulation);
    std::array<double, Columns> scales{};
    double smallest = 0.0;
    for (std::size_t column = 0; column < Columns; ++column) {
      for (std::size_t row = 0; row < Basis; ++row) {
        scales[column] =
            std::max(scales[column], std::abs(static_cast<double>(slicedScale(row, column))));
      }
      if (scales[column] > 0.0 && (smallest == 0.0 || scales[column] < smallest)) {
        smallest = scales[column];
      }
    }
    REQUIRE(smallest > 0.0);
    for (std::size_t column = 0; column < Columns; ++column) {
      const double scale = scales[column] > 0.0 ? scales[column] : smallest;
      for (std::size_t row = 0; row < Basis; ++row) {
        REQUIRE(std::abs(static_cast<double>(slicedGot(row, column)) -
                         static_cast<double>(slicedExpected(row, column))) <= tolerance * scale);
      }
    }
  }
}

/// On a straight-sided cell, the split form is the strong form: its volume term and the traction
/// of the cell its faces lift, through its weight, and its source term are the volume term of the
/// predictor, here with a material that varies inside the cell.
template <typename Cfg>
void splitIsStrongOnStraightCell() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261029);
  const auto cell = seissol::geometry::AffineTransform(straightVertices());
  const auto materialAt = smoothMaterial(coefficients::configuredMaterial<Material>(rng));
  LocalIntegrationData<Cfg> local{};
  setupSplitCell<Cfg, seissol::geometry::AffineFaceTransform>(cell, materialAt, local);

  // The faces add the traction that the impedance makes of a jump of the velocity, here one of
  // rounding: the stresses need the magnitude they have next to such velocities.
  constexpr double Impedance = 1e7;
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
  randomField<Cfg>(dofs.data(), rng, Impedance);

  alignas(Alignment) std::array<real, Lifted::Tensor::size()> expected{};
  Lifted::addVolume(dofs.data(), expected.data(), local);

  // the source term goes to where the weight adds the rest, except in the anelastic solver, which
  // applies it apart from the volume term in either form
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> buffer{};
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> got{};
  addSplit<Cfg>(dofs.data(), local, buffer.data(), got.data());
  weightadjusted::applyWeight<Cfg>(buffer.data(), got.data(), local);

  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-10 : 1e-4;
  requireColumnsClose<Cfg>(got.data(), expected.data(), expected.data(), Tolerance);
}

/// The quantities of the medium itself among those of the operator, which may have the memory
/// variables of a medium with relaxation behind them. Those have no part in the energy balance of
/// the operator: it drives them, but reads none of them.
template <typename Cfg>
constexpr std::size_t QuantitiesOfMedium =
    std::min<std::size_t>(tensor::star<Cfg>::Shape[0][0],
                          seissol::model::totalExtent(model::MaterialOf<Cfg>::PrimaryGroups));

/// The weights of the energy of the medium quantity by quantity, which make every operator without
/// material symmetric: rate p of quantity q gives w_p B_d(q, p) = w_q B_d(p, q). Twice for a shear
/// stress, whose rate is a component of the tensor of the strain rate. Quantities that the operator
/// without material does not connect, those of the solid and of the fluid in a porous medium, have
/// energies of their own.
template <typename Cfg, typename MaterialT>
auto energyPairing(const MaterialT& material) -> std::vector<double> {
  using real = Real<Cfg>;
  constexpr std::size_t NQ = QuantitiesOfMedium<Cfg>;
  std::array<std::array<real, tensor::star<Cfg>::size(0)>, Cell::Dim> data{};
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    auto view = init::star<Cfg>::template view<0>::create(data[d].data());
    seissol::model::getTransposedUnweightedCoefficientMatrix<Cfg>(material, d, view);
  }
  const auto entry = [&](std::size_t d, std::size_t row, std::size_t column) -> double {
    auto view = init::star<Cfg>::template view<0>::create(data[d].data());
    return view.isInRange(row, column) ? static_cast<double>(view(row, column)) : 0.0;
  };
  std::vector<double> pairing(NQ, 0.0);
  for (std::size_t first = 0; first < NQ; ++first) {
    if (pairing[first] == 0.0) {
      pairing[first] = 1.0;
    }
    for (bool changed = true; changed;) {
      changed = false;
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        for (std::size_t q = 0; q < NQ; ++q) {
          for (std::size_t p = 0; p < NQ; ++p) {
            const double forward = entry(d, q, p);
            const double backward = entry(d, p, q);
            if (forward != 0.0 && backward != 0.0 && pairing[q] != 0.0 && pairing[p] == 0.0) {
              pairing[p] = pairing[q] * backward / forward;
              changed = true;
            }
          }
        }
      }
    }
  }
  for (std::size_t q = 0; q < NQ; ++q) {
    REQUIRE(pairing[q] > 0.0);
  }
  return pairing;
}

/// On a curved cell, the two parts of the split volume term cancel in the energy at every point:
/// the field paired with the moments of the term with the weights of the energy gives nothing.
template <typename Cfg>
void splitVolumeDoesNoWork() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t NQ = QuantitiesOfMedium<Cfg>;
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261030);
  const auto cell = curvedCell();
  const auto base = coefficients::configuredMaterial<Material>(rng);
  const auto materialAt = smoothMaterial(base);
  LocalIntegrationData<Cfg> local{};
  setupSplitCell<Cfg, seissol::geometry::IsoparametricFaceTransform>(cell, materialAt, local);
  const auto pairing = energyPairing<Cfg>(base);

  const MassMatrix<Cfg> mass;
  for (std::size_t sample = 0; sample < 3; ++sample) {
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    randomField<Cfg>(dofs.data(), rng);
    alignas(Alignment) std::array<real, Lifted::Tensor::size()> buffer{};
    alignas(Alignment) std::array<real, Lifted::Tensor::size()> field{};
    addSplitVolume<Cfg>(dofs.data(), local, buffer.data(), field.data());

    // the buffer is the inverse mass matrix applied to the moments
    auto viewI = init::I<Cfg>::view::create(dofs.data());
    auto viewBuffer = Lifted::Init::view::create(buffer.data());
    double work = 0.0;
    double size = 0.0;
    for (std::size_t k = 0; k < Basis; ++k) {
      for (std::size_t q = 0; q < NQ; ++q) {
        double moment = 0.0;
        for (std::size_t l = 0; l < Basis; ++l) {
          moment += mass(k, l) * static_cast<double>(viewBuffer(l, q));
        }
        const double term = static_cast<double>(viewI(k, q)) * pairing[q] * moment;
        work += term;
        size += std::abs(term);
      }
    }
    REQUIRE(size > 0.0);
    constexpr double Tolerance = std::is_same_v<real, double> ? 1e-12 : 1e-5;
    REQUIRE(std::abs(work) <= Tolerance * size);
  }
}

/// A constant state stays constant on a curved cell whose material varies: the weak form of the
/// momentum rows against the traction the faces lift. (A source term, which changes such a state,
/// does not go into the buffer.)
template <typename Cfg>
void constantState(const seissol::geometry::IsoparametricTransform& cell) {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261009);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto materialAt = smoothMaterial(coefficients::configuredMaterial<Material>(rng));
  LocalIntegrationData<Cfg> local{};
  setupSplitCell<Cfg, seissol::geometry::IsoparametricFaceTransform>(cell, materialAt, local);

  // as in splitIsStrongOnStraightCell
  constexpr double Impedance = 1e7;
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
  auto viewI = init::I<Cfg>::view::create(dofs.data());
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    auto slicedI = multisim::simtensor<Cfg>(viewI, simulation);
    for (std::size_t quantity = 0; quantity < tensor::star<Cfg>::Shape[0][0]; ++quantity) {
      const double scale = isVelocity<Material>(quantity) ? 1.0 : Impedance;
      const double value = scale * gauss(rng);
      for (std::size_t mode = 0; mode < tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>]; ++mode) {
        const double coefficient = basis_function::constantCoefficient(mode);
        if (coefficient != 0.0) {
          slicedI(mode, quantity) = static_cast<real>(value * coefficient);
        }
      }
    }
  }

  // The size of what cancels: the weak form of the momentum rows alone. The other rows
  // differentiate a constant, which leaves rounding in a basis that does not have it as a function
  // of its own.
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> field{};
  alignas(Alignment) std::array<real, Lifted::Tensor::size()> volumeOnly{};
  addSplitVolume<Cfg>(dofs.data(), local, volumeOnly.data(), field.data());
  auto viewVolume = Lifted::Init::view::create(volumeOnly.data());
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    auto slicedVolume = multisim::simtensor<Cfg>(viewVolume, simulation);
    for (std::size_t quantity = 0; quantity < Lifted::Quantities; ++quantity) {
      if (!isVelocity<Material>(quantity)) {
        for (std::size_t mode = 0; mode < Lifted::Basis; ++mode) {
          slicedVolume(mode, quantity) = 0;
        }
      }
    }
  }

  alignas(Alignment) std::array<real, Lifted::Tensor::size()> buffer{};
  addSplit<Cfg>(dofs.data(), local, buffer.data(), field.data());

  alignas(Alignment) const std::array<real, Lifted::Tensor::size()> zero{};
  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-10 : 1e-4;
  requireColumnsClose<Cfg>(buffer.data(), zero.data(), volumeOnly.data(), Tolerance);
}

} // namespace curvedcell

TEST_CASE_TEMPLATE("A straight-sided cell carries the same geometry at every point" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedcell::straightCell<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A curved face carries its normal and its scale at every node" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedcell::curvedFace<Cfg>();
  }
}

TEST_CASE_TEMPLATE("The volume term differentiates a linear field exactly on a curved cell" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // (a basis of order 2 does not hold what a linear field is on the reference cell)
  if constexpr (Curvilinear<Cfg> && Cfg::NumSimulations == 1 && Cfg::ConvergenceOrder >= 3) {
    curvedcell::linearField<Cfg>();
  }
}

TEST_CASE_TEMPLATE("On a straight-sided cell the split form is the strong form" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedcell::splitIsStrongOnStraightCell<Cfg>();
  }
}

TEST_CASE_TEMPLATE("The split volume term of a curved cell does no work" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg> && Cfg::NumSimulations == 1) {
    curvedcell::splitVolumeDoesNoWork<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A curved cell keeps a constant state constant" * doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedcell::constantState<Cfg>(curvedcell::curvedCell());
    // and so does one of the highest order that the rules integrate exactly
    curvedcell::constantState<Cfg>(
        curvedcell::curvedCell(initializer::exactGeometryOrder(Cfg::ConvergenceOrder)));
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDCELL_T_H_
