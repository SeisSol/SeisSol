// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDBOUNDARY_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDBOUNDARY_T_H_

// The boundary conditions that make a state outside of a cell, on a face that may be curved.
//
// - What such a face keeps of a condition that is an affine map of the state inside
//   (initializer::ExteriorFace): at every point, against the condition applied to a state there,
//   whose tensors are turned into the coordinates of the face and back.
// - The state at the face under the pressure of a displaced surface.
// - What the kernels add to the flux: for an affine condition, and for a state that is given at the
//   points, what the corrector of the face adds for a neighbor that has the state outside.
// - How the displaced surface moves: the series of kernel::fsgKernel at every node of the face,
//   along the normal there.
// - The integral of the square of its normal displacement (writer::SurfaceQuadrature).
//
// They run for every configuration whose cells may be curved (Curvilinear).

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "CurvedCell.t.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "InterfaceVariables.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Output/SurfaceQuadrature.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/InterfaceFlux.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Setup/ExteriorFace.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#include <yateto.h>

namespace seissol::unit_test {

namespace curvedboundary {

using curvedcell::FaceVectorT;
using curvedcell::VectorT;
using initializer::BoundaryFrame;

/// The size of the stresses next to velocities of the size one.
constexpr double Impedance = 1e7;

template <typename Cfg>
constexpr bool SinglePrecision = std::is_same_v<Real<Cfg>, float>;

/// The quantities of the Riemann problem of the configuration `Cfg`, which a state outside has.
template <typename Cfg>
constexpr std::size_t StateQuantities = initializer::ExteriorFace<Cfg>::Quantities;

template <typename Cfg>
using ConditionT = initializer::ExteriorFace<Cfg>::Condition;

/// The size of every quantity in the tests.
template <typename Cfg>
Eigen::VectorXd sizes() {
  Eigen::VectorXd size(StateQuantities<Cfg>);
  for (std::size_t quantity = 0; quantity < StateQuantities<Cfg>; ++quantity) {
    size(quantity) = isVelocity<model::MaterialOf<Cfg>>(quantity) ? 1.0 : Impedance;
  }
  return size;
}

template <typename Cfg>
Eigen::VectorXd randomState(std::mt19937& rng) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::VectorXd state = sizes<Cfg>();
  for (Eigen::Index quantity = 0; quantity < state.size(); ++quantity) {
    state(quantity) *= gauss(rng);
  }
  return state;
}

/// A condition stated in the coordinates `frame` that mixes all quantities.
template <typename Cfg>
ConditionT<Cfg> randomCondition(BoundaryFrame frame, std::mt19937& rng) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto size = sizes<Cfg>();
  ConditionT<Cfg> condition{.frame = frame};
  for (Eigen::Index i = 0; i < size.size(); ++i) {
    for (Eigen::Index j = 0; j < size.size(); ++j) {
      condition.map(i, j) = gauss(rng) * size(i) / size(j);
    }
    for (Eigen::Index sim = 0; sim < condition.offset.cols(); ++sim) {
      condition.offset(i, sim) = gauss(rng) * size(i);
    }
  }
  return condition;
}

/// The state `state` with its tensors turned by the rotation `rotation`: from the coordinates of
/// its columns into the global ones.
template <typename MaterialT>
Eigen::VectorXd turned(const Eigen::VectorXd& state, const Eigen::Matrix3d& rotation) {
  Eigen::VectorXd result = state;
  Eigen::Index velocity = 1;
  if (!model::InterfaceVariables<MaterialT>::Fluid) {
    Eigen::Matrix3d stress;
    stress << state(0), state(3), state(5), //
        state(3), state(1), state(4),       //
        state(5), state(4), state(2);
    const Eigen::Matrix3d there = rotation * stress * rotation.transpose();
    result.head<6>() << there(0, 0), there(1, 1), there(2, 2), there(0, 1), there(1, 2),
        there(0, 2);
    velocity = 6;
  }
  result.segment<3>(velocity) = rotation * state.segment<3>(velocity);
  if (model::InterfaceVariables<MaterialT>::Porous) {
    result.segment<3>(10) = rotation * state.segment<3>(10);
  }
  return result;
}

/// The unit coordinates of the face at one of its points, column by column.
inline Eigen::Matrix3d unitFrame(const seissol::geometry::FaceTransform& face,
                                 const FaceVectorT& point) {
  const auto basis = face.faceAlignedBasis(point);
  Eigen::Matrix3d frame;
  for (int i = 0; i < 3; ++i) {
    frame.col(i) = basis[i].normalized();
  }
  return frame;
}

/// The variables of the state outside that a face keeps the condition `exterior` for, at the point
/// `node`, where the state of the cell is `state`.
template <typename Cfg>
auto exteriorVariables(ExteriorState<Cfg>& exterior,
                       std::size_t node,
                       std::size_t simulation,
                       const Eigen::VectorXd& state) {
  using Variables = model::InterfaceVariables<model::MaterialOf<Cfg>>;
  auto map = init::exteriorMap<Cfg>::view::create(exterior.map);
  auto offset = init::exteriorOffset<Cfg>::view::create(exterior.offset);
  typename Variables::Vector variables = Variables::Vector::Zero();
  for (std::size_t k = 0; k < Variables::Count; ++k) {
    variables(k) = multisim::multisimWrap<Cfg>(offset, simulation, node, k);
    for (std::size_t quantity = 0; quantity < StateQuantities<Cfg>; ++quantity) {
      variables(k) += static_cast<double>(map(node, quantity, k)) * state(quantity);
    }
  }
  return variables;
}

/// Requires two sets of variables at a point with the scaled normal `normal` to agree, those like a
/// traction to the size of the stresses.
template <typename MaterialT, typename VectorT1, typename VectorT2>
void requireVariablesClose(const VectorT1& got,
                           const VectorT2& expected,
                           double scaleOfNormal,
                           double tolerance) {
  constexpr auto Pairs = model::InterfaceVariables<MaterialT>::Pairs;
  const double scale = std::max(1.0, scaleOfNormal);
  CAPTURE(got.transpose());
  CAPTURE(expected.transpose());
  REQUIRE((got - expected).template head<Pairs>().norm() <= tolerance * scale * Impedance);
  REQUIRE((got - expected).template tail<Pairs>().norm() <= tolerance * scale);
}

/// The condition that a face keeps at its points is the one stated, in the global coordinates and
/// in those of the face there.
template <typename Cfg>
void conditionAtThePoints() {
  using MaterialT = model::MaterialOf<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261224);
  const auto cell = curvedcell::curvedCell();
  constexpr double Tolerance = SinglePrecision<Cfg> ? 1e-4 : 1e-11;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::IsoparametricFaceTransform face(
        cell, seissol::geometry::ReferenceFaceMap(side));
    for (const auto frame : {BoundaryFrame::Global, BoundaryFrame::FaceAligned}) {
      const auto condition = randomCondition<Cfg>(frame, rng);
      ExteriorState<Cfg> exterior{};
      initializer::ExteriorFace<Cfg>::set(face, condition, exterior);
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        const auto point = initializer::CurvedCell<Cfg>::facePoint(node);
        const Eigen::Vector3d normal = face.normal(point);
        const auto state = randomState<Cfg>(rng);
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          Eigen::VectorXd outside;
          if (frame == BoundaryFrame::Global) {
            outside = condition.map * state + condition.offset.col(sim);
          } else {
            const auto rotation = unitFrame(face, point);
            outside =
                turned<MaterialT>(condition.map * turned<MaterialT>(state, rotation.transpose()) +
                                      condition.offset.col(sim),
                                  rotation);
          }
          requireVariablesClose<MaterialT>(
              exteriorVariables<Cfg>(exterior, node, sim, state),
              interfacefluxtest::variablesOf<MaterialT>(outside, normal),
              normal.norm(),
              Tolerance);
        }
      }
    }
  }
}

/// Under the pressure p of a displaced surface, the normal stress at the face is -p, and the
/// velocity there follows along the wave that leaves the cell. (The free surface with gravity is
/// one of a medium without shear.)
template <typename Cfg>
void stateUnderPressure() {
  using MaterialT = model::MaterialOf<Cfg>;
  using Variables = model::InterfaceVariables<MaterialT>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261225);
  const auto material = coefficients::configuredMaterial<MaterialT>(rng);
  const double impedance =
      std::sqrt(material.getDensity() * (material.getLambdaBar() + 2 * material.getMuBar()));
  const double pressure = 0.3 * Impedance;
  const auto cell = curvedcell::curvedCell();
  constexpr double Tolerance = SinglePrecision<Cfg> ? 1e-4 : 1e-10;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::IsoparametricFaceTransform face(
        cell, seissol::geometry::ReferenceFaceMap(side));
    // a condition whose constant part has the weight that the pressure has
    auto condition = initializer::ExteriorFace<Cfg>::gravity();
    condition.offset *= -2 * pressure;
    ExteriorState<Cfg> exterior{};
    initializer::ExteriorFace<Cfg>::set(face, condition, exterior);
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      const Eigen::Vector3d normal = face.normal(initializer::CurvedCell<Cfg>::facePoint(node));
      const auto state = randomState<Cfg>(rng);
      const auto own = interfacefluxtest::variablesOf<MaterialT>(state, normal);
      const typename Variables::Matrix ownPart =
          model::boundaryInterfaceState(material, normal, FaceType::FreeSurfaceGravity);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        const typename Variables::Vector atFace =
            ownPart * own + (Variables::Matrix::Identity() - ownPart) *
                                exteriorVariables<Cfg>(exterior, node, sim, state);
        // the normal stress and the normal velocity, there and in the cell
        const Eigen::Vector3d unit = normal.normalized();
        const auto normalParts = [&](const Variables::Vector& variables) {
          if constexpr (Variables::Fluid) {
            return std::pair<double, double>(variables(0), variables(1) / normal.norm());
          } else {
            return std::pair<double, double>(
                variables.template head<3>().dot(unit) / normal.norm(),
                variables.template segment<3>(Variables::Pairs).dot(unit));
          }
        };
        const auto [stress, velocity] = normalParts(own);
        const auto [stressAtFace, velocityAtFace] = normalParts(atFace);
        REQUIRE(std::abs(stressAtFace + pressure) <= Tolerance * Impedance);
        REQUIRE(std::abs(velocityAtFace - (velocity - (stress + pressure) / impedance)) <=
                Tolerance * (1 + Impedance / impedance));
      }
    }
  }
}

/// The trace of a cell, one column of a (basis x quantity) matrix per quantity of the simulation
/// `simulation`.
template <typename Cfg>
Eigen::MatrixXd traceOf(FaceTraceT<Cfg>& trace, std::size_t simulation) {
  auto view = init::faceTrace<Cfg>::view::create(trace.data());
  auto slice = multisim::simtensor<Cfg>(view, simulation);
  Eigen::MatrixXd matrix(slice.shape(0), slice.shape(1));
  for (std::size_t row = 0; row < slice.shape(0); ++row) {
    for (std::size_t column = 0; column < slice.shape(1); ++column) {
      matrix(row, column) = slice(row, column);
    }
  }
  return matrix;
}

/// What the constant part of a condition weighs, for every simulation: a polynomial of the degree
/// of the basis, one column of modes of a cell each.
template <typename Cfg>
using WeightT = Eigen::Matrix<double, Eigen::Dynamic, Cfg::NumSimulations>;

template <typename Cfg>
WeightT<Cfg> constantWeight(double value) {
  WeightT<Cfg> weight(basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder),
                      Cfg::NumSimulations);
  for (Eigen::Index mode = 0; mode < weight.rows(); ++mode) {
    weight.row(mode).setConstant(value * basis_function::constantCoefficient(mode));
  }
  return weight;
}

template <typename Cfg>
WeightT<Cfg> randomWeight(std::mt19937& rng) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  auto weight = constantWeight<Cfg>(1.0);
  for (Eigen::Index mode = 0; mode < weight.rows(); ++mode) {
    for (Eigen::Index sim = 0; sim < weight.cols(); ++sim) {
      weight(mode, sim) += gauss(rng);
    }
  }
  return weight;
}

/// The trace of the state outside of the condition `condition`, stated in the global coordinates,
/// whose constant part weighs `weight`, next to a cell with the trace `own` on the face `side`: the
/// affine map of a polynomial is one.
template <typename Cfg>
void traceOutside(const ConditionT<Cfg>& condition,
                  const WeightT<Cfg>& weight,
                  FaceTraceT<Cfg>& own,
                  std::size_t side,
                  FaceTraceT<Cfg>& outside) {
  // the constant part times its weight, as the trace of a field
  alignas(Alignment) std::array<Real<Cfg>, tensor::I<Cfg>::size()> field{};
  auto viewField = init::I<Cfg>::view::create(field.data());
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto slice = multisim::simtensor<Cfg>(viewField, sim);
    for (std::size_t mode = 0; mode < slice.shape(0); ++mode) {
      for (std::size_t quantity = 0; quantity < StateQuantities<Cfg>; ++quantity) {
        slice(mode, quantity) =
            static_cast<Real<Cfg>>(weight(mode, sim) * condition.offset(quantity, sim));
      }
    }
  }
  writeFaceTrace<Cfg>(field.data(), side, outside.data());
  auto viewOutside = init::faceTrace<Cfg>::view::create(outside.data());
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    const Eigen::MatrixXd mapped =
        traceOf<Cfg>(own, sim).leftCols(StateQuantities<Cfg>) * condition.map.transpose();
    auto slice = multisim::simtensor<Cfg>(viewOutside, sim);
    for (Eigen::Index row = 0; row < mapped.rows(); ++row) {
      for (Eigen::Index column = 0; column < mapped.cols(); ++column) {
        slice(row, column) += static_cast<Real<Cfg>>(mapped(row, column));
      }
    }
  }
}

/// A curved cell with a random field, whose material varies, and what its corrector reads on its
/// faces, which have no neighbor.
template <typename Cfg>
struct BoundaryCell {
  using real = Real<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;

  seissol::geometry::IsoparametricTransform cell{curvedcell::curvedCell()};
  LocalIntegrationData<Cfg> local{};
  std::array<FaceTraceT<Cfg>, Cell::NumFaces> own{};

  explicit BoundaryCell(std::mt19937& rng) {
    const auto materialAt =
        curvedcell::smoothMaterial(coefficients::configuredMaterial<model::MaterialOf<Cfg>>(rng));
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    curvedcell::randomField<Cfg>(dofs.data(), rng, Impedance);
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      const auto map = face(side);
      FaceMaterials<Cfg> atFace{};
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        atFace[node] =
            materialAt(cell.refToSpace(initializer::CurvedCell<Cfg>::faceNode(side, node)));
      }
      setInterfaceFace<Cfg>(initializer::InterfaceFace<Cfg>::curvedNormals(map),
                            atFace,
                            atFace,
                            FaceType::Dirichlet,
                            side,
                            local);
      alignas(Alignment) FaceTraceT<Cfg> trace{};
      writeFaceTrace<Cfg>(dofs.data(), side, trace.data());
      own[side] = trace;
    }
  }

  [[nodiscard]] seissol::geometry::IsoparametricFaceTransform face(std::size_t side) const {
    return {cell, seissol::geometry::ReferenceFaceMap(side)};
  }

  /// What the corrector of the face `side` lifts next to a neighbor with the trace `outside`, in
  /// the parametrisation of the cell.
  void correct(std::size_t side, const FaceTraceT<Cfg>& outside, real* target) const {
    alignas(Alignment) FaceTraceT<Cfg> across{};
    alignas(Alignment) const FaceTraceT<Cfg> inside = own[side];
    reflectFaceTrace<Cfg>(outside.data(), across.data());
    applyFaceCorrector<Cfg>(inside.data(), across.data(), local, side, target);
  }

  /// Requires that `add(kernel target)`, on top of the corrector of the face `side` that reads
  /// zeros outside, gives what the corrector gives next to a neighbor with the trace `outside`.
  template <typename AddT>
  void requireSameFlux(std::size_t side, const FaceTraceT<Cfg>& outside, const AddT& add) const {
    alignas(Alignment) std::array<real, Lifted::Tensor::size()> expected{};
    correct(side, outside, expected.data());
    alignas(Alignment) std::array<real, Lifted::Tensor::size()> got{};
    correct(side, FaceTraceT<Cfg>{}, got.data());
    add(got.data());
    constexpr double Tolerance = SinglePrecision<Cfg> ? 1e-4 : 1e-11;
    curvedcell::requireColumnsClose<Cfg>(got.data(), expected.data(), expected.data(), Tolerance);
  }
};

/// The nodes of a face, in its reference coordinates.
template <typename Cfg>
std::vector<FaceVectorT> surfaceNodes() {
  std::vector<FaceVectorT> nodes;
  for (std::size_t node = 0; node < nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>];
       ++node) {
    const auto reference = initializer::referenceFaceNode<Cfg>(node);
    nodes.emplace_back(reference[0], reference[1]);
  }
  return nodes;
}

/// An affine condition adds to the flux of a face what a neighbor with the state outside adds: the
/// Dirichlet condition, whose constant part weighs the length of the step, and the free surface
/// with gravity, whose constant part weighs the pressure of the displaced surface, which varies
/// along the face as the displacement does.
template <typename Cfg>
void fluxOfAffineCondition() {
  using real = Real<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261226);
  const BoundaryCell<Cfg> cell(rng);
  // (`constantPart`: what the kernel of the condition reads for its constant part)
  const auto requireFlux =
      [&](std::size_t side, const WeightT<Cfg>& weight, auto krnl, const auto&... constantPart) {
        const auto condition = randomCondition<Cfg>(BoundaryFrame::Global, rng);
        alignas(ExteriorState<Cfg>) ExteriorState<Cfg> exterior{};
        initializer::ExteriorFace<Cfg>::set(cell.face(side), condition, exterior);
        alignas(Alignment) FaceTraceT<Cfg> own = cell.own[side];
        alignas(Alignment) FaceTraceT<Cfg> outside{};
        traceOutside<Cfg>(condition, weight, own, side, outside);
        cell.requireSameFlux(side, outside, [&](real* target) {
          krnl.bindGlobals(seissol::Pool<Cfg>::host());
          kernels::bindOperands<Cfg>(krnl,
                                     constantPart...,
                                     liftTarget<Cfg>(target),
                                     kernels::operand<tensor::faceTrace>(own.data()),
                                     kernels::heldBy(exterior),
                                     kernels::heldBy(cell.local, side));
          krnl.execute(side);
        });
      };

  constexpr double Interval = 0.7;
  constexpr double TwiceGravity = -2 * 9.81;
  const real density = 1027;
  const auto nodes = surfaceNodes<Cfg>();
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    requireFlux(side,
                constantWeight<Cfg>(Interval),
                kernel::dirichletFlux<Cfg>{},
                kernels::operand<tensor::dt>(Interval));

    // the displacement at the nodes of the face with the pressure `weight`
    const auto weight = randomWeight<Cfg>(rng);
    alignas(Alignment) std::array<real, tensor::averageNormalDisplacement<Cfg>::size()> average{};
    auto viewAverage = init::averageNormalDisplacement<Cfg>::view::create(average.data());
    const seissol::geometry::ReferenceFaceMap reference(side);
    for (std::size_t node = 0; node < nodes.size(); ++node) {
      const Eigen::Vector3d point = reference.faceToCell(nodes[node]);
      const basis_function::SampledBasisFunctions<double> basis(
          Cfg::ConvergenceOrder, point(0), point(1), point(2));
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        multisim::multisimWrap<Cfg>(viewAverage, sim, node) = static_cast<real>(
            basis.evalWithCoeffs(weight.col(sim).data()) / (TwiceGravity * density));
      }
    }
    requireFlux(side,
                weight,
                kernel::fsgFlux<Cfg>{},
                kernels::operand<tensor::g2m>(TwiceGravity),
                kernels::operand<tensor::rho>(&density),
                kernels::operand<tensor::averageNormalDisplacement>(average.data()));
  }
}

/// The values of a trace at the points of the face, as the analytical boundary gives a state.
template <typename Cfg>
void valuesAtPoints(FaceTraceT<Cfg>& trace, Real<Cfg>* values) {
  auto view = init::INodal<Cfg>::view::create(values);
  view.setZero();
  const auto toPoints =
      init::traceToFace<Cfg>::view::create(const_cast<Real<Cfg>*>(init::traceToFace<Cfg>::Values));
  // the generator stores the matrices transposed where a configuration fuses simulations
  constexpr bool Transposed = Cfg::NumSimulations > 1;
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    const auto modes = traceOf<Cfg>(trace, sim);
    auto slice = multisim::simtensor<Cfg>(view, sim);
    toPoints.forall([&](const auto* entry, const auto& value) {
      const auto point = Transposed ? entry[1] : entry[0];
      const auto mode = Transposed ? entry[0] : entry[1];
      for (std::size_t quantity = 0; quantity < slice.shape(1); ++quantity) {
        slice(point, quantity) += static_cast<Real<Cfg>>(value * modes(mode, quantity));
      }
    });
  }
}

/// So does a state that is given at the points.
template <typename Cfg>
void fluxOfPrescribedState() {
  using real = Real<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261227);
  const BoundaryCell<Cfg> cell(rng);
  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
  curvedcell::randomField<Cfg>(dofs.data(), rng, Impedance);
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    alignas(Alignment) FaceTraceT<Cfg> outside{};
    writeFaceTrace<Cfg>(dofs.data(), side, outside.data());
    alignas(Alignment) std::array<real, tensor::INodal<Cfg>::size()> state{};
    valuesAtPoints<Cfg>(outside, state.data());
    cell.requireSameFlux(side, outside, [&](real* target) {
      kernel::localFluxNodal<Cfg> krnl{};
      krnl.bindGlobals(seissol::Pool<Cfg>::host());
      kernels::bindOperands<Cfg>(krnl,
                                 liftTarget<Cfg>(target),
                                 kernels::operand<tensor::INodal>(state.data()),
                                 kernels::heldBy(cell.local, side));
      krnl.execute(side);
    });
  }
}

/// A polynomial of the degree of the basis on a face.
inline double surfacePolynomial(const FaceVectorT& point, std::size_t order, double phase) {
  double value = 0.7 + 0.1 * phase;
  double power = 1.0;
  for (std::size_t degree = 1; degree < order; ++degree) {
    power *= 0.4 * phase + 0.8 * point(0) - 0.5 * point(1);
    value += power / static_cast<double>(degree);
  }
  return value;
}

/// Random time derivatives of a cell, as its predictor leaves them: one after the other, each a
/// polynomial of a degree less than the one before. (Where a source term keeps the degree and the
/// basis has no functions of the lower degrees, each is one of the degree of the cell.)
template <typename Cfg>
class RandomDerivatives {
  public:
  using real = Real<Cfg>;
  static constexpr std::size_t Order = Cfg::ConvergenceOrder;

  explicit RandomDerivatives(std::mt19937& rng) { fill(rng, std::make_index_sequence<Order>()); }

  [[nodiscard]] const real* data() const { return data_.data(); }

  /// The quantity `quantity` of the derivative `derivative` of the simulation `simulation` at the
  /// point `point` of the reference cell.
  [[nodiscard]] double at(std::size_t derivative,
                          std::size_t simulation,
                          std::size_t quantity,
                          const Eigen::Vector3d& point) const {
    const basis_function::SampledBasisFunctions<double> basis(
        orderOf(derivative), point(0), point(1), point(2));
    return basis.evalWithCoeffs(modes_[derivative][simulation].col(quantity).data());
  }

  private:
  /// The order of the basis that the derivative `derivative` is given in.
  static constexpr std::size_t orderOf(std::size_t derivative) {
    constexpr bool ByDegree = BuildBasis != BasisType::Bernstein ||
                              seissol::generated::OperatorTables<Cfg>::DerivativesByDegree;
    return ByDegree ? Order - derivative : Order;
  }

  template <std::size_t... Derivatives>
  void fill(std::mt19937& rng, std::index_sequence<Derivatives...> /*derivatives*/) {
    (fillOne<Derivatives>(rng), ...);
  }

  template <std::size_t Derivative>
  void fillOne(std::mt19937& rng) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    auto view = init::dQ<Cfg>::template view<Derivative>::create(
        data_.data() + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, Derivative));
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      auto slice = multisim::simtensor<Cfg>(view, sim);
      auto& modes = modes_[Derivative][sim];
      modes.resize(basis_function::basisFunctionsForOrder(orderOf(Derivative)), slice.shape(1));
      for (Eigen::Index quantity = 0; quantity < modes.cols(); ++quantity) {
        for (Eigen::Index mode = 0; mode < modes.rows(); ++mode) {
          modes(mode, quantity) = static_cast<real>(gauss(rng));
          slice(mode, quantity) = static_cast<real>(modes(mode, quantity));
        }
      }
    }
  }

  alignas(Alignment) std::array<real, yateto::computeFamilySize<tensor::dQ<Cfg>>()> data_{};
  std::array<std::array<Eigen::MatrixXd, Cfg::NumSimulations>, Order> modes_;
};

/// The displaced surface under gravity moves at every node with the normal velocity at the face
/// there, v_n - (s_nn + rho g eta) / Z, over a step as the series of its derivatives gives it; in a
/// solid, the medium takes it along the face too.
template <typename Cfg>
void surfaceMovesAlongItsNormal() {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
  constexpr bool Fluid = model::InterfaceVariables<MaterialT>::Fluid;
  constexpr std::size_t Order = Cfg::ConvergenceOrder;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261228);
  std::normal_distribution<double> gauss(0.0, 1.0);

  auto material = coefficients::configuredMaterial<MaterialT>(rng);
  CellMaterialData materialData{};
  materialData.local = &material;
  constexpr double Gravity = 9.81;
  const double invImpedance = 1 / std::sqrt(material.getLambdaBar() * material.getDensity());
  const double weight = material.getDensity() * Gravity;
  constexpr double Step = 0.4;

  const RandomDerivatives<Cfg> derivatives(rng);
  const auto cell = curvedcell::curvedCell();
  const auto nodes = surfaceNodes<Cfg>();

  GravitationalFreeSurfaceBc<Cfg> condition(Gravity);
  kernel::fsgKernel<Cfg> prototype{};
  prototype.bindGlobals(seissol::Pool<Cfg>::host());
  constexpr double Tolerance = SinglePrecision<Cfg> ? 2e-4 : 1e-10;

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::ReferenceFaceMap reference(side);
    const seissol::geometry::IsoparametricFaceTransform face(cell, reference);
    alignas(GravitationalFreeSurfaceFace<Cfg>) GravitationalFreeSurfaceFace<Cfg> surface{};
    initializer::ExteriorFace<Cfg>::setSurface(face, surface);

    alignas(Alignment) std::array<real, tensor::faceDisplacement<Cfg>::size()> displacement{};
    alignas(Alignment) std::array<real, tensor::averageNormalDisplacement<Cfg>::size()> integral{};
    auto viewDisplacement = init::faceDisplacement<Cfg>::view::create(displacement.data());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      for (std::size_t node = 0; node < nodes.size(); ++node) {
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          multisim::multisimWrap<Cfg>(viewDisplacement, sim, node, d) =
              static_cast<real>(gauss(rng));
        }
      }
    }
    const auto before = displacement;
    condition.evaluate(static_cast<int8_t>(side),
                       prototype,
                       surface,
                       displacement.data(),
                       integral.data(),
                       derivatives.data(),
                       nullptr,
                       Step,
                       materialData);

    auto initial = before;
    auto viewBefore = init::faceDisplacement<Cfg>::view::create(initial.data());
    auto viewIntegral = init::averageNormalDisplacement<Cfg>::view::create(integral.data());
    for (std::size_t node = 0; node < nodes.size(); ++node) {
      const Eigen::Vector3d normal = face.normal(nodes[node]).normalized();
      const Eigen::Vector3d point = reference.faceToCell(nodes[node]);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        Eigen::Vector3d position;
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          position(d) = multisim::multisimWrap<Cfg>(viewBefore, sim, node, d);
        }
        double rate = position.dot(normal);
        double power = Step;
        double coefficient = 1;
        double expectedIntegral = power * rate;
        for (std::size_t i = 1; i <= Order; ++i) {
          Eigen::Vector3d velocity;
          double stress = 0;
          const auto value = [&](std::size_t quantity) {
            return derivatives.at(i - 1, sim, quantity, point);
          };
          if constexpr (Fluid) {
            stress = value(0);
            velocity = Eigen::Vector3d(value(1), value(2), value(3));
          } else {
            Eigen::Matrix3d tensorOfStress;
            tensorOfStress << value(0), value(3), value(5), //
                value(3), value(1), value(4),               //
                value(5), value(4), value(2);
            stress = normal.dot(tensorOfStress * normal);
            velocity = Eigen::Vector3d(value(6), value(7), value(8));
          }
          rate = velocity.dot(normal) - invImpedance * (weight * rate + stress);
          power *= Step / static_cast<double>(i + 1);
          coefficient *= Step / static_cast<double>(i);
          expectedIntegral += power * rate;
          if constexpr (!Fluid) {
            position += coefficient * (velocity - velocity.dot(normal) * normal);
          }
          position += coefficient * rate * normal;
        }
        REQUIRE(static_cast<double>(multisim::multisimWrap<Cfg>(viewIntegral, sim, node)) ==
                AbsApprox(expectedIntegral).epsilon(Tolerance).delta(Tolerance));
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          REQUIRE(
              static_cast<double>(multisim::multisimWrap<Cfg>(viewDisplacement, sim, node, d)) ==
              AbsApprox(position(d)).epsilon(Tolerance).delta(Tolerance));
        }
      }
    }
  }
}

/// The square of the normal displacement of a face, integrated over it, which a displacement along
/// the face has no part in: exactly on a plane face, and as well as the rule has the surface
/// Jacobian on a curved one.
template <typename Cfg>
void surfaceIntegral() {
  using real = Real<Cfg>;
  const auto nodes = surfaceNodes<Cfg>();
  alignas(Alignment) std::array<real, tensor::faceDisplacement<Cfg>::size()> displacement{};
  auto view = init::faceDisplacement<Cfg>::view::create(displacement.data());
  const auto along = [&](const FaceVectorT& point, std::size_t sim) {
    return surfacePolynomial(point, Cfg::ConvergenceOrder, 1.0 + 0.5 * sim);
  };
  const Eigen::Vector3d across(0.3, -0.7, 0.5);
  const writer::SurfaceQuadrature<Cfg> quadrature;
  const auto fine = seissol::quadrature::simplexRule<2>(16);
  const auto check = [&](const seissol::geometry::FaceTransform& face, double tolerance) {
    for (std::size_t node = 0; node < nodes.size(); ++node) {
      const Eigen::Vector3d normal = face.normal(nodes[node]).normalized();
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        const Eigen::Vector3d value =
            along(nodes[node], sim) * normal + (2.0 + sim) * normal.cross(across);
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          multisim::multisimWrap<Cfg>(view, sim, node, d) =
              static_cast<real>(value(static_cast<Eigen::Index>(d)));
        }
      }
    }
    const auto got = quadrature.squaredNormalDisplacement(face, displacement.data());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      double expected = 0;
      for (std::size_t i = 0; i < fine.first.size(); ++i) {
        const FaceVectorT point(fine.first[i][0], fine.first[i][1]);
        expected += fine.second[i] * std::pow(along(point, sim), 2) * face.normal(point).norm();
      }
      REQUIRE(expected > 0);
      REQUIRE(got[sim] == doctest::Approx(expected).epsilon(tolerance));
    }
  };
  constexpr double Rounding = SinglePrecision<Cfg> ? 1e-5 : 1e-12;
  const auto straight = seissol::geometry::AffineTransform(curvedcell::straightVertices());
  const auto curved = curvedcell::curvedCell();
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::ReferenceFaceMap reference(side);
    check(seissol::geometry::AffineFaceTransform(straight, reference), Rounding);
    check(seissol::geometry::IsoparametricFaceTransform(curved, reference), 1e-4);
  }
}

} // namespace curvedboundary

TEST_CASE_TEMPLATE("A curved face keeps a condition as it is stated at every point" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedboundary::conditionAtThePoints<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A curved free surface with gravity has the pressure of its displacement" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // the condition is one of the media that state their moduli as isotropic ones
  if constexpr (Curvilinear<Cfg> && !model::InterfaceVariables<model::MaterialOf<Cfg>>::Porous &&
                !std::is_same_v<model::MaterialOf<Cfg>, model::AnisotropicMaterial>) {
    curvedboundary::stateUnderPressure<Cfg>();
  }
}

TEST_CASE_TEMPLATE("An affine condition on a curved face adds the flux of the state outside" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedboundary::fluxOfAffineCondition<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A state given at the points of a curved face adds its flux" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedboundary::fluxOfPrescribedState<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A curved free surface moves under gravity along its normal" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // the predictor of the other solver has no series in time
  if constexpr (Curvilinear<Cfg> && Cfg::Solver != SolverType::STP) {
    curvedboundary::surfaceMovesAlongItsNormal<Cfg>();
  }
}

TEST_CASE_TEMPLATE("The square of the normal displacement of a face" * doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (Curvilinear<Cfg>) {
    curvedboundary::surfaceIntegral<Cfg>();
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_CURVEDBOUNDARY_T_H_
