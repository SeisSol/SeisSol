// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_T_H_

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "FaceCoupling.t.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/InterfaceFlux.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

namespace seissol::unit_test {

namespace interfacefluxtest {

using namespace facecouplingtest;

/// The scale of the normals in the tests.
constexpr double NormalScale = 0.37;

/// The interface variables of a cell of the material `MaterialT` in the state `state` of the
/// quantities of its Riemann problem at a point with the scaled normal `normal`.
template <typename MaterialT>
typename model::InterfaceVariables<MaterialT>::Vector variablesOf(const Eigen::VectorXd& state,
                                                                  const Eigen::Vector3d& normal) {
  using Variables = model::InterfaceVariables<MaterialT>;
  typename Variables::Vector variables;
  if constexpr (Variables::Fluid) {
    variables << state(0), state.segment<3>(1).dot(normal);
  } else {
    variables.template head<3>() = stressTensor(state.head<6>()) * normal;
    variables.template segment<3>(Variables::Pairs) = state.segment<3>(6);
    if constexpr (Variables::Porous) {
      variables(3) = -state(9);
      variables(7) = state.segment<3>(10).dot(normal);
    }
  }
  return variables;
}

/// Checks two sets of the interface variables of a cell of `MaterialT` against each other, the ones
/// like a traction to the scale of the stresses in the tests.
template <typename MaterialT>
void checkVariables(const typename model::InterfaceVariables<MaterialT>::Vector& actual,
                    const typename model::InterfaceVariables<MaterialT>::Vector& expected) {
  constexpr auto Pairs = model::InterfaceVariables<MaterialT>::Pairs;
  CAPTURE(actual.transpose());
  CAPTURE(expected.transpose());
  CHECK((actual - expected).template head<Pairs>().norm() <= 1e-10 * 1e6);
  CHECK((actual - expected).template tail<Pairs>().norm() <= 1e-10);
}

/// The rate at which the flux of a cell with the variables `own` at a point works, whose state at
/// the face is `face`: the volume term of the cell takes the rows of the velocity in the weak form
/// and does no work besides, so that the traction works on the jump of the velocity to the one at
/// the face, and the velocity on the traction at the face.
template <typename VectorT>
double workRate(const VectorT& own, const VectorT& face) {
  const auto pairs = own.size() / 2;
  return own.head(pairs).dot(face.tail(pairs) - own.tail(pairs)) +
         own.tail(pairs).dot(face.head(pairs));
}

/// Checks the state at a point of the face `face` between `local` and `neighbor` for a few states
/// of both: against the one of the Riemann problem in the coordinates of the face, and that both
/// sides together lose energy.
template <typename MaterialT, typename NeighborT>
void checkState(const MaterialT& local, const NeighborT& neighbor, const Face& face) {
  const double conductance = regionConductance(local, neighbor);
  const Eigen::Vector3d normal = NormalScale * face.n();
  const auto fromLocal = model::interfaceState(local, neighbor, normal, conductance);
  const auto fromNeighbor = model::interfaceState(neighbor, local, -normal, conductance);
  for (const double seed : {0.3, 1.7, 4.4}) {
    CAPTURE(seed);
    const auto localState = sampleState<MaterialT>(seed);
    const auto neighborState = sampleState<NeighborT>(2.1 * seed + 1);
    const auto localVariables = variablesOf<MaterialT>(localState, normal);
    const auto neighborVariables = variablesOf<NeighborT>(neighborState, normal);
    const typename model::InterfaceVariables<MaterialT>::Vector state =
        fromLocal.own * localVariables + fromLocal.neighbor * neighborVariables;

    if constexpr (!(model::InterfaceVariables<MaterialT>::Fluid &&
                    model::InterfaceVariables<NeighborT>::Fluid)) {
      checkVariables<MaterialT>(
          state,
          variablesOf<MaterialT>(stateAtFace(local, neighbor, face, localState, neighborState),
                                 normal));
    } else {
      // the pressure and the velocity meet along the waves into both sides
      const double zLocal = std::sqrt(local.rho * local.lambda);
      const double zNeighbor = std::sqrt(neighbor.rho * neighbor.lambda);
      CHECK(state(0) - localVariables(0) ==
            doctest::Approx(zLocal * (state(1) - localVariables(1)) / NormalScale)
                .epsilon(1e-10)
                .scale(1e6));
      CHECK(state(0) - neighborVariables(0) ==
            doctest::Approx(-zNeighbor * (state(1) - neighborVariables(1)) / NormalScale)
                .epsilon(1e-10)
                .scale(1e6));
    }

    const auto localSeen = variablesOf<MaterialT>(localState, -normal);
    const auto neighborOwn = variablesOf<NeighborT>(neighborState, -normal);
    const typename model::InterfaceVariables<NeighborT>::Vector neighborSide =
        fromNeighbor.own * neighborOwn + fromNeighbor.neighbor * localSeen;
    CHECK(workRate(localVariables, state) + workRate(neighborOwn, neighborSide) <= 1e-9 * 1e6);
  }
}

/// Runs `check(own, neighbor)` for every pair of the media of the tests.
template <typename CheckT>
void forEachPair(const CheckT& check) {
  const auto withNeighbors = [&](const auto& own) {
    check(own, rock());
    check(own, softRock());
    check(own, water());
    check(own, triclinic());
#ifdef SEISSOL_KERNELS_STP
    check(own, sandstone());
    check(own, porousSandstone());
#endif
  };
  withNeighbors(rock());
  withNeighbors(water());
  withNeighbors(triclinic());
#ifdef SEISSOL_KERNELS_STP
  withNeighbors(sandstone());
#endif
}

/// Checks the state at a face of `own` without a neighbor.
template <typename MaterialT>
void checkBoundary(const MaterialT& own, const Face& face) {
  using Variables = model::InterfaceVariables<MaterialT>;
  constexpr auto Pairs = Variables::Pairs;
  const Eigen::Vector3d normal = NormalScale * face.n();
  const auto variables = variablesOf<MaterialT>(sampleState<MaterialT>(0.9), normal);

  // no traction at a free surface, and the velocity along the wave into the cell: with a neighbor
  // of its own material in the mirrored state, whose tractions are the negative ones, the state at
  // the face has no traction either
  const typename Variables::Vector surface =
      model::boundaryInterfaceState(own, normal, FaceType::FreeSurface) * variables;
  typename Variables::Vector mirrored = variables;
  mirrored.template head<Pairs>() *= -1;
  const auto within = model::interfaceState(
      own, own, normal, Variables::Porous ? std::numeric_limits<double>::infinity() : 0.0);
  checkVariables<MaterialT>(surface, within.own * variables + within.neighbor * mirrored);
  CHECK(surface.template head<Pairs>().norm() <= 1e-10 * 1e6);
  CHECK(std::abs(workRate(variables, surface)) >= 0);
  CHECK(workRate(variables, surface) <= 1e-9 * 1e6);

  // nothing comes in at an outflow
  const typename Variables::Vector outflow =
      model::boundaryInterfaceState(own, normal, FaceType::Outflow) * variables;
  checkVariables<MaterialT>(outflow, within.own * variables);
  CHECK(workRate(variables, outflow) <= 1e-9 * 1e6);
}

} // namespace interfacefluxtest

TEST_CASE("The impedance at a face in the global coordinates" * doctest::test_suite("model")) {
  using namespace interfacefluxtest;
  const auto face = generalFace();
  const auto check = [&](const auto& material) {
    const auto actual = model::interfaceImpedance(material, face.n());
    const auto expected = globalImpedance(material, face);
    CHECK((actual - expected).norm() <= 1e-12 * expected.norm());
  };
  check(rock());
  check(water());
  check(triclinic());
#ifdef SEISSOL_KERNELS_STP
  check(sandstone());
#endif
}

TEST_CASE("The state at a face in the interface variables is the one of the Riemann problem" *
          doctest::test_suite("model")) {
  using namespace interfacefluxtest;
  forEachPair([](const auto& own, const auto& neighbor) {
    checkState(own, neighbor, generalFace());
    checkState(own, neighbor, generalFace().flipped());
  });
}

TEST_CASE("The state at a face between media of one family keeps a constant state" *
          doctest::test_suite("model")) {
  using namespace interfacefluxtest;
  const Eigen::Vector3d normal = NormalScale * generalFace().n();
  const auto check = [&](const auto& own, const auto& neighbor) {
    using Variables = model::InterfaceVariables<std::decay_t<decltype(own)>>;
    const auto state = model::interfaceState(
        own, neighbor, normal, Variables::Porous ? std::numeric_limits<double>::infinity() : 0.0);
    // without units: the tractions over the scale of the impedances
    typename Variables::Vector scale = Variables::Vector::Ones();
    scale.template head<Variables::Pairs>().setConstant(1 / ImpedanceScale);
    const typename Variables::Matrix sum =
        scale.asDiagonal() * (state.own + state.neighbor) * scale.cwiseInverse().asDiagonal();
    CHECK((sum - Variables::Matrix::Identity()).norm() <= 1e-11);
  };
  check(rock(), softRock());
  check(rock(), triclinic());
  check(triclinic(), softRock());
  check(water(), model::AcousticMaterial({1300, 1.1e9}));
#ifdef SEISSOL_KERNELS_STP
  check(sandstone(), porousSandstone());
#endif

  // two fluids of an elastic configuration: no shear traction acts, and the velocity along the face
  // of each stays its own
  const model::ElasticMaterial seaWater({1000, 0, 2.25e9});
  const model::ElasticMaterial brine({1100, 0, 2.6e9});
  const auto state = model::interfaceState(seaWater, brine, normal, 0.0);
  const Eigen::Vector3d along = generalFace().rotation().block<3, 1>(0, 1);
  CHECK(state.neighbor.allFinite());
  CHECK((state.neighbor.bottomRightCorner<3, 3>() * along).norm() <= 1e-12);
}

TEST_CASE("The state at a face without a neighbor in the interface variables" *
          doctest::test_suite("model")) {
  using namespace interfacefluxtest;
  checkBoundary(rock(), generalFace());
  checkBoundary(water(), generalFace());
  checkBoundary(triclinic(), generalFace());
#ifdef SEISSOL_KERNELS_STP
  checkBoundary(sandstone(), generalFace());
#endif

  // a fluid of an elastic configuration: the velocity along the face stays as it is
  const Eigen::Vector3d normal = NormalScale * generalFace().n();
  const Eigen::Vector3d along = generalFace().rotation().block<3, 1>(0, 1);
  const auto surface = model::boundaryInterfaceState(
      model::ElasticMaterial({1000, 0, 2.25e9}), normal, FaceType::FreeSurface);
  CHECK(surface.allFinite());
  CHECK((surface.bottomLeftCorner<3, 3>() * along).norm() <= 1e-12 / 1e6);
  CHECK((surface.bottomRightCorner<3, 3>() * along - along).norm() <= 1e-12);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_T_H_
