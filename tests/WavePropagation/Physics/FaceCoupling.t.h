// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECOUPLING_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECOUPLING_T_H_

#include <doctest.h>

#include "CoupledMedia.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/Quantities.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstddef>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The state at a face carries the jumps of the traction and the velocity along the "
          "impedances of both sides" *
          doctest::test_suite("model")) {
  using namespace facecouplingtest;
  const Eigen::Matrix4d zSolid = model::faceImpedance(rock());
  Eigen::Matrix3d zAnisotropic;
  zAnisotropic << 1.8e7, 0.2e7, -0.1e7, 0.2e7, 1.1e7, 0.05e7, -0.1e7, 0.05e7, 0.9e7;
  const Eigen::Matrix4d zFluid = model::faceImpedance(water());
  const Eigen::Matrix4d zPoro = model::faceImpedance(sandstone());
  const Eigen::Matrix4d zPorous = model::faceImpedance(porousSandstone());

  // `filtration`: whether both sides can have a pore pressure and a filtration
  const auto check = [](const Eigen::Matrix4d& zCell,
                        const Eigen::Matrix4d& zOther,
                        double conductance,
                        bool filtration) {
    CAPTURE(conductance);
    const auto godunov = model::interfaceGodunov(zCell, zOther, conductance);
    auto local = sampleInterfaceState(0.5);
    auto neighbor = sampleInterfaceState(1.7);
    if (!filtration) {
      local(3) = local(7) = neighbor(3) = neighbor(7) = 0;
    }
    const Eigen::Matrix<double, 8, 1> state = godunov.local * local + godunov.neighbor * neighbor;
    checkRiemannSolution(state.head<4>(),
                         state.tail<4>(),
                         local.head<4>(),
                         local.tail<4>(),
                         zCell,
                         neighbor.head<4>(),
                         neighbor.tail<4>(),
                         zOther,
                         conductance);

    // a state that is the same on both sides, without a filtration through the face, is the one
    // at the face
    auto uniform = sampleInterfaceState(2.9);
    uniform(7) = 0;
    if (!filtration) {
      uniform(3) = 0;
    }
    const Eigen::Matrix<double, 8, 1> same = (godunov.local + godunov.neighbor) * uniform;
    CHECK((same - uniform).head<4>().norm() <= 1e-12 * uniform.head<4>().norm());
    CHECK((same - uniform).tail<4>().norm() <= 1e-12 * uniform.tail<4>().norm());
  };

  SUBCASE("Two isotropic solids") { check(zSolid, zSolid * 0.7, 0, false); }
  SUBCASE("An isotropic and an anisotropic solid") {
    check(zSolid, solidImpedance(zAnisotropic), 0, false);
  }
  SUBCASE("A solid and a fluid") { check(zSolid, zFluid, 0, false); }
  SUBCASE("A fluid and an anisotropic solid") {
    check(zFluid, solidImpedance(zAnisotropic), 0, false);
  }
  SUBCASE("A poroelastic solid and a solid, sealed") { check(zPoro, zSolid, 0, true); }
  SUBCASE("A poroelastic solid and a fluid, open") { check(zPoro, zFluid, Unbounded, true); }
  SUBCASE("A fluid and a poroelastic solid, with a skin") {
    check(zFluid, zPoro, 1 / zPoro(3, 3), true);
  }
  SUBCASE("Two poroelastic solids, open") { check(zPoro, zPorous, Unbounded, true); }
  SUBCASE("Two poroelastic solids, with a skin") {
    check(zPoro, zPorous, 0.3 / (zPoro(3, 3) + zPorous(3, 3)), true);
  }
  SUBCASE("Two poroelastic solids, sealed") { check(zPoro, zPorous, 0, true); }
}

TEST_CASE("The state at a face is the one of the Godunov state of the materials where their flux "
          "reads it" *
          doctest::test_suite("model")) {
  using namespace facecouplingtest;

  SUBCASE("Two isotropic solids") {
    const auto reference = godunovState(rock(), softRock());
    const auto godunov = model::coupledGodunov(rock(), softRock(), 0);
    const auto rows = interfaceQuantities<model::ElasticMaterial>();
    checkRows<model::ElasticMaterial, model::ElasticMaterial>(godunov.local, reference[0], rows);
    checkRows<model::ElasticMaterial, model::ElasticMaterial>(godunov.neighbor, reference[1], rows);
  }

  SUBCASE("Two anisotropic solids") {
    const auto local = triclinic();
    const auto neighbor = anisotropic(2400, perturbedStiffness(1.9e10, 1.1e10, -0.8));
    const auto reference = godunovState(local, neighbor);
    const auto godunov = model::coupledGodunov(local, neighbor, 0);
    const auto rows = interfaceQuantities<model::AnisotropicMaterial>();
    checkRows<model::AnisotropicMaterial, model::AnisotropicMaterial>(
        godunov.local, reference[0], rows);
    checkRows<model::AnisotropicMaterial, model::AnisotropicMaterial>(
        godunov.neighbor, reference[1], rows);
  }

  SUBCASE("A solid with a fluid neighbor, which is a solid without shear modulus") {
    // the fluid with its pressure as the isotropic stress of a solid
    Eigen::MatrixXd asSolid = Eigen::MatrixXd::Zero(9, 4);
    asSolid(0, 0) = asSolid(1, 0) = asSolid(2, 0) = 1;
    asSolid.bottomRightCorner<3, 3>().setIdentity();

    const auto reference = godunovState(rock(), model::ElasticMaterial(water()));
    const auto godunov = model::coupledGodunov(rock(), water(), 0);
    const auto rows = interfaceQuantities<model::ElasticMaterial>();
    checkRows<model::ElasticMaterial, model::ElasticMaterial>(godunov.local, reference[0], rows);
    checkRows<model::ElasticMaterial, model::AcousticMaterial>(
        godunov.neighbor, reference[1] * asSolid, rows);
  }

  SUBCASE("A fluid with a solid neighbor, which is a fluid of its P-wave modulus") {
    // the normal stress of the solid as the pressure of a fluid
    Eigen::MatrixXd asFluid = Eigen::MatrixXd::Zero(4, 9);
    asFluid(0, 0) = 1;
    asFluid.bottomRightCorner<3, 3>().setIdentity();

    const auto solid = rock();
    const auto reference =
        godunovState(water(), model::AcousticMaterial({solid.rho, solid.lambda + 2 * solid.mu}));
    const auto godunov = model::coupledGodunov(water(), solid, 0);
    // the pressure and the normal velocity, which the flux of a fluid reads
    const std::vector<Eigen::Index> rows{0, 1};
    checkRows<model::AcousticMaterial, model::AcousticMaterial>(godunov.local, reference[0], rows);
    checkRows<model::AcousticMaterial, model::ElasticMaterial>(
        godunov.neighbor, reference[1] * asFluid, rows);
  }

// the Godunov state of a poroelastic solid needs its setup, which only a build with a configuration
// of the STP kernels has (WavePropagation/Physics/poroelastic/Setup.h)
#ifdef SEISSOL_KERNELS_STP
  SUBCASE("Two poroelastic solids with open pores") {
    const auto reference = godunovState(sandstone(), porousSandstone());
    const auto godunov = model::coupledGodunov(sandstone(), porousSandstone(), Unbounded);
    const auto rows = interfaceQuantities<model::PoroElasticMaterial>();
    // the reference goes through a numerical eigendecomposition (cf. the Godunov state tests)
    constexpr double Epsilon = 1e-8;
    checkRows<model::PoroElasticMaterial, model::PoroElasticMaterial>(
        godunov.local, reference[0], rows, Epsilon);
    checkRows<model::PoroElasticMaterial, model::PoroElasticMaterial>(
        godunov.neighbor, reference[1], rows, Epsilon);
  }
#endif
}

TEST_CASE("A neighbor of another family is a state in the quantities of the cell" *
          doctest::test_suite("model")) {
  using namespace facecouplingtest;

  SUBCASE("A fluid next to a solid: its pressure as the normal stress, and its velocity") {
    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(9, 4);
    expected(0, 0) = 1;
    expected.bottomRightCorner<3, 3>().setIdentity();
    const auto state = checkNeighborState(rock(), water(), 0);
    const Eigen::MatrixXd difference = state - expected;
    for (Eigen::Index row = 0; row < difference.rows(); ++row) {
      for (Eigen::Index column = 0; column < difference.cols(); ++column) {
        CHECK(std::abs(difference(row, column)) <=
              1e-12 * quantityScale<model::AcousticMaterial>(column) /
                  quantityScale<model::ElasticMaterial>(row));
      }
    }
  }
  SUBCASE("A solid next to a fluid: its normal stress as the pressure, and its normal velocity") {
    const auto state = checkNeighborState(water(), rock(), 0);
    for (Eigen::Index column = 0; column < state.cols(); ++column) {
      CAPTURE(column);
      const double unit = quantityScale<model::ElasticMaterial>(column);
      CHECK(std::abs(state(0, column) - (column == 0 ? 1 : 0)) <=
            1e-12 * unit / quantityScale<model::AcousticMaterial>(0));
      CHECK(std::abs(state(1, column) - (column == 6 ? 1 : 0)) <=
            1e-12 * unit / quantityScale<model::AcousticMaterial>(1));
    }
  }
  SUBCASE("An anisotropic solid and a fluid") {
    checkNeighborState(triclinic(), water(), 0);
    checkNeighborState(water(), triclinic(), 0);
  }
  SUBCASE("A poroelastic solid and a solid") {
    checkNeighborState(sandstone(), triclinic(), 0);
    checkNeighborState(triclinic(), sandstone(), 0);
  }
  SUBCASE("A poroelastic solid and a fluid") {
    for (const double conductance : {Unbounded, 3e-8}) {
      CAPTURE(conductance);
      checkNeighborState(sandstone(), water(), conductance);
      checkNeighborState(water(), sandstone(), conductance);
    }
  }
}

TEST_CASE("Between different materials, the state at a face in general position solves their "
          "Riemann problem" *
          doctest::test_suite("model")) {
  using namespace facecouplingtest;
  const auto face = generalFace();
  const auto fluid = water();

  SUBCASE("An isotropic solid and a fluid") {
    const auto solid = rock();
    checkFace(solid,
              fluid,
              face,
              sampleState<model::ElasticMaterial>(0.4),
              sampleState<model::AcousticMaterial>(2.3));
    checkFace(fluid,
              solid,
              face,
              sampleState<model::AcousticMaterial>(1.1),
              sampleState<model::ElasticMaterial>(0.8));
  }

  SUBCASE("An anisotropic solid and a fluid") {
    const auto solid = triclinic();
    checkFace(solid,
              fluid,
              face,
              sampleState<model::AnisotropicMaterial>(0.4),
              sampleState<model::AcousticMaterial>(2.3));
    checkFace(fluid,
              solid,
              face,
              sampleState<model::AcousticMaterial>(1.1),
              sampleState<model::AnisotropicMaterial>(0.8));
  }

#ifdef SEISSOL_KERNELS_STP
  const Eigen::Vector3d normal = face.n();

  SUBCASE("A poroelastic and an anisotropic solid") {
    const auto solid = triclinic();
    const auto poro = sandstone();
    const auto poroState = sampleState<model::PoroElasticMaterial>(0.4);
    const auto solidState = sampleState<model::AnisotropicMaterial>(2.3);
    const auto fromPoro = checkFace(poro, solid, face, poroState, solidState);
    // from the other side, the same traction and velocity at the face
    const auto fromSolid = checkFace(solid, poro, face.flipped(), solidState, poroState);
    const auto [poroTraction, poroVelocity] =
        interfaceVariables<model::PoroElasticMaterial>(fromPoro, normal);
    const auto [solidTraction, solidVelocity] =
        interfaceVariables<model::AnisotropicMaterial>(fromSolid, normal);
    CHECK((poroTraction.head<3>() - solidTraction.head<3>()).norm() <= 1e-10 * poroTraction.norm());
    CHECK((poroVelocity.head<3>() - solidVelocity.head<3>()).norm() <= 1e-10 * poroVelocity.norm());
  }

  const auto checkPoroelasticAndFluid = [&](double conductance) {
    auto poro = sandstone();
    poro.interfaceConductance = conductance;
    const auto poroState = sampleState<model::PoroElasticMaterial>(0.4);
    const auto fluidState = sampleState<model::AcousticMaterial>(2.3);
    const auto fromPoro = checkFace(poro, fluid, face, poroState, fluidState);
    // from the side of the fluid: its pressure is the normal stress at the face, and it moves with
    // the frame of the poroelastic solid plus the filtration
    const auto fromFluid = stateAtFace(fluid, poro, face.flipped(), fluidState, poroState);
    const auto [traction, velocity] =
        interfaceVariables<model::PoroElasticMaterial>(fromPoro, normal);
    CHECK(fromFluid(0) == doctest::Approx(traction.head<3>().dot(normal)).epsilon(1e-10));
    CHECK(fromFluid.tail<3>().dot(normal) ==
          doctest::Approx(velocity.head<3>().dot(normal) + velocity(3)).epsilon(1e-10));
  };
  SUBCASE("A poroelastic solid and a fluid, open") { checkPoroelasticAndFluid(Unbounded); }
  SUBCASE("A poroelastic solid and a fluid, with a skin") { checkPoroelasticAndFluid(3e-8); }

  SUBCASE("Two poroelastic solids with a skin") {
    auto local = sandstone();
    auto neighbor = porousSandstone();
    local.interfaceConductance = 2e-7;
    neighbor.interfaceConductance = 1e-7;
    checkFace(local,
              neighbor,
              face,
              sampleState<model::PoroElasticMaterial>(0.4),
              sampleState<model::PoroElasticMaterial>(2.3));
  }
#endif
}

TEST_CASE("The conductances of both sides of a face add up in series" *
          doctest::test_suite("model")) {
  using namespace facecouplingtest;
  CHECK(model::seriesConductance(2, 3) == doctest::Approx(1.2));
  CHECK(model::seriesConductance(2, Unbounded) == 2);
  CHECK(model::seriesConductance(Unbounded, Unbounded) == Unbounded);
  CHECK(model::seriesConductance(0, Unbounded) == 0);

  auto poro = sandstone();
  poro.interfaceConductance = 4;
  // a solid without pores seals a face, a fluid takes no part in a skin
  CHECK(model::sideConductance(rock(), true) == 0);
  CHECK(model::sideConductance(water(), true) == Unbounded);
  CHECK(model::sideConductance(poro, true) == 4);
  // within a region, the pore pressure is continuous
  CHECK(model::sideConductance(poro, false) == Unbounded);
  // the default, if a material file leaves it out
  CHECK(sandstone().interfaceConductance == Unbounded);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECOUPLING_T_H_
