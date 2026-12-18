// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Solver/NonLinearCK/Setup.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace damagecoupling {

/// A face in general position: its normal and two tangents, orthonormal.
struct Face {
  CoordinateT normal{};
  CoordinateT tangent1{};
  CoordinateT tangent2{};
};

inline Face generalFace() {
  Eigen::Vector3d normal(0.3, -0.5, 0.8);
  normal.normalize();
  Eigen::Vector3d tangent1 = normal.cross(Eigen::Vector3d(1.0, 0.2, -0.1));
  tangent1.normalize();
  const Eigen::Vector3d tangent2 = normal.cross(tangent1);
  Face face;
  for (std::size_t i = 0; i < 3; ++i) {
    face.normal[i] = normal(static_cast<Eigen::Index>(i));
    face.tangent1[i] = tangent1(static_cast<Eigen::Index>(i));
    face.tangent2[i] = tangent2(static_cast<Eigen::Index>(i));
  }
  return face;
}

inline model::DamageMaterial damagedMaterial() {
  model::DamageMaterial material{};
  material.rho = 2670.0;
  material.lambda0 = 3.2e10;
  material.mu0 = 3.0e10;
  material.gammaR = 3.7e10;
  material.xi0 = -0.8;
  material.epsInitXX = -1e-4;
  material.epsInitYY = 2e-4;
  material.epsInitZZ = -3e-4;
  material.epsInitXY = 5e-5;
  material.epsInitYZ = -2e-5;
  material.epsInitXZ = 1e-5;
  return material;
}

/// The three matrices of a face of a cell of the configuration `Cfg`: the constant half and the
/// dissipation of each wave family.
template <typename Cfg>
struct FacePair {
  std::vector<Real<Cfg>> constant = std::vector<Real<Cfg>>(tensor::fluxConstant<Cfg>::size());
  std::vector<Real<Cfg>> pressure = std::vector<Real<Cfg>>(tensor::fluxDissipation<Cfg>::size());
  std::vector<Real<Cfg>> shear = std::vector<Real<Cfg>>(tensor::fluxDissipation<Cfg>::size());
};

constexpr double Surface = 0.37;
constexpr double Volume = 0.11;

/// What the corrector of a face adds to the state from the transported quantities of the cell
/// (`own`) and of the neighbor (`neighbor`), with the speeds `pressureSpeed` and `shearSpeed`,
/// as a vector over the state.
template <typename Cfg>
std::vector<double> faceRate(const FacePair<Cfg>& pair,
                             const std::vector<double>& own,
                             const std::vector<double>& neighbor,
                             double pressureSpeed,
                             double shearSpeed) {
  const auto constant = init::fluxConstant<Cfg>::view::create(const_cast<Real<Cfg>*>(
      pair.constant.data())); // NOLINT(cppcoreguidelines-pro-type-const-cast)
  const auto pressure = init::fluxDissipation<Cfg>::view::create(const_cast<Real<Cfg>*>(
      pair.pressure.data())); // NOLINT(cppcoreguidelines-pro-type-const-cast)
  const auto shear = init::fluxDissipation<Cfg>::view::create(
      const_cast<Real<Cfg>*>(pair.shear.data())); // NOLINT(cppcoreguidelines-pro-type-const-cast)
  const auto columns = constant.shape(0);
  const auto rows = constant.shape(1);
  std::vector<double> rate(rows);
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t column = 0; column < columns; ++column) {
      const double dissipation =
          pressureSpeed * pressure(column, row) + shearSpeed * shear(column, row);
      rate[row] += own[column] * (constant(column, row) + dissipation) +
                   neighbor[column] * (constant(column, row) - dissipation);
    }
  }
  return rate;
}

/// What a damaged cell of the configuration `Cfg` transports, with the stress `stress` (Voigt)
/// and the velocity `velocity` and nothing else.
template <typename Cfg>
std::vector<double> transported(const Eigen::Matrix<double, 6, 1>& stress,
                                const Eigen::Vector3d& velocity) {
  using Material = model::MaterialOf<Cfg>;
  constexpr auto StressColumn =
      model::roleOffset(Material::TransportGroups, model::FaceRole::Traction);
  constexpr auto VelocityColumn =
      model::roleOffset(Material::TransportGroups, model::FaceRole::Velocity);
  std::vector<double> values(init::fluxConstant<Cfg>::Shape[0]);
  for (std::size_t i = 0; i < 6; ++i) {
    values[StressColumn + i] = stress(static_cast<Eigen::Index>(i));
  }
  for (std::size_t i = 0; i < 3; ++i) {
    values[VelocityColumn + i] = velocity(static_cast<Eigen::Index>(i));
  }
  return values;
}

/// The traction of the stress `stress` (Voigt) on the face with the normal `normal`.
inline Eigen::Vector3d traction(const Eigen::Matrix<double, 6, 1>& stress,
                                const Eigen::Vector3d& normal) {
  Eigen::Matrix3d tensor;
  tensor << stress(0), stress(3), stress(5), stress(3), stress(1), stress(4), stress(5), stress(4),
      stress(2);
  return tensor * normal;
}

/// The coordinates of the face with the rows normal, tangent1, tangent2.
inline Eigen::Matrix3d faceFrame(const Face& face) {
  Eigen::Matrix3d frame;
  for (std::size_t i = 0; i < 3; ++i) {
    const auto column = static_cast<Eigen::Index>(i);
    frame(0, column) = face.normal[i];
    frame(1, column) = face.tangent1[i];
    frame(2, column) = face.tangent2[i];
  }
  return frame;
}

/// Checks that a coupled face of a damaged cell of the configuration `Cfg` towards a neighbor of
/// the impedance `neighborImpedance` (in the coordinates of the face) and the conductance
/// `conductance` applies the Godunov state between the two: the rate of the velocity is minus the
/// traction at the face over the density, the one of the strain minus the symmetric gradient of the
/// velocity at the face, both times the scale of the face. Returns the rate of the velocity in the
/// coordinates of the face.
template <typename Cfg>
Eigen::Vector3d checkGodunovRate(const Eigen::Matrix4d& neighborImpedance,
                                 double conductance,
                                 const Eigen::Matrix<double, 6, 1>& neighborStress,
                                 const Eigen::Vector3d& neighborVelocity) {
  using Material = model::MaterialOf<Cfg>;
  using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, Material>;
  const auto material = damagedMaterial();
  const auto face = generalFace();

  FacePair<Cfg> pair;
  Setup::assembleCoupledFaceFlux(Surface,
                                 Volume,
                                 face.normal,
                                 face.tangent1,
                                 face.tangent2,
                                 material,
                                 neighborImpedance,
                                 conductance,
                                 pair.constant.data(),
                                 pair.pressure.data(),
                                 pair.shear.data());

  Eigen::Matrix<double, 6, 1> ownStress;
  ownStress << 1.3e6, -2.1e6, 0.4e6, 0.9e6, -0.6e6, 1.7e6;
  const Eigen::Vector3d ownVelocity(0.31, -0.12, 0.57);
  const auto own = transported<Cfg>(ownStress, ownVelocity);
  const auto neighbor = transported<Cfg>(neighborStress, neighborVelocity);
  const auto rate = faceRate<Cfg>(pair,
                                  own,
                                  neighbor,
                                  std::sqrt((material.lambda0 + 2 * material.mu0) / material.rho),
                                  std::sqrt(material.mu0 / material.rho));

  // the state at the face, in its coordinates
  const auto frame = faceFrame(face);
  const Eigen::Vector3d normal = frame.row(0).transpose();
  const auto godunov =
      model::interfaceGodunov(model::faceImpedance(material), neighborImpedance, conductance);
  Eigen::Matrix<double, 8, 1> ownInterface = Eigen::Matrix<double, 8, 1>::Zero();
  Eigen::Matrix<double, 8, 1> neighborInterface = Eigen::Matrix<double, 8, 1>::Zero();
  ownInterface.head<3>() = frame * traction(ownStress, normal);
  ownInterface.segment<3>(4) = frame * ownVelocity;
  neighborInterface.head<3>() = frame * traction(neighborStress, normal);
  neighborInterface.segment<3>(4) = frame * neighborVelocity;
  const Eigen::Matrix<double, 8, 1> state =
      godunov.local * ownInterface + godunov.neighbor * neighborInterface;
  const Eigen::Vector3d faceTraction = frame.transpose() * state.head<3>();
  const Eigen::Vector3d faceVelocity = frame.transpose() * state.segment<3>(4);

  const double faceScale = -2.0 * Surface / (6.0 * Volume);
  constexpr auto StrainRow = model::roleOffset(Material::PrimaryGroups, model::FaceRole::Traction);
  constexpr auto VelocityRow =
      model::roleOffset(Material::PrimaryGroups, model::FaceRole::Velocity);
  // the symmetric gradient of the velocity at the face, in Voigt order
  const Eigen::Matrix3d gradient = faceVelocity * normal.transpose();
  const Eigen::Matrix3d symmetric = 0.5 * (gradient + gradient.transpose());
  const std::array<double, 6> strainRate{symmetric(0, 0),
                                         symmetric(1, 1),
                                         symmetric(2, 2),
                                         symmetric(0, 1),
                                         symmetric(1, 2),
                                         symmetric(0, 2)};
  const double strainScale = std::abs(faceScale) * faceVelocity.norm();
  for (std::size_t i = 0; i < 6; ++i) {
    CAPTURE(i);
    CHECK(rate[StrainRow + i] ==
          doctest::Approx(-faceScale * strainRate[i]).epsilon(1e-10).scale(strainScale));
  }
  const double velocityScale = std::abs(faceScale) * faceTraction.norm() / material.rho;
  for (std::size_t i = 0; i < 3; ++i) {
    CAPTURE(i);
    CHECK(rate[VelocityRow + i] ==
          doctest::Approx(-faceScale * faceTraction(static_cast<Eigen::Index>(i)) / material.rho)
              .epsilon(1e-10)
              .scale(velocityScale));
  }
  Eigen::Vector3d velocityRate;
  for (std::size_t i = 0; i < 3; ++i) {
    velocityRate(static_cast<Eigen::Index>(i)) = rate[VelocityRow + i];
  }
  return frame * velocityRate;
}

} // namespace damagecoupling

TEST_CASE(
    "Towards its own undamaged material, a coupled face of a damaged cell is its upwind face") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagecoupling::damagedMaterial();
      const auto face = damagecoupling::generalFace();

      damagecoupling::FacePair<Cfg> upwind;
      Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                       0,
                                       damagecoupling::Surface,
                                       damagecoupling::Volume,
                                       face.normal,
                                       face.tangent1,
                                       face.tangent2,
                                       material,
                                       upwind.constant.data(),
                                       upwind.pressure.data(),
                                       upwind.shear.data(),
                                       true);
      damagecoupling::FacePair<Cfg> coupled;
      // two solids: a sealed face
      Setup::assembleCoupledFaceFlux(damagecoupling::Surface,
                                     damagecoupling::Volume,
                                     face.normal,
                                     face.tangent1,
                                     face.tangent2,
                                     material,
                                     model::faceImpedance(material),
                                     0.0,
                                     coupled.constant.data(),
                                     coupled.pressure.data(),
                                     coupled.shear.data());

      const auto compare = [](const std::vector<Real<Cfg>>& expected,
                              const std::vector<Real<Cfg>>& actual) {
        double scale = 0;
        for (const auto value : expected) {
          scale = std::max(scale, std::abs(static_cast<double>(value)));
        }
        const double tolerance = std::is_same_v<Real<Cfg>, float> ? 1e-5 : 1e-12;
        for (std::size_t i = 0; i < expected.size(); ++i) {
          CAPTURE(i);
          CHECK(static_cast<double>(actual[i]) ==
                doctest::Approx(static_cast<double>(expected[i])).epsilon(tolerance).scale(scale));
        }
      };
      compare(upwind.constant, coupled.constant);
      compare(upwind.pressure, coupled.pressure);
      compare(upwind.shear, coupled.shear);
    }
  });
}

TEST_CASE("A coupled face of a damaged cell applies the Godunov state of the two materials") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      Eigen::Matrix<double, 6, 1> neighborStress;
      neighborStress << -0.7e6, 1.1e6, 2.3e6, -0.4e6, 0.8e6, -1.2e6;
      const Eigen::Vector3d neighborVelocity(-0.22, 0.45, 0.09);

      SUBCASE("an elastic neighbor of another impedance") {
        model::ElasticMaterial elastic{};
        elastic.rho = 2200.0;
        elastic.lambda = 1.1e10;
        elastic.mu = 0.9e10;
        damagecoupling::checkGodunovRate<Cfg>(
            model::faceImpedance(elastic), 0.0, neighborStress, neighborVelocity);
      }

      SUBCASE("an acoustic neighbor, along which the cell slides freely") {
        model::AcousticMaterial acoustic{};
        acoustic.rho = 1000.0;
        acoustic.lambda = 2.25e9;
        // as the conversion hands it over: the pressure as an isotropic stress
        Eigen::Matrix<double, 6, 1> pressure;
        pressure << 0.6e6, 0.6e6, 0.6e6, 0.0, 0.0, 0.0;
        const auto conductance = model::seriesConductance(
            model::sideConductance(damagecoupling::damagedMaterial(), true),
            model::sideConductance(acoustic, true));
        const auto rate = damagecoupling::checkGodunovRate<Cfg>(
            model::faceImpedance(acoustic), conductance, pressure, neighborVelocity);
        // no shear traction at the face: the tangential velocity changes not through it
        const double scale = std::abs(rate(0));
        CHECK(rate(1) == doctest::Approx(0.0).scale(scale).epsilon(1e-10));
        CHECK(rate(2) == doctest::Approx(0.0).scale(scale).epsilon(1e-10));
      }
    }
  });
}

} // namespace seissol::unit_test
