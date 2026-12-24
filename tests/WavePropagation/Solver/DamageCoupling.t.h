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
      // the matrices share their layout, which stores no rows and columns of zeros
      if (!constant.isInRange(column, row)) {
        continue;
      }
      const double dissipation =
          pressureSpeed * pressure(column, row) + shearSpeed * shear(column, row);
      rate[row] += own[column] * (constant(column, row) + dissipation) +
                   neighbor[column] * (constant(column, row) - dissipation);
    }
  }
  return rate;
}

/// What a damaged cell of the configuration `Cfg` transports, with the stress `stress` (Voigt),
/// the velocity `velocity`, the strain `strain` (Voigt), and nothing else.
template <typename Cfg>
std::vector<double>
    transported(const Eigen::Matrix<double, 6, 1>& stress,
                const Eigen::Vector3d& velocity,
                const Eigen::Matrix<double, 6, 1>& strain = Eigen::Matrix<double, 6, 1>::Zero()) {
  using Material = model::MaterialOf<Cfg>;
  static_assert(Material::TransportGroups[0].name == "eps");
  constexpr auto StressColumn =
      model::roleOffset(Material::TransportGroups, model::FaceRole::Traction);
  constexpr auto VelocityColumn =
      model::roleOffset(Material::TransportGroups, model::FaceRole::Velocity);
  std::vector<double> values(init::fluxConstant<Cfg>::Shape[0]);
  for (std::size_t i = 0; i < 6; ++i) {
    values[i] = strain(static_cast<Eigen::Index>(i));
    values[StressColumn + i] = stress(static_cast<Eigen::Index>(i));
  }
  for (std::size_t i = 0; i < 3; ++i) {
    values[VelocityColumn + i] = velocity(static_cast<Eigen::Index>(i));
  }
  return values;
}

/// The stress (Voigt) of the strain `strain` (Voigt) in `material` while it is undamaged.
inline Eigen::Matrix<double, 6, 1> undamagedStress(const model::DamageMaterial& material,
                                                   const Eigen::Matrix<double, 6, 1>& strain) {
  Eigen::Matrix<double, 6, 1> stress = 2 * material.mu0 * strain;
  stress.head<3>().array() += material.lambda0 * strain.head<3>().sum();
  return stress;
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

/// Checks that a face of a damaged cell of the configuration `Cfg` and the density `rho` adds the
/// rate `rate` to its state that the traction `faceTraction` and the velocity `faceVelocity` at the
/// face give: the rate of the velocity is minus the traction over the density, the one of the
/// strain minus the symmetric gradient of the velocity, both times the scale of the face.
template <typename Cfg>
void checkFaceRate(const std::vector<double>& rate,
                   const Face& face,
                   double rho,
                   const Eigen::Vector3d& faceTraction,
                   const Eigen::Vector3d& faceVelocity) {
  using Material = model::MaterialOf<Cfg>;
  constexpr auto StrainRow = model::roleOffset(Material::PrimaryGroups, model::FaceRole::Traction);
  constexpr auto VelocityRow =
      model::roleOffset(Material::PrimaryGroups, model::FaceRole::Velocity);
  const double faceScale = -2.0 * Surface / (6.0 * Volume);
  const Eigen::Vector3d normal = faceFrame(face).row(0).transpose();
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
  const double velocityScale = std::abs(faceScale) * faceTraction.norm() / rho;
  for (std::size_t i = 0; i < 3; ++i) {
    CAPTURE(i);
    CHECK(rate[VelocityRow + i] ==
          doctest::Approx(-faceScale * faceTraction(static_cast<Eigen::Index>(i)) / rho)
              .epsilon(1e-10)
              .scale(velocityScale));
  }
}

/// Checks that a coupled face of a damaged cell of the configuration `Cfg` towards a neighbor of
/// the impedance `neighborImpedance` (in the coordinates of the face) and the conductance
/// `conductance` applies the Godunov state between the two (checkFaceRate). Returns the rate of the
/// velocity in the coordinates of the face.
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

  checkFaceRate<Cfg>(rate, face, material.rho, faceTraction, faceVelocity);

  constexpr auto VelocityRow =
      model::roleOffset(Material::PrimaryGroups, model::FaceRole::Velocity);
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

TEST_CASE("Both sides of a face between damaged cells of two materials find the same state") {
  bool upwind = true;
  SUBCASE("with the Godunov flux") {}
  SUBCASE("with the Rusanov flux") { upwind = false; }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagecoupling::damagedMaterial();
      auto soft = material;
      soft.rho = 2100.0;
      soft.lambda0 = 0.9e10;
      soft.mu0 = 0.4e10;

      // the face as the neighbor sees it: turned around the second tangent
      const auto face = damagecoupling::generalFace();
      auto turned = face;
      for (std::size_t i = 0; i < 3; ++i) {
        turned.normal[i] = -face.normal[i];
        turned.tangent1[i] = -face.tangent1[i];
      }

      Eigen::Matrix<double, 6, 1> ownStress;
      ownStress << 1.3e6, -2.1e6, 0.4e6, 0.9e6, -0.6e6, 1.7e6;
      const Eigen::Vector3d ownVelocity(0.31, -0.12, 0.57);
      Eigen::Matrix<double, 6, 1> neighborStress;
      neighborStress << -0.7e6, 1.1e6, 2.3e6, -0.4e6, 0.8e6, -1.2e6;
      const Eigen::Vector3d neighborVelocity(-0.22, 0.45, 0.09);
      const auto own = damagecoupling::transported<Cfg>(ownStress, ownVelocity);
      const auto neighbor = damagecoupling::transported<Cfg>(neighborStress, neighborVelocity);

      // the speeds of a step, the larger ones of the two sides, lowered by the damage of either
      const double softening = 0.8;
      const double pressureSpeed =
          softening * std::max(material.getPWaveSpeed(), soft.getPWaveSpeed());
      const double shearSpeed =
          softening * std::max(material.getSWaveSpeed(), soft.getSWaveSpeed());
      const auto rateOf = [&](const damagecoupling::Face& side,
                              const auto& ownMaterial,
                              const auto& neighborMaterial,
                              const std::vector<double>& ownTrace,
                              const std::vector<double>& neighborTrace) {
        damagecoupling::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagecoupling::Surface,
                                         damagecoupling::Volume,
                                         side.normal,
                                         side.tangent1,
                                         side.tangent2,
                                         ownMaterial,
                                         neighborMaterial,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         upwind);
        return damagecoupling::faceRate<Cfg>(
            pair, ownTrace, neighborTrace, pressureSpeed, shearSpeed);
      };

      // the state at the face, in its coordinates: the mean of the two sides, and the damping of
      // the Godunov flux between the two undamaged materials, which the softening lowers. The
      // Rusanov flux damps the shear waves of either material like its P waves, and the smaller of
      // what that adds on the two sides comes on top.
      const auto frame = damagecoupling::faceFrame(face);
      const Eigen::Vector3d normal = frame.row(0).transpose();
      const Eigen::Vector3d tractions = frame * damagecoupling::traction(ownStress, normal);
      const Eigen::Vector3d neighborTractions =
          frame * damagecoupling::traction(neighborStress, normal);
      const Eigen::Vector3d velocities = frame * ownVelocity;
      const Eigen::Vector3d neighborVelocities = frame * neighborVelocity;
      Eigen::Vector3d stateTraction = 0.5 * (tractions + neighborTractions);
      Eigen::Vector3d stateVelocity = 0.5 * (velocities + neighborVelocities);
      for (Eigen::Index i = 0; i < 3; ++i) {
        const double impedance =
            material.rho * (i == 0 ? material.getPWaveSpeed() : material.getSWaveSpeed());
        const double softImpedance =
            soft.rho * (i == 0 ? soft.getPWaveSpeed() : soft.getSWaveSpeed());
        double velocityDamping = impedance * softImpedance / (impedance + softImpedance);
        double tractionDamping = 1 / (impedance + softImpedance);
        if (!upwind && i > 0) {
          const double speeds = 0.5 * (material.getPWaveSpeed() - material.getSWaveSpeed());
          const double softSpeeds = 0.5 * (soft.getPWaveSpeed() - soft.getSWaveSpeed());
          velocityDamping += std::min(speeds * material.rho, softSpeeds * soft.rho);
          tractionDamping += std::min(speeds / material.mu0, softSpeeds / soft.mu0);
        }
        stateTraction(i) += softening * velocityDamping * (neighborVelocities(i) - velocities(i));
        stateVelocity(i) += softening * tractionDamping * (neighborTractions(i) - tractions(i));
      }
      const Eigen::Vector3d faceTraction = frame.transpose() * stateTraction;
      const Eigen::Vector3d faceVelocity = frame.transpose() * stateVelocity;

      damagecoupling::checkFaceRate<Cfg>(rateOf(face, material, soft, own, neighbor),
                                         face,
                                         material.rho,
                                         faceTraction,
                                         faceVelocity);
      // on the other side, the traction acts on the opposite normal
      damagecoupling::checkFaceRate<Cfg>(rateOf(turned, soft, material, neighbor, own),
                                         turned,
                                         soft.rho,
                                         -faceTraction,
                                         faceVelocity);
    }
  });
}

TEST_CASE("The Rusanov flux between two damaged materials becomes the one within a material") {
  // Between two materials, the flux damps the jumps of the traction and of the strain in the plane
  // of the face, and within one, that of the whole strain. For an undamaged solid, that is the same
  // as the contrast vanishes.
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagecoupling::damagedMaterial();
      auto nearby = material;
      nearby.rho *= 1 + 1e-10;
      const auto face = damagecoupling::generalFace();

      Eigen::Matrix<double, 6, 1> ownStrain;
      ownStrain << 1.1e-4, -0.7e-4, 0.4e-4, 0.3e-4, -0.5e-4, 0.2e-4;
      Eigen::Matrix<double, 6, 1> neighborStrain;
      neighborStrain << 0.6e-4, 0.2e-4, -0.9e-4, -0.8e-4, 0.1e-4, 0.7e-4;
      const auto own =
          damagecoupling::transported<Cfg>(damagecoupling::undamagedStress(material, ownStrain),
                                           Eigen::Vector3d(0.31, -0.12, 0.57),
                                           ownStrain);
      const auto neighbor = damagecoupling::transported<Cfg>(
          damagecoupling::undamagedStress(material, neighborStrain),
          Eigen::Vector3d(-0.22, 0.45, 0.09),
          neighborStrain);

      const auto rateWith = [&](const auto& neighborMaterial) {
        damagecoupling::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagecoupling::Surface,
                                         damagecoupling::Volume,
                                         face.normal,
                                         face.tangent1,
                                         face.tangent2,
                                         material,
                                         neighborMaterial,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         false);
        return damagecoupling::faceRate<Cfg>(
            pair, own, neighbor, material.getPWaveSpeed(), material.getSWaveSpeed());
      };
      const auto within = rateWith(material);
      const auto between = rateWith(nearby);
      REQUIRE(within.size() == between.size());
      // the rates of the strain and those of the velocity differ in their scale
      constexpr auto VelocityRow =
          model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Velocity);
      const auto scaleOf = [&](std::size_t begin, std::size_t end) {
        double scale = 0;
        for (std::size_t i = begin; i < end; ++i) {
          scale = std::max(scale, std::abs(within[i]));
        }
        return scale;
      };
      const double strainScale = scaleOf(0, VelocityRow);
      const double velocityScale = scaleOf(VelocityRow, within.size());
      for (std::size_t i = 0; i < within.size(); ++i) {
        CAPTURE(i);
        CHECK(between[i] == doctest::Approx(within[i]).epsilon(1e-8).scale(
                                i < VelocityRow ? strainScale : velocityScale));
      }
    }
  });
}

TEST_CASE("A face between damaged cells takes energy out of any jump") {
  // The energy of an undamaged solid, eps : C eps / 2 + rho v^2 / 2, changes at a face by the work
  // of the traction and the velocity of the face on either side, minus the work of the traction of
  // the side on its velocity, which the volume term gives. Of both sides together, that is never
  // positive, whatever the two materials and the two states are.
  bool upwind = true;
  double contrast = 1.0;
  SUBCASE("with the Godunov flux, within a material") {}
  SUBCASE("with the Godunov flux, between two") { contrast = 0.2; }
  SUBCASE("with the Rusanov flux, within a material") { upwind = false; }
  SUBCASE("with the Rusanov flux, between two") {
    upwind = false;
    contrast = 0.2;
  }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      using Strain = Eigen::Matrix<double, 6, 1>;
      const auto stiff = damagecoupling::damagedMaterial();
      auto soft = stiff;
      soft.rho *= contrast == 1.0 ? 1.0 : 0.7;
      soft.lambda0 *= contrast == 1.0 ? 1.0 : 0.5;
      soft.mu0 *= contrast;

      // the face as the neighbor sees it: turned around the second tangent
      const auto face = damagecoupling::generalFace();
      auto turned = face;
      for (std::size_t i = 0; i < 3; ++i) {
        turned.normal[i] = -face.normal[i];
        turned.tangent1[i] = -face.tangent1[i];
      }
      const double pressureSpeed = std::max(stiff.getPWaveSpeed(), soft.getPWaveSpeed());
      const double shearSpeed = std::max(stiff.getSWaveSpeed(), soft.getSWaveSpeed());
      const double faceScale = 2.0 * damagecoupling::Surface / (6.0 * damagecoupling::Volume);

      constexpr auto StrainRow =
          model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Traction);
      constexpr auto VelocityRow =
          model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Velocity);
      // the rate of the energy of one side, and the size of its terms
      const auto energyRate = [&](const damagecoupling::Face& side,
                                  const auto& material,
                                  const auto& neighborMaterial,
                                  const Strain& strain,
                                  const Eigen::Vector3d& velocity,
                                  const Strain& neighborStrain,
                                  const Eigen::Vector3d& neighborVelocity) {
        damagecoupling::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagecoupling::Surface,
                                         damagecoupling::Volume,
                                         side.normal,
                                         side.tangent1,
                                         side.tangent2,
                                         material,
                                         neighborMaterial,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         upwind);
        const Strain stress = damagecoupling::undamagedStress(material, strain);
        const auto rate = damagecoupling::faceRate<Cfg>(
            pair,
            damagecoupling::transported<Cfg>(stress, velocity, strain),
            damagecoupling::transported<Cfg>(
                damagecoupling::undamagedStress(neighborMaterial, neighborStrain),
                neighborVelocity,
                neighborStrain),
            pressureSpeed,
            shearSpeed);
        const Eigen::Vector3d normal = damagecoupling::faceFrame(side).row(0).transpose();
        double energy = -faceScale * damagecoupling::traction(stress, normal).dot(velocity);
        double size = std::abs(energy);
        for (std::size_t i = 0; i < 6; ++i) {
          const double work =
              (i < 3 ? 1.0 : 2.0) * stress(static_cast<Eigen::Index>(i)) * rate[StrainRow + i];
          energy += work;
          size += std::abs(work);
        }
        for (std::size_t i = 0; i < 3; ++i) {
          const double work =
              material.rho * velocity(static_cast<Eigen::Index>(i)) * rate[VelocityRow + i];
          energy += work;
          size += std::abs(work);
        }
        return std::array<double, 2>{energy, size};
      };

      // states whose terms are of one size, from a fixed sequence
      double phase = 0;
      const auto next = [&]() {
        phase += 1.0;
        return std::sin(12.9898 * phase * phase + 4.1414 * phase);
      };
      for (std::size_t sample = 0; sample < 50; ++sample) {
        CAPTURE(sample);
        Strain ownStrain;
        Strain neighborStrain;
        Eigen::Vector3d ownVelocity;
        Eigen::Vector3d neighborVelocity;
        for (Eigen::Index i = 0; i < 6; ++i) {
          ownStrain(i) = 1e-4 * next();
          // every other time, the strain alone jumps, and little
          neighborStrain(i) = sample % 2 == 0 ? 1e-4 * next() : ownStrain(i) + 1e-6 * next();
        }
        for (Eigen::Index i = 0; i < 3; ++i) {
          ownVelocity(i) = 0.4 * next();
          neighborVelocity(i) = sample % 2 == 0 ? 0.4 * next() : ownVelocity(i);
        }
        const auto own =
            energyRate(face, stiff, soft, ownStrain, ownVelocity, neighborStrain, neighborVelocity);
        const auto neighbor = energyRate(
            turned, soft, stiff, neighborStrain, neighborVelocity, ownStrain, ownVelocity);
        CHECK(own[0] + neighbor[0] <= 1e-12 * (own[1] + neighbor[1]));
      }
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
