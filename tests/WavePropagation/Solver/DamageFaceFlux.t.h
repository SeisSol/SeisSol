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
#include "WavePropagation/Solver/NonLinearCK/FaceMirror.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace damagefaceflux {

using initializer::parameters::FluxSetting;
using initializer::parameters::NumericalFlux;

/// A flux with all parts: some of the Godunov flux, with less of its damping in each direction, and
/// some of the damping of the Rusanov flux.
inline FluxSetting mixedFlux() {
  return {.flux = NumericalFlux::Mixed,
          .gpart = 0.7,
          .rpart = 0.2,
          .damping = {0.9, 0.5, 0.7, 0.3, 1.0, 1.0}};
}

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

/// The components of the tensor `tensor` in Voigt order.
inline Eigen::Matrix<double, 6, 1> voigt(const Eigen::Matrix3d& tensor) {
  Eigen::Matrix<double, 6, 1> components;
  components << tensor(0, 0), tensor(1, 1), tensor(2, 2), tensor(0, 1), tensor(1, 2), tensor(0, 2);
  return components;
}

/// The strain or stress `tensor` (Voigt) on the other side of a mirror in the face with the
/// coordinates `frame`: the part between the normal and a direction has the opposite sign where the
/// solid is free along this direction.
inline Eigen::Matrix<double, 6, 1> mirrored(const Eigen::Matrix<double, 6, 1>& tensor,
                                            const Eigen::Matrix3d& frame,
                                            const model::FaceMirror& mirror) {
  Eigen::Matrix3d full;
  for (Eigen::Index i = 0; i < 3; ++i) {
    full.col(i) = traction(tensor, Eigen::Vector3d::Unit(i));
  }
  Eigen::Matrix3d inFace = frame * full * frame.transpose();
  for (std::size_t direction = 0; direction < 3; ++direction) {
    if (!mirror.held[direction]) {
      const auto i = static_cast<Eigen::Index>(direction);
      inFace(0, i) = -inFace(0, i);
      inFace(i, 0) = inFace(0, i);
    }
  }
  return voigt(frame.transpose() * inFace * frame);
}

/// The mirror number `number` of the eight: the solid is held along the normal and along each of
/// the tangents, or not.
inline model::FaceMirror mirrorNumber(std::size_t number) {
  model::FaceMirror mirror;
  for (std::size_t direction = 0; direction < 3; ++direction) {
    mirror.held[direction] = ((number >> direction) & 1U) != 0;
  }
  return mirror;
}

/// Checks that a face of a damaged cell of the configuration `Cfg` and the density `rho` adds the
/// rate `rate` to its state that the traction `faceTraction` and the velocity `faceVelocity` at the
/// face give: the rate of the velocity is minus the traction over the density, the one of the
/// strain minus the symmetric gradient of the velocity, both times the scale of the face; up to
/// rounding, relative to a traction and a velocity of the sizes `tractionSize` and `velocitySize`.
template <typename Cfg>
void checkFaceRate(const std::vector<double>& rate,
                   const Face& face,
                   double rho,
                   const Eigen::Vector3d& faceTraction,
                   const Eigen::Vector3d& faceVelocity,
                   double tractionSize,
                   double velocitySize) {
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
  const double strainScale = std::abs(faceScale) * velocitySize;
  for (std::size_t i = 0; i < 6; ++i) {
    CAPTURE(i);
    CHECK(rate[StrainRow + i] ==
          doctest::Approx(-faceScale * strainRate[i]).epsilon(1e-10).scale(strainScale));
  }
  const double velocityScale = std::abs(faceScale) * tractionSize / rho;
  for (std::size_t i = 0; i < 3; ++i) {
    CAPTURE(i);
    CHECK(rate[VelocityRow + i] ==
          doctest::Approx(-faceScale * faceTraction(static_cast<Eigen::Index>(i)) / rho)
              .epsilon(1e-10)
              .scale(velocityScale));
  }
}

} // namespace damagefaceflux

TEST_CASE("Both sides of a face between damaged cells of two materials find the same state") {
  damagefaceflux::FluxSetting flux{};
  SUBCASE("with the Godunov flux") {}
  SUBCASE("with the Rusanov flux") { flux.flux = damagefaceflux::NumericalFlux::Rusanov; }
  SUBCASE("with a flux of all parts") { flux = damagefaceflux::mixedFlux(); }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagefaceflux::damagedMaterial();
      auto soft = material;
      soft.rho = 2100.0;
      soft.lambda0 = 0.9e10;
      soft.mu0 = 0.4e10;

      // the face as the neighbor sees it: turned around the second tangent
      const auto face = damagefaceflux::generalFace();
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
      const auto own = damagefaceflux::transported<Cfg>(ownStress, ownVelocity);
      const auto neighbor = damagefaceflux::transported<Cfg>(neighborStress, neighborVelocity);

      // the speeds of a step, the larger ones of the two sides, lowered by the damage of either
      const double softening = 0.8;
      const double pressureSpeed =
          softening * std::max(material.getPWaveSpeed(), soft.getPWaveSpeed());
      const double shearSpeed =
          softening * std::max(material.getSWaveSpeed(), soft.getSWaveSpeed());
      const auto rateOf = [&](const damagefaceflux::Face& side,
                              const auto& ownMaterial,
                              const auto& neighborMaterial,
                              const std::vector<double>& ownTrace,
                              const std::vector<double>& neighborTrace) {
        damagefaceflux::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagefaceflux::Surface,
                                         damagefaceflux::Volume,
                                         side.normal,
                                         side.tangent1,
                                         side.tangent2,
                                         ownMaterial,
                                         neighborMaterial,
                                         std::nullopt,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         flux);
        return damagefaceflux::faceRate<Cfg>(
            pair, ownTrace, neighborTrace, pressureSpeed, shearSpeed);
      };

      // the state at the face, in its coordinates: the mean of the two sides, and the damping of
      // the Godunov flux between the two undamaged materials, which the softening lowers, with its
      // share in the flux and the shares of its parts. The Rusanov flux damps the shear waves of
      // either material like its P waves, and the smaller of what that adds on the two sides comes
      // on top.
      const auto frame = damagefaceflux::faceFrame(face);
      const Eigen::Vector3d normal = frame.row(0).transpose();
      const Eigen::Vector3d tractions = frame * damagefaceflux::traction(ownStress, normal);
      const Eigen::Vector3d neighborTractions =
          frame * damagefaceflux::traction(neighborStress, normal);
      const Eigen::Vector3d velocities = frame * ownVelocity;
      const Eigen::Vector3d neighborVelocities = frame * neighborVelocity;
      Eigen::Vector3d stateTraction = 0.5 * (tractions + neighborTractions);
      Eigen::Vector3d stateVelocity = 0.5 * (velocities + neighborVelocities);
      for (Eigen::Index i = 0; i < 3; ++i) {
        const double impedance =
            material.rho * (i == 0 ? material.getPWaveSpeed() : material.getSWaveSpeed());
        const double softImpedance =
            soft.rho * (i == 0 ? soft.getPWaveSpeed() : soft.getSWaveSpeed());
        const double godunovVelocity = impedance * softImpedance / (impedance + softImpedance);
        const double godunovTraction = 1 / (impedance + softImpedance);
        const std::size_t direction = i == 0 ? 0 : 1;
        const double rusanov = flux.rusanovFactor();
        double velocityDamping =
            (flux.godunovShare() * flux.damping[direction] + rusanov) * godunovVelocity;
        double tractionDamping =
            (flux.godunovShare() * flux.damping[2 + direction] + rusanov) * godunovTraction;
        if (i > 0) {
          const double speeds = 0.5 * (material.getPWaveSpeed() - material.getSWaveSpeed());
          const double softSpeeds = 0.5 * (soft.getPWaveSpeed() - soft.getSWaveSpeed());
          velocityDamping += rusanov * std::min(speeds * material.rho, softSpeeds * soft.rho);
          tractionDamping += rusanov * std::min(speeds / material.mu0, softSpeeds / soft.mu0);
        }
        stateTraction(i) += softening * velocityDamping * (neighborVelocities(i) - velocities(i));
        stateVelocity(i) += softening * tractionDamping * (neighborTractions(i) - tractions(i));
      }
      const Eigen::Vector3d faceTraction = frame.transpose() * stateTraction;
      const Eigen::Vector3d faceVelocity = frame.transpose() * stateVelocity;

      damagefaceflux::checkFaceRate<Cfg>(rateOf(face, material, soft, own, neighbor),
                                         face,
                                         material.rho,
                                         faceTraction,
                                         faceVelocity,
                                         faceTraction.norm(),
                                         faceVelocity.norm());
      // on the other side, the traction acts on the opposite normal
      damagefaceflux::checkFaceRate<Cfg>(rateOf(turned, soft, material, neighbor, own),
                                         turned,
                                         soft.rho,
                                         -faceTraction,
                                         faceVelocity,
                                         faceTraction.norm(),
                                         faceVelocity.norm());
    }
  });
}

TEST_CASE("The Rusanov flux between two damaged materials becomes the one within a material") {
  // Between two materials, the flux damps the jumps of the traction and of the strain in the plane
  // of the face, and within one, that of the whole strain. For an undamaged solid, that is the same
  // as the contrast vanishes; so it is for a flux that has a part of it.
  damagefaceflux::FluxSetting flux{.flux = damagefaceflux::NumericalFlux::Rusanov};
  SUBCASE("alone") {}
  SUBCASE("as a part of a flux") { flux = damagefaceflux::mixedFlux(); }
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagefaceflux::damagedMaterial();
      auto nearby = material;
      nearby.rho *= 1 + 1e-10;
      const auto face = damagefaceflux::generalFace();

      Eigen::Matrix<double, 6, 1> ownStrain;
      ownStrain << 1.1e-4, -0.7e-4, 0.4e-4, 0.3e-4, -0.5e-4, 0.2e-4;
      Eigen::Matrix<double, 6, 1> neighborStrain;
      neighborStrain << 0.6e-4, 0.2e-4, -0.9e-4, -0.8e-4, 0.1e-4, 0.7e-4;
      const auto own =
          damagefaceflux::transported<Cfg>(damagefaceflux::undamagedStress(material, ownStrain),
                                           Eigen::Vector3d(0.31, -0.12, 0.57),
                                           ownStrain);
      const auto neighbor = damagefaceflux::transported<Cfg>(
          damagefaceflux::undamagedStress(material, neighborStrain),
          Eigen::Vector3d(-0.22, 0.45, 0.09),
          neighborStrain);

      const auto rateWith = [&](const auto& neighborMaterial) {
        damagefaceflux::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagefaceflux::Surface,
                                         damagefaceflux::Volume,
                                         face.normal,
                                         face.tangent1,
                                         face.tangent2,
                                         material,
                                         neighborMaterial,
                                         std::nullopt,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         flux);
        return damagefaceflux::faceRate<Cfg>(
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
  damagefaceflux::FluxSetting flux{};
  double contrast = 1.0;
  SUBCASE("with the Godunov flux, within a material") {}
  SUBCASE("with the Godunov flux, between two") { contrast = 0.2; }
  SUBCASE("with the Rusanov flux, within a material") {
    flux.flux = damagefaceflux::NumericalFlux::Rusanov;
  }
  SUBCASE("with the Rusanov flux, between two") {
    flux.flux = damagefaceflux::NumericalFlux::Rusanov;
    contrast = 0.2;
  }
  SUBCASE("with a flux of all parts, within a material") { flux = damagefaceflux::mixedFlux(); }
  SUBCASE("with a flux of all parts, between two") {
    flux = damagefaceflux::mixedFlux();
    contrast = 0.2;
  }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      using Strain = Eigen::Matrix<double, 6, 1>;
      const auto stiff = damagefaceflux::damagedMaterial();
      auto soft = stiff;
      soft.rho *= contrast == 1.0 ? 1.0 : 0.7;
      soft.lambda0 *= contrast == 1.0 ? 1.0 : 0.5;
      soft.mu0 *= contrast;

      // the face as the neighbor sees it: turned around the second tangent
      const auto face = damagefaceflux::generalFace();
      auto turned = face;
      for (std::size_t i = 0; i < 3; ++i) {
        turned.normal[i] = -face.normal[i];
        turned.tangent1[i] = -face.tangent1[i];
      }
      const double pressureSpeed = std::max(stiff.getPWaveSpeed(), soft.getPWaveSpeed());
      const double shearSpeed = std::max(stiff.getSWaveSpeed(), soft.getSWaveSpeed());
      const double faceScale = 2.0 * damagefaceflux::Surface / (6.0 * damagefaceflux::Volume);

      constexpr auto StrainRow =
          model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Traction);
      constexpr auto VelocityRow =
          model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Velocity);
      // the rate of the energy of one side, and the size of its terms
      const auto energyRate = [&](const damagefaceflux::Face& side,
                                  const auto& material,
                                  const auto& neighborMaterial,
                                  const Strain& strain,
                                  const Eigen::Vector3d& velocity,
                                  const Strain& neighborStrain,
                                  const Eigen::Vector3d& neighborVelocity) {
        damagefaceflux::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(FaceType::Regular,
                                         0,
                                         damagefaceflux::Surface,
                                         damagefaceflux::Volume,
                                         side.normal,
                                         side.tangent1,
                                         side.tangent2,
                                         material,
                                         neighborMaterial,
                                         std::nullopt,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         flux);
        const Strain stress = damagefaceflux::undamagedStress(material, strain);
        const auto rate = damagefaceflux::faceRate<Cfg>(
            pair,
            damagefaceflux::transported<Cfg>(stress, velocity, strain),
            damagefaceflux::transported<Cfg>(
                damagefaceflux::undamagedStress(neighborMaterial, neighborStrain),
                neighborVelocity,
                neighborStrain),
            pressureSpeed,
            shearSpeed);
        const Eigen::Vector3d normal = damagefaceflux::faceFrame(side).row(0).transpose();
        double energy = -faceScale * damagefaceflux::traction(stress, normal).dot(velocity);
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
      const auto next = [&] {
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

TEST_CASE("A face that holds a damaged solid, or lets it move freely, finds its mirror image") {
  // The pair of such a face reads no neighbor, and gives what that of a face between two cells
  // gives with the image as the other side. The velocity is zero at the face where the solid is
  // held, and so is the traction where it is free.
  damagefaceflux::FluxSetting flux{};
  bool godunov = false;
  SUBCASE("with the Godunov flux") { godunov = true; }
  SUBCASE("with the Rusanov flux") { flux.flux = damagefaceflux::NumericalFlux::Rusanov; }
  SUBCASE("with a flux of all parts") { flux = damagefaceflux::mixedFlux(); }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg> && std::is_same_v<Real<Cfg>, double>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
      const auto material = damagefaceflux::damagedMaterial();
      const auto face = damagefaceflux::generalFace();
      const auto frame = damagefaceflux::faceFrame(face);
      const Eigen::Vector3d normal = frame.row(0).transpose();

      Eigen::Matrix<double, 6, 1> strain;
      strain << 1.1e-4, -0.7e-4, 0.4e-4, 0.3e-4, -0.5e-4, 0.2e-4;
      const auto stress = damagefaceflux::undamagedStress(material, strain);
      const Eigen::Vector3d velocity(0.31, -0.12, 0.57);
      const auto own = damagefaceflux::transported<Cfg>(stress, velocity, strain);
      // the speeds of a step, lowered by the damage
      const double softening = 0.8;
      const double pressureSpeed = softening * material.getPWaveSpeed();
      const double shearSpeed = softening * material.getSWaveSpeed();

      const auto rateOf = [&](FaceType faceType,
                              const std::optional<model::FaceMirror>& mirror,
                              const std::vector<double>& neighbor) {
        damagefaceflux::FacePair<Cfg> pair;
        Setup::assembleTabulatedFaceFlux(faceType,
                                         0,
                                         damagefaceflux::Surface,
                                         damagefaceflux::Volume,
                                         face.normal,
                                         face.tangent1,
                                         face.tangent2,
                                         material,
                                         material,
                                         mirror,
                                         pair.constant.data(),
                                         pair.pressure.data(),
                                         pair.shear.data(),
                                         flux);
        return damagefaceflux::faceRate<Cfg>(pair, own, neighbor, pressureSpeed, shearSpeed);
      };

      for (std::size_t number = 0; number < 8; ++number) {
        CAPTURE(number);
        const auto mirror = damagefaceflux::mirrorNumber(number);
        const auto faceType = number == 0 ? FaceType::FreeSurface : FaceType::Dirichlet;
        const auto rate = rateOf(faceType, mirror, std::vector<double>(own.size()));

        Eigen::Vector3d inFace = frame * velocity;
        for (std::size_t direction = 0; direction < 3; ++direction) {
          const auto i = static_cast<Eigen::Index>(direction);
          inFace(i) = mirror.held[direction] ? -inFace(i) : inFace(i);
        }
        const auto image =
            damagefaceflux::transported<Cfg>(damagefaceflux::mirrored(stress, frame, mirror),
                                             frame.transpose() * inFace,
                                             damagefaceflux::mirrored(strain, frame, mirror));
        const auto between = rateOf(FaceType::Regular, std::nullopt, image);
        REQUIRE(rate.size() == between.size());
        // the rates of the strain and those of the velocity differ in their scale
        constexpr auto VelocityRow =
            model::roleOffset(model::MaterialOf<Cfg>::PrimaryGroups, model::FaceRole::Velocity);
        const double faceScale = 2.0 * damagefaceflux::Surface / (6.0 * damagefaceflux::Volume);
        const double strainScale = faceScale * velocity.norm();
        const double velocityScale = faceScale * stress.norm() / material.rho;
        for (std::size_t i = 0; i < rate.size(); ++i) {
          CAPTURE(i);
          CHECK(rate[i] == doctest::Approx(between[i])
                               .epsilon(1e-12)
                               .scale(i < VelocityRow ? strainScale : velocityScale));
        }

        if (godunov) {
          const Eigen::Vector3d tractions = frame * damagefaceflux::traction(stress, normal);
          const Eigen::Vector3d velocities = frame * velocity;
          Eigen::Vector3d faceTraction = Eigen::Vector3d::Zero();
          Eigen::Vector3d faceVelocity = Eigen::Vector3d::Zero();
          for (std::size_t direction = 0; direction < 3; ++direction) {
            const auto i = static_cast<Eigen::Index>(direction);
            const double impedance = material.rho * (direction == 0 ? material.getPWaveSpeed()
                                                                    : material.getSWaveSpeed());
            if (mirror.held[direction]) {
              faceTraction(i) = tractions(i) - softening * impedance * velocities(i);
            } else {
              faceVelocity(i) = velocities(i) - softening * tractions(i) / impedance;
            }
          }
          damagefaceflux::checkFaceRate<Cfg>(rate,
                                             face,
                                             material.rho,
                                             frame.transpose() * faceTraction,
                                             frame.transpose() * faceVelocity,
                                             tractions.norm(),
                                             velocities.norm());
        }
      }
    }
  });
}

TEST_CASE("A Dirichlet condition of a damaged cell is a mirror, or none") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::FluxSolverFromTable<Cfg>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using real = Real<Cfg>;
      constexpr auto Groups = model::MaterialOf<Cfg>::PrimaryGroups;
      constexpr auto Strain = model::roleOffset(Groups, model::FaceRole::Traction);
      constexpr auto Velocity = model::roleOffset(Groups, model::FaceRole::Velocity);
      std::vector<real> offset(tensor::dirichletOffset<Cfg>::size());

      for (std::size_t number = 0; number < 8; ++number) {
        CAPTURE(number);
        const auto expected = damagefaceflux::mirrorNumber(number);
        std::vector<real> data(tensor::dirichletMap<Cfg>::size());
        auto map = init::dirichletMap<Cfg>::view::create(data.data());
        map.setZero();
        for (std::size_t i = 0; i < map.shape(0); ++i) {
          map(i, i) = 1;
        }
        // the identity leaves everything as it is, and is no mirror
        CHECK(!model::mirrorOf<Cfg>(data.data(), offset.data()).has_value());
        for (std::size_t direction = 0; direction < 3; ++direction) {
          const auto turned = expected.held[direction]
                                  ? Velocity + direction
                                  : Strain + model::SymTensor2Traction[direction];
          map(turned, turned) = -1;
        }
        const auto mirror = model::mirrorOf<Cfg>(data.data(), offset.data());
        REQUIRE(mirror.has_value());
        CHECK(mirror->held == expected.held);

        // no other term, and no offset
        for (std::size_t i = 0; i < model::totalExtent(Groups); ++i) {
          for (std::size_t j = 0; j < model::totalExtent(Groups); ++j) {
            CAPTURE(i);
            CAPTURE(j);
            const auto before = map(i, j);
            map(i, j) += static_cast<real>(0.25);
            CHECK(!model::mirrorOf<Cfg>(data.data(), offset.data()).has_value());
            map(i, j) = before;
          }
        }
        offset[Velocity] = static_cast<real>(1e-3);
        CHECK(!model::mirrorOf<Cfg>(data.data(), offset.data()).has_value());
        offset[Velocity] = 0;
      }
    }
  });
}

} // namespace seissol::unit_test
