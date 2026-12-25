// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Equations/Datastructures.h"
#include "Equations/Setup.h" // IWYU pragma: keep
#include "Equations/viscoacoustic/Model/Attenuation.h"
#include "Equations/viscoelastic/Model/Attenuation.h"
#include "Geometry/MeshDefinition.h"
#include "Initializer/BasicTypedefs.h"
#include "Model/Common.h"
#include "Model/CommonDatastructures.h"
#include "Model/FaceCoupling.h"
#include "Model/Quantities.h"
#include "Model/RiemannDamping.h"
#include "Model/RusanovDamping.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>
#include <yateto.h>

namespace seissol::unit_test {

namespace rusanovdampingtest {

/// The scale of the impedances in the tests: a stress divided by it is about as large as a
/// velocity.
constexpr double ImpedanceScale = 1e7;

inline model::ElasticMaterial rock() { return model::ElasticMaterial({2700, 3.2e10, 3.4e10}); }

inline model::ElasticMaterial softRock() { return model::ElasticMaterial({2400, 1.1e10, 1.9e10}); }

inline model::AcousticMaterial water() { return model::AcousticMaterial({1000, 2.25e9}); }

inline model::AcousticMaterial brine() { return model::AcousticMaterial({1200, 3e9}); }

/// Anisotropic solids without any symmetry, of the magnitudes of rock.
inline model::AnisotropicMaterial triclinic() {
  return model::AnisotropicMaterial({2700, 98e9, 35e9, 33e9,   2e9,   -1e9, 1.5e9, 96e9,
                                     34e9, 1e9,  2e9,  -1.5e9, 99e9,  -2e9, 1e9,   2e9,
                                     31e9, 1e9,  -1e9, 33e9,   0.5e9, 32e9});
}

inline model::AnisotropicMaterial softTriclinic() {
  return model::AnisotropicMaterial({2300, 40e9, 18e9, 17e9, -1.5e9, 2e9, 1e9,  44e9,
                                     19e9, -2e9, 1e9,  1e9,  38e9,   1e9, -1e9, 1.5e9,
                                     11e9, -1e9, 1e9,  12e9, 0.7e9,  13e9});
}

/// A rock with the unrelaxed moduli and the relaxation of the quality factor `quality` of the S
/// waves and twice that of the P waves.
inline model::ViscoElasticMaterial<3> relaxing(const model::ElasticMaterial& rock, double quality) {
  model::ViscoElasticMaterial<3> material(rock);
  material.qp = 2 * quality;
  material.qs = quality;
  physics::fitAttenuation(material, 1, 100);
  return material;
}

inline model::ViscoAcousticMaterial<3> relaxing(const model::AcousticMaterial& fluid,
                                                double quality) {
  model::ViscoAcousticMaterial<3> material(fluid);
  material.qp = quality;
  physics::fitAttenuation(material, 1, 100);
  return material;
}

inline Eigen::Vector3d vectorOf(const CoordinateT& v) { return {v[0], v[1], v[2]}; }

inline CoordinateT coordinatesOf(const Eigen::Vector3d& v) { return {v(0), v(1), v(2)}; }

/// A face as one of its cells sees it: with the normal that points out of the cell, and with
/// tangents of the cell's own.
struct Side {
  CoordinateT normal{};
  CoordinateT tangent1{};
  CoordinateT tangent2{};

  Side(const Eigen::Vector3d& n, const Eigen::Vector3d& other)
      : normal(coordinatesOf(n)), tangent1(coordinatesOf(n.cross(other).normalized())),
        tangent2(coordinatesOf(n.cross(n.cross(other).normalized()))) {}

  [[nodiscard]] std::array<double, 36> bond() const {
    std::array<double, 36> matrix{};
    model::getBondMatrix(normal, tangent1, tangent2, matrix);
    return matrix;
  }
};

/// A face in general position, from the side of a cell and from the one of its neighbor.
inline Side cellSide() { return {Eigen::Vector3d(1, -2, 3).normalized(), {0, 0, 1}}; }

inline Side neighborSide() { return {-Eigen::Vector3d(1, -2, 3).normalized(), {1, 2, 0}}; }

/// The parts of a flux (see FluxSetting).
struct FluxParts {
  double godunovShare;
  model::DampingShares shares;
  double rusanovFactor;
};

/// The Rusanov flux, the Godunov flux without the damping of the tangential traction jumps and with
/// a tenth of the damping of the Rusanov flux, and mixtures with the centered flux.
inline std::vector<FluxParts> fluxes() {
  return {{.godunovShare = 0, .shares = model::UpwindDamping, .rusanovFactor = 1},
          {.godunovShare = 1, .shares = {1, 1, 1, 0, 1, 1}, .rusanovFactor = 0.1},
          {.godunovShare = 0.5, .shares = {0.3, 0.7, 0.5, 0, 0.9, 0.2}, .rusanovFactor = 0.2},
          {.godunovShare = 0, .shares = model::UpwindDamping, .rusanovFactor = 0.3},
          {.godunovShare = 0.8, .shares = model::UpwindDamping, .rusanovFactor = 0.7}};
}

/// The quantities of a cell, the memory variables of all mechanisms among them.
template <typename MaterialT>
constexpr auto CountOf = static_cast<unsigned>(MaterialT::NumQuantities);

/// A matrix of the quantities of a cell that is stored transposed.
struct Transposed {
  unsigned count;
  std::vector<double> data;
  yateto::DenseTensorView<2, double, unsigned> view;

  explicit Transposed(unsigned count)
      : count(count), data(static_cast<std::size_t>(count) * count),
        view(data.data(), {count, count}) {}

  [[nodiscard]] Eigen::MatrixXd matrix() const {
    return Eigen::Map<const Eigen::MatrixXd>(data.data(), count, count).transpose();
  }
};

/// The Jacobian of the material `material` along the normal of the face seen from `side`, in the
/// coordinates of the face.
template <typename MaterialT>
Eigen::MatrixXd jacobian(const Side& side, const MaterialT& material) {
  Transposed result(CountOf<MaterialT>);
  model::MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(
      model::getRotatedMaterialCoefficients(side.bond(), material), 0, result.view);
  if constexpr (MaterialT::Mechanisms > 0) {
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      model::MaterialSetup<MaterialT>::getTransposedAnelasticCoefficientMatrix(
          material.omega[mech], 0, mech, result.view);
    }
  }
  return result.matrix();
}

/// Turns matrices that act on the quantities of a cell from the coordinates of the face into the
/// global ones.
struct Rotation {
  Eigen::MatrixXd toGlobal;
  Eigen::MatrixXd toFace;

  [[nodiscard]] Eigen::MatrixXd operator()(const Eigen::MatrixXd& matrix) const {
    return toGlobal * matrix * toFace;
  }
};

/// The rotation for the material `MaterialT` and the face seen from `side`.
template <typename MaterialT>
Rotation rotationOf(const Side& side) {
  const auto rotation = [&](const auto& groups) -> Rotation {
    return {.toGlobal =
                model::quantityRotation<false>(groups, side.normal, side.tangent1, side.tangent2),
            .toFace =
                model::quantityRotation<true>(groups, side.normal, side.tangent1, side.tangent2)};
  };
  if constexpr (MaterialT::Mechanisms > 0) {
    return rotation(model::withMechanisms<MaterialT::Mechanisms>(MaterialT::PrimaryGroups,
                                                                 MaterialT::MechanismGroups));
  } else {
    return rotation(MaterialT::PrimaryGroups);
  }
}

/// The flux out of a cell in the global coordinates: from the quantities of the cell, and from
/// those of the neighbor.
struct Flux {
  Eigen::MatrixXd fromCell;
  Eigen::MatrixXd fromNeighbor;
};

/// What makes up a flux in the coordinates of the face: the state at the face, from the quantities
/// of the cell and from those of the neighbor, and the corrections of the flux.
struct FaceState {
  Transposed local;
  Transposed neighbor;
  Transposed correctionLocal;
  Transposed correctionNeighbor;

  explicit FaceState(unsigned count)
      : local(count), neighbor(count), correctionLocal(count), correctionNeighbor(count) {}

  /// Lets the memory variables of the material `material` follow the corrections.
  template <typename MaterialT>
  void addMemory(const MaterialT& material) {
    if constexpr (MaterialT::Mechanisms > 0) {
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        for (auto* correction : {&correctionLocal, &correctionNeighbor}) {
          model::MaterialSetup<MaterialT>::addAnelasticCorrection(
              material, material.omega[mech], mech, correction->view);
        }
      }
    }
  }

  /// The flux with the Jacobian `normal`.
  [[nodiscard]] Flux flux(const Rotation& rotation, const Eigen::MatrixXd& normal) const {
    return {.fromCell = rotation(normal * local.matrix() + correctionLocal.matrix()),
            .fromNeighbor = rotation(normal * neighbor.matrix() + correctionNeighbor.matrix())};
  }
};

/// The Godunov flux between two materials, out of the cell of the material `local`.
template <typename MaterialT, typename NeighborT>
Flux godunovFlux(const Side& side, const MaterialT& local, const NeighborT& neighbor) {
  FaceState state(CountOf<MaterialT>);
  model::getFaceGodunovState(
      side.bond(), local, neighbor, FaceType::Regular, state.local.view, state.neighbor.view);
  return state.flux(rotationOf<MaterialT>(side), jacobian(side, local));
}

/// The flux `parts` between two materials, out of the cell of the material `local`.
template <typename MaterialT, typename NeighborT>
Flux fluxAtJump(const Side& side,
                const MaterialT& local,
                const NeighborT& neighbor,
                const FluxParts& parts) {
  FaceState state(CountOf<MaterialT>);
  model::getFaceGodunovState(
      side.bond(), local, neighbor, FaceType::Regular, state.local.view, state.neighbor.view);
  const auto damping = model::rusanovDamping<model::RiemannQuantitiesOf<MaterialT>>(
      side.bond(), local, local.getMaxWaveSpeed(), neighbor, neighbor.getMaxWaveSpeed());
  model::addRusanovDamping<MaterialT>(damping,
                                      parts.godunovShare,
                                      parts.shares,
                                      parts.rusanovFactor,
                                      state.local.view,
                                      state.neighbor.view,
                                      state.correctionLocal.view,
                                      state.correctionNeighbor.view);
  state.addMemory(local);
  return state.flux(rotationOf<MaterialT>(side), jacobian(side, local));
}

/// The damping of the Rusanov flux within the material `material`, as corrections of the flux: of
/// the jumps of all quantities but the memory variables, which follow it.
template <typename MaterialT>
void addDampingWithin(FaceState& state, const MaterialT& material, double factor) {
  for (std::size_t i = 0; i < MaterialT::NumElasticQuantities; ++i) {
    state.correctionLocal.view(i, i) = factor * material.getMaxWaveSpeed() / 2;
    state.correctionNeighbor.view(i, i) = -factor * material.getMaxWaveSpeed() / 2;
  }
  state.addMemory(material);
}

/// The flux `parts` within the material `material`.
template <typename MaterialT>
Flux fluxWithin(const Side& side, const MaterialT& material, const FluxParts& parts) {
  FaceState state(CountOf<MaterialT>);
  model::getFaceGodunovState(
      side.bond(), material, material, FaceType::Regular, state.local.view, state.neighbor.view);
  model::scaleRiemannDamping<MaterialT>(state.local.view, state.neighbor.view, parts.shares);
  addDampingWithin(state, material, parts.rusanovFactor);
  const auto rotation = rotationOf<MaterialT>(side);
  const auto normal = jacobian(side, material);
  auto flux = state.flux(rotation, parts.godunovShare * normal);
  const Eigen::MatrixXd centered = (1 - parts.godunovShare) / 2 * rotation(normal);
  flux.fromCell += centered;
  flux.fromNeighbor += centered;
  return flux;
}

/// The stress (xx, yy, zz, xy, yz, xz) of the strain tensor `strain` in the solid `solid`.
inline Eigen::VectorXd stressOf(const model::Material& solid, const Eigen::Matrix3d& strain) {
  constexpr std::array<std::array<int, 2>, 6> Pairs{
      {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
  std::array<double, 81> stiffness{};
  solid.getFullStiffnessTensor(stiffness);
  Eigen::VectorXd stress = Eigen::VectorXd::Zero(6);
  for (int row = 0; row < 6; ++row) {
    for (int k = 0; k < 3; ++k) {
      for (int l = 0; l < 3; ++l) {
        stress(row) += stiffness[Pairs[row][0] + 3 * Pairs[row][1] + 9 * k + 27 * l] * strain(k, l);
      }
    }
  }
  return stress;
}

/// The stiffness matrix of the solid `solid`: from the strains (the shear strains twice) to the
/// stresses.
inline Eigen::MatrixXd stiffnessOf(const model::Material& solid) {
  Eigen::MatrixXd stiffness(6, 6);
  for (int column = 0; column < 6; ++column) {
    Eigen::VectorXd unit = Eigen::VectorXd::Unit(6, column);
    unit.tail(3) /= 2;
    Eigen::Matrix3d strain;
    strain << unit(0), unit(3), unit(5), unit(3), unit(1), unit(4), unit(5), unit(4), unit(2);
    stiffness.col(column) = stressOf(solid, strain);
  }
  return stiffness;
}

/// The matrix E of the energy density q E q / 2 of the solid `solid`.
inline Eigen::MatrixXd energyOf(const model::Material& solid) {
  Eigen::MatrixXd energy = solid.rho * Eigen::MatrixXd::Identity(9, 9);
  energy.topLeftCorner(6, 6) = stiffnessOf(solid).inverse();
  return energy;
}

/// The matrix E of the energy density q E q / 2 of the fluid `fluid`.
inline Eigen::MatrixXd energyOf(const model::AcousticMaterial& fluid) {
  Eigen::MatrixXd energy = fluid.rho * Eigen::MatrixXd::Identity(4, 4);
  energy(0, 0) = 1 / fluid.lambda;
  return energy;
}

/// The matrix E of the energy density q E q / 2 of a medium with relaxation: the energy of the
/// strain with the relaxed stiffness, and the one of the springs of the mechanisms, whose stiffness
/// is `defects` and whose strain is the memory variables times `toStrain`. The strain follows from
/// the stresses without those of the springs. `energy` is that of the medium without relaxation.
inline Eigen::MatrixXd relaxingEnergy(const Eigen::MatrixXd& energy,
                                      const std::vector<Eigen::MatrixXd>& defects,
                                      const std::vector<Eigen::MatrixXd>& toStrain) {
  const auto elastic = energy.rows();
  const auto stresses = defects.front().rows();
  const auto count = elastic + stresses * static_cast<Eigen::Index>(defects.size());
  Eigen::MatrixXd result = Eigen::MatrixXd::Zero(count, count);
  result.topLeftCorner(elastic, elastic) = energy;
  result.topLeftCorner(stresses, stresses).setZero();
  Eigen::MatrixXd relaxed = energy.topLeftCorner(stresses, stresses).inverse();
  Eigen::MatrixXd rest = Eigen::MatrixXd::Zero(stresses, count);
  rest.leftCols(stresses).setIdentity();
  for (std::size_t mech = 0; mech < defects.size(); ++mech) {
    const auto offset = elastic + stresses * static_cast<Eigen::Index>(mech);
    const Eigen::MatrixXd stress = defects[mech] * toStrain[mech];
    relaxed -= defects[mech];
    rest.middleCols(offset, stresses) = -stress;
    result.block(offset, offset, stresses, stresses) = toStrain[mech].transpose() * stress;
  }
  result += rest.transpose() * relaxed.inverse() * rest;
  return result;
}

inline Eigen::MatrixXd energyOf(const model::ViscoElasticMaterial<3>& solid) {
  std::vector<Eigen::MatrixXd> defects;
  std::vector<Eigen::MatrixXd> toStrain;
  Eigen::VectorXd shearTwice = Eigen::VectorXd::Ones(6);
  shearTwice.tail(3).setConstant(2);
  for (std::size_t mech = 0; mech < 3; ++mech) {
    defects.push_back(stiffnessOf(
        model::ElasticMaterial({solid.rho, solid.getDeltaMu(mech), solid.getDeltaLambda(mech)})));
    toStrain.emplace_back(shearTwice.asDiagonal() * Eigen::MatrixXd::Identity(6, 6) /
                          solid.omega[mech]);
  }
  return relaxingEnergy(energyOf(static_cast<const model::Material&>(solid)), defects, toStrain);
}

inline Eigen::MatrixXd energyOf(const model::ViscoAcousticMaterial<3>& fluid) {
  std::vector<Eigen::MatrixXd> defects;
  std::vector<Eigen::MatrixXd> toStrain;
  for (std::size_t mech = 0; mech < 3; ++mech) {
    defects.emplace_back(Eigen::MatrixXd::Constant(1, 1, fluid.getDeltaLambda(mech)));
    toStrain.emplace_back(Eigen::MatrixXd::Constant(1, 1, 1 / fluid.omega[mech]));
  }
  return relaxingEnergy(
      energyOf(static_cast<const model::AcousticMaterial&>(fluid)), defects, toStrain);
}

/// The momentum density that a face with the normal of `side` conserves, from the quantities of the
/// material `material`: in a fluid, only the component along the normal. (The damping along a face
/// between two fluids keeps the energy from growing; with different densities, it cannot conserve
/// the momentum then.)
template <typename MaterialT>
Eigen::MatrixXd momentumOf(const Side& side, const MaterialT& material) {
  const auto directions = [&]() -> Eigen::Matrix3d {
    if constexpr (std::is_same_v<model::RiemannQuantitiesOf<MaterialT>, model::AcousticMaterial>) {
      const auto normal = vectorOf(side.normal);
      return normal * normal.transpose();
    } else {
      return Eigen::Matrix3d::Identity();
    }
  }();
  Eigen::MatrixXd momentum = Eigen::MatrixXd::Zero(3, CountOf<MaterialT>);
  momentum.middleCols(static_cast<Eigen::Index>(MaterialT::VelocityOffset), 3) =
      material.rho * directions;
  return momentum;
}

/// The velocity of the exact solutions below, on the side of the cell.
inline Eigen::Vector3d solutionVelocity() { return {0.4, -0.9, 0.2}; }

/// Two states that an exact solution may have on both sides of the face with the normal `n` between
/// the solids `local` and `neighbor`: the same velocity, strain in the plane of the face and
/// traction. The strains differ by the symmetric part of the dyad of the normal and a vector that
/// balances the traction.
inline std::array<Eigen::VectorXd, 2> solutionAt(const Eigen::Vector3d& n,
                                                 const model::Material& local,
                                                 const model::Material& neighbor) {
  Eigen::Matrix3d strain;
  strain << 4e-5, -7e-5, 2e-5, -7e-5, -3e-5, 5e-5, 2e-5, 5e-5, 6e-5;
  const auto dyad = [&](const Eigen::Vector3d& a) -> Eigen::Matrix3d {
    return (n * a.transpose() + a * n.transpose()) / 2;
  };
  const auto tractionOf = [&](const model::Material& solid, const Eigen::Matrix3d& tensor) {
    const auto stress = stressOf(solid, tensor);
    Eigen::Matrix3d matrix;
    matrix << stress(0), stress(3), stress(5), stress(3), stress(1), stress(4), stress(5),
        stress(4), stress(2);
    return Eigen::Vector3d(matrix * n);
  };
  Eigen::Matrix3d fromVector;
  for (int i = 0; i < 3; ++i) {
    fromVector.col(i) = tractionOf(neighbor, dyad(Eigen::Vector3d::Unit(i)));
  }
  const Eigen::Vector3d missing = tractionOf(local, strain) - tractionOf(neighbor, strain);
  const Eigen::Matrix3d neighborStrain = strain + dyad(fromVector.inverse() * missing);
  std::array<Eigen::VectorXd, 2> states{Eigen::VectorXd(9), Eigen::VectorXd(9)};
  states[0] << stressOf(local, strain), solutionVelocity();
  states[1] << stressOf(neighbor, neighborStrain), solutionVelocity();
  return states;
}

/// The same between two fluids: the same pressure, normal velocity and momentum along the face.
inline std::array<Eigen::VectorXd, 2> solutionAt(const Eigen::Vector3d& n,
                                                 const model::AcousticMaterial& local,
                                                 const model::AcousticMaterial& neighbor) {
  const Eigen::Vector3d velocity = solutionVelocity();
  const Eigen::Vector3d normalPart = velocity.dot(n) * n;
  std::array<Eigen::VectorXd, 2> states{Eigen::VectorXd(4), Eigen::VectorXd(4)};
  states[0] << -3e6, velocity;
  states[1] << -3e6, normalPart + local.rho / neighbor.rho * (velocity - normalPart);
  return states;
}

/// The scales of the quantities of the material `material`: a quantity divided by its scale has
/// the unit of a velocity.
template <typename MaterialT>
Eigen::VectorXd scalesOf(const MaterialT& material) {
  Eigen::VectorXd scales = Eigen::VectorXd::Ones(CountOf<MaterialT>);
  scales.head(static_cast<Eigen::Index>(MaterialT::VelocityOffset)).setConstant(ImpedanceScale);
  if constexpr (MaterialT::Mechanisms > 0) {
    // the memory variables are rates of the strain
    constexpr auto PerMechanism = static_cast<Eigen::Index>(MaterialT::NumberPerMechanism);
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      scales
          .segment(static_cast<Eigen::Index>(MaterialT::NumElasticQuantities) +
                       static_cast<Eigen::Index>(mech) * PerMechanism,
                   PerMechanism)
          .setConstant(material.omega[mech] / material.getMaxWaveSpeed());
    }
  }
  return scales;
}

/// Whether the quadratic form of the matrix `form` is never negative, up to rounding.
inline bool neverNegative(const Eigen::MatrixXd& form) {
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver((form + form.transpose()) / 2);
  return solver.eigenvalues().minCoeff() > -1e-10 * form.cwiseAbs().maxCoeff();
}

// The checks take matrices, not materials: the compilers have to go through the expressions of
// Eigen once then, not for every material.

/// Whether two fluxes in a material with the largest wave speed `speed` are the same.
inline void
    checkSame(const Flux& flux, const Flux& expected, const Eigen::VectorXd& scales, double speed) {
  const auto largest = [&](const Eigen::MatrixXd& matrix) {
    const Eigen::MatrixXd unitless =
        scales.cwiseInverse().asDiagonal() * matrix * scales.asDiagonal() / speed;
    return unitless.cwiseAbs().maxCoeff();
  };
  CHECK(largest(flux.fromCell - expected.fromCell) < 1e-10);
  CHECK(largest(flux.fromNeighbor - expected.fromNeighbor) < 1e-10);
}

/// Between equal materials, every flux is the one within the material.
template <typename MaterialT>
void checkEqual(const MaterialT& material) {
  const auto side = cellSide();
  for (const auto& parts : fluxes()) {
    CAPTURE(parts.godunovShare);
    CAPTURE(parts.rusanovFactor);
    checkSame(fluxAtJump(side, material, material, parts),
              fluxWithin(side, material, parts),
              scalesOf(material),
              material.getMaxWaveSpeed());
  }
}

/// The cell on one side of a face between two materials, in the global coordinates.
struct JumpSide {
  /// The Jacobian along the normal that points out of the cell.
  Eigen::MatrixXd normal;
  /// The matrix E of the energy density q E q / 2.
  Eigen::MatrixXd energy;
  /// The momentum density that the face conserves (see momentumOf).
  Eigen::MatrixXd momentum;
  /// What the Rusanov flux damps on top of the Godunov flux.
  Eigen::MatrixXd added;
  /// The damping of the Rusanov flux within the material.
  Eigen::MatrixXd within;
  /// The fluxes out of the cell (see fluxes).
  std::vector<Flux> fluxes;
};

template <typename MaterialT, typename NeighborT>
JumpSide jumpSide(const Side& side, const MaterialT& local, const NeighborT& neighbor) {
  const auto rotation = rotationOf<MaterialT>(side);
  const FluxParts rusanov{.godunovShare = 0, .shares = model::UpwindDamping, .rusanovFactor = 1};
  FaceState within(CountOf<MaterialT>);
  addDampingWithin(within, local, 1);
  JumpSide result{.normal = rotation(jacobian(side, local)),
                  .energy = energyOf(local),
                  .momentum = momentumOf(side, local),
                  .added = fluxAtJump(side, local, neighbor, rusanov).fromCell -
                           godunovFlux(side, local, neighbor).fromCell,
                  .within = rotation(within.correctionLocal.matrix()),
                  .fluxes = {}};
  for (const auto& parts : fluxes()) {
    result.fluxes.push_back(fluxAtJump(side, local, neighbor, parts));
  }
  return result;
}

/// Between two materials, an exact solution has its own flux, both cells together never gain
/// energy and keep their momentum, and what a cell damps on top of the Godunov flux is no more than
/// the damping of the Rusanov flux within its material. `solution` has the states on both sides
/// (see solutionAt).
inline void checkSides(const JumpSide& cell,
                       const JumpSide& neighbor,
                       const std::array<Eigen::VectorXd, 2>& solution,
                       const Eigen::VectorXd& scales,
                       const Eigen::VectorXd& neighborScales) {
  const auto count = scales.size();
  const auto checkSolution = [&](const Eigen::VectorXd& computed, const Eigen::VectorXd& expected) {
    const Eigen::VectorXd difference = scales.cwiseInverse().asDiagonal() * (computed - expected);
    const Eigen::VectorXd size = scales.cwiseInverse().asDiagonal() * expected;
    CHECK(difference.cwiseAbs().maxCoeff() < 1e-10 * size.cwiseAbs().maxCoeff());
  };
  // what the one cell loses, the other one gets
  const auto checkOpposite = [&](const Eigen::MatrixXd& first, const Eigen::MatrixXd& second) {
    const Eigen::MatrixXd sum = (first + second) * scales.asDiagonal();
    const Eigen::MatrixXd size = first * scales.asDiagonal();
    CHECK(sum.cwiseAbs().maxCoeff() < 1e-10 * size.cwiseAbs().maxCoeff());
  };
  Eigen::VectorXd bothScales(2 * count);
  bothScales << scales, neighborScales;

  const auto allParts = fluxes();
  for (std::size_t i = 0; i < allParts.size(); ++i) {
    CAPTURE(allParts[i].godunovShare);
    CAPTURE(allParts[i].rusanovFactor);
    const auto& flux = cell.fluxes[i];
    const auto& otherFlux = neighbor.fluxes[i];
    checkSolution(flux.fromCell * solution[0] + flux.fromNeighbor * solution[1],
                  cell.normal * solution[0]);
    checkSolution(otherFlux.fromCell * solution[1] + otherFlux.fromNeighbor * solution[0],
                  neighbor.normal * solution[1]);

    // the energy that both cells lose through the face, as a quadratic form of their quantities:
    // the flux of a cell minus the half of its own that the volume integral gives back
    Eigen::MatrixXd loss(2 * count, 2 * count);
    loss.topLeftCorner(count, count) = cell.energy * (flux.fromCell - cell.normal / 2);
    loss.topRightCorner(count, count) = cell.energy * flux.fromNeighbor;
    loss.bottomRightCorner(count, count) =
        neighbor.energy * (otherFlux.fromCell - neighbor.normal / 2);
    loss.bottomLeftCorner(count, count) = neighbor.energy * otherFlux.fromNeighbor;
    CHECK(neverNegative(bothScales.asDiagonal() * loss * bothScales.asDiagonal()));

    checkOpposite(cell.momentum * flux.fromCell, neighbor.momentum * otherFlux.fromNeighbor);
    checkOpposite(cell.momentum * flux.fromNeighbor, neighbor.momentum * otherFlux.fromCell);
  }

  CHECK(cell.added.cwiseAbs().maxCoeff() > 0);
  CHECK(neverNegative(scales.asDiagonal() * cell.energy * cell.added * scales.asDiagonal()));
  CHECK(neverNegative(scales.asDiagonal() * cell.energy * (cell.within - cell.added) *
                      scales.asDiagonal()));
}

template <typename MaterialT, typename NeighborT>
void checkJump(const MaterialT& local, const NeighborT& neighbor) {
  static_assert(CountOf<MaterialT> == CountOf<NeighborT>);
  const auto side = cellSide();
  auto solution = solutionAt(vectorOf(side.normal), local, neighbor);
  for (auto& state : solution) {
    // (the memory variables do not enter the flux)
    state.conservativeResizeLike(Eigen::VectorXd::Zero(CountOf<MaterialT>));
  }
  checkSides(jumpSide(side, local, neighbor),
             jumpSide(neighborSide(), neighbor, local),
             solution,
             scalesOf(local),
             scalesOf(neighbor));
}

/// Between materials whose faces keep the damping of the Godunov flux, the Rusanov flux is the
/// Godunov flux: it leaves the state at the face as it is, whatever that is.
template <typename MaterialT>
void checkGodunov(const MaterialT& local, const MaterialT& neighbor) {
  const auto damping = model::rusanovDamping<model::RiemannQuantitiesOf<MaterialT>>(
      cellSide().bond(), local, 6000, neighbor, 4000);
  FaceState state(CountOf<MaterialT>);
  for (std::size_t i = 0; i < state.local.data.size(); ++i) {
    state.local.data[i] = 1.1 * static_cast<double>(i) + 0.3;
    state.neighbor.data[i] = 0.7 - 1.3 * static_cast<double>(i);
  }
  const auto godunovLocal = state.local.data;
  const auto godunovNeighbor = state.neighbor.data;
  model::addRusanovDamping<MaterialT>(damping,
                                      0,
                                      model::UpwindDamping,
                                      1,
                                      state.local.view,
                                      state.neighbor.view,
                                      state.correctionLocal.view,
                                      state.correctionNeighbor.view);
  const std::vector<double> zeros(godunovLocal.size());
  CHECK(state.local.data == godunovLocal);
  CHECK(state.neighbor.data == godunovNeighbor);
  CHECK(state.correctionLocal.data == zeros);
  CHECK(state.correctionNeighbor.data == zeros);
}

} // namespace rusanovdampingtest

TEST_CASE("The damping of the Rusanov flux between two materials" * doctest::test_suite("model")) {
  using namespace rusanovdampingtest;

  SUBCASE("Equal materials") {
    checkEqual(rock());
    checkEqual(softRock());
    checkEqual(triclinic());
    checkEqual(softTriclinic());
    checkEqual(water());
    checkEqual(relaxing(rock(), 20));
    checkEqual(relaxing(water(), 30));
  }

  SUBCASE("Two solids") {
    checkJump(rock(), softRock());
    checkJump(rock(), triclinic());
    checkJump(triclinic(), softRock());
    checkJump(softTriclinic(), triclinic());
  }

  SUBCASE("Two fluids") { checkJump(water(), brine()); }

  SUBCASE("Solids and fluids with relaxation") {
    checkJump(relaxing(rock(), 10), relaxing(softRock(), 100));
    checkJump(relaxing(softRock(), 15), relaxing(rock(), 15));
    checkJump(relaxing(water(), 20), relaxing(brine(), 200));
    // within one material, the damping must not add energy either
    checkJump(relaxing(rock(), 10), relaxing(rock(), 10));
    checkJump(relaxing(water(), 20), relaxing(water(), 20));
  }

  SUBCASE("Solids without a shear modulus") {
    checkGodunov(model::ElasticMaterial({1000, 0, 2.25e9}), model::ElasticMaterial({1200, 0, 3e9}));
  }

  SUBCASE("Poroelastic solids") {
    checkGodunov(
        model::PoroElasticMaterial({40e9, 2500, 12e9, 10e9, 0.2, 6e-13, 3, 2.5e9, 1040, 0.001}),
        model::PoroElasticMaterial({30e9, 2600, 10e9, 10e9, 0.3, 1e-13, 3, 2.5e9, 1040, 0.001}));
  }

  SUBCASE("The same waves") {
    const auto same = [](const auto& first, const auto& second) {
      return model::sameWaves(first, first.getMaxWaveSpeed(), second, second.getMaxWaveSpeed());
    };
    CHECK(same(rock(), rock()));
    CHECK(same(triclinic(), triclinic()));
    CHECK(same(water(), water()));
    CHECK(!same(rock(), softRock()));
    CHECK(!same(triclinic(), softTriclinic()));
    CHECK(!same(water(), brine()));
    // the same wave speeds, but another impedance
    CHECK(!same(rock(), model::ElasticMaterial({2 * 2700, 2 * 3.2e10, 2 * 3.4e10})));
  }
}

} // namespace seissol::unit_test
