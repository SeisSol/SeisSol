// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SETUP_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/quantities.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"
#include "WavePropagation/Solver/NonLinearCK/Solver.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <string>
#include <string_view>
#include <utility>
#include <utils/logger.h>

namespace seissol::model {

/**
 * The initial strain is a material parameter that the kernels read as a
 * tensor, so it is converted once, here, rather than at every timestep: the
 * material holds it in double and the kernels work in the solver's precision.
 */
template <typename Cfg, typename MaterialT>
struct SolverSetup<kernels::solver::nonlinearck::Solver<Cfg>, MaterialT>
    : public SolverSetupDefaults<kernels::solver::nonlinearck::Solver<Cfg>, MaterialT> {
  using real = Real<Cfg>;
  /// What a dissipation matrix is written through.
  // (note: the nullptr cast is needed to differentiate const vs non-const view)
  using ProjectorView =
      decltype(init::fluxDissipation<Cfg>::view::create(static_cast<real*>(nullptr)));

  static void initializeSpecificLocalData(
      const MaterialT& material,
      double /*timeStepWidth*/,
      kernels::solver::nonlinearck::NonLinearLocalData<Cfg>* localData) {
    // (where the material varies inside the cell, the kernels read the initial strain of the points
    // alone, and the one of the cell is not generated; see initializeNodalParameters)
    if constexpr (kernels::size<tensor::epsInit<Cfg>>() > 0) {
      auto epsInit = init::epsInit<Cfg>::view::create(localData->epsInit);
      epsInit.setZero();
      epsInit(0) = material.epsInitXX;
      epsInit(1) = material.epsInitYY;
      epsInit(2) = material.epsInitZZ;
      epsInit(3) = material.epsInitXY;
      epsInit(4) = material.epsInitYZ;
      epsInit(5) = material.epsInitXZ;
    }

    localData->maxWaveSpeedBound = static_cast<real>(material.getMaxWaveSpeed());

    writeParameters(material, [&](std::size_t index, double value) {
      localData->parameters[index] = static_cast<real>(value);
    });
  }

  /// Where the material varies inside the cell (NodalParameters): the parameters and the initial
  /// strain at each point the step evaluates the response at, from the material there, `samples`,
  /// which the run samples at those points (see the codegen generate.py).
  template <std::size_t SampleCount>
  static void
      initializeNodalParameters(const std::array<MaterialT, SampleCount>& samples,
                                kernels::solver::nonlinearck::NonLinearLocalData<Cfg>* localData) {
    if constexpr (kernels::size<tensor::materialParametersNodal<Cfg>>() > 0) {
      auto parameters =
          init::materialParametersNodal<Cfg>::view::create(localData->parametersNodal);
      auto epsInit = init::epsInitNodal<Cfg>::view::create(localData->epsInitNodal);
      static_assert(init::materialParametersNodal<Cfg>::Shape[0] == SampleCount,
                    "The material is sampled at the points the step evaluates it at.");
      parameters.setZero();
      epsInit.setZero();
      for (std::size_t node = 0; node < SampleCount; ++node) {
        const auto& sample = samples[node];
        writeParameters(sample, [&](std::size_t index, double value) {
          parameters(node, index) = static_cast<real>(value);
        });
        const std::array<double, 6> strain{sample.epsInitXX,
                                           sample.epsInitYY,
                                           sample.epsInitZZ,
                                           sample.epsInitXY,
                                           sample.epsInitYZ,
                                           sample.epsInitXZ};
        for (std::size_t c = 0; c < strain.size(); ++c) {
          epsInit(node, c) = static_cast<real>(strain[c]);
        }
      }
    }
  }

  /// The parameters of the material `material` as the kernels read them, each with the index the
  /// codegen gave it, through `write`. Filled by name against the order the codegen chose, so the
  /// two cannot drift apart: a parameter in the wrong slot would be a different material, silently.
  template <typename WriteT>
  static void writeParameters(const MaterialT& material, const WriteT& write) {
    const auto set = [&](std::string_view name, double value) {
      const auto& names = generated::Quantities<Cfg>::MaterialParameterNames;
      for (std::size_t i = 0; i < names.size(); ++i) {
        if (names[i] == name) {
          write(i, value);
          return;
        }
      }
      logError() << "The kernels do not read a material parameter called" << name.data();
    };

    set("rhoInv", 1.0 / material.rho);
    set("lambda0", material.lambda0);
    set("mu0", material.mu0);
    set("gammaR", material.gammaR);
    set("xi0", material.xi0);
    set("damageRate", material.damageRate);
    set("breakageRate", material.breakageRate);
    set("healingRate", material.healingRate);
    set("betaAlpha", material.betaAlpha);
    for (std::size_t i = 0; i < material.aB.size(); ++i) {
      set("aB" + std::to_string(i), material.aB.at(i));
    }
    set("backgroundHeld", material.backgroundHeld);
    set("saturateAtOne", material.saturateAtOne);
  }

  /// The pair of matrices a face applies, built from the flux of the face
  /// normal rather than from a Godunov state. A Godunov state is a state, so
  /// the solver it builds maps the state onto itself; what a cell transports
  /// here is wider than its state, so the flux of the face normal is
  /// assembled instead.
  /// One entry of a wave family in the face frame: which state row it feeds,
  /// which transported quantity feeds it, and with what weight.
  struct FamilyEntry {
    std::size_t row;
    std::size_t column;
    double weight;
  };

  /// The damping of the jumps of the traction and of the velocity of each wave family, relative to
  /// the one of a face within the material of the cell; and the one of the jump of the strain in
  /// the plane of the face, of its trace and of its deviator, which no wave across the face
  /// carries, relative to the speed of the P waves.
  struct FamilyWeights {
    double pressureTraction;
    double pressureVelocity;
    double shearTraction;
    double shearVelocity;
    double planeTrace;
    double planeDeviator;
  };

  /// The weights of a face between the material of the cell and the one of the neighbor: those of
  /// the Godunov flux between the two undamaged materials, whose damping adds [sigma] / (Z + Z_n)
  /// to the velocity at the face and Z Z_n / (Z + Z_n) [v] to its traction, with the impedances Z =
  /// rho c of the family. Both sides so find the same state at the face, as a step scales the
  /// damping of both with the same speed, the larger one of the two sides. With the weights of its
  /// own material on each side, the two states would differ, and the scheme would feed modes at the
  /// face, which grow, the faster the larger the contrast and the order are.
  static auto familyWeights(const MaterialT& material, const Material& neighbor) -> FamilyWeights {
    // of the traction and of the velocity; exactly one within one material
    const auto family = [&](double speed, double neighborSpeed) -> std::pair<double, double> {
      const double impedance = material.getDensity() * speed;
      const double neighborImpedance = neighbor.getDensity() * neighborSpeed;
      const double sum = impedance + neighborImpedance;
      const double speedRatio = speed / std::max(speed, neighborSpeed);
      return {2 * impedance / sum * speedRatio, 2 * neighborImpedance / sum * speedRatio};
    };
    const auto pressure = family(material.getPWaveSpeed(), neighbor.getPWaveSpeed());
    const auto shear = family(material.getSWaveSpeed(), neighbor.getSWaveSpeed());
    return {.pressureTraction = pressure.first,
            .pressureVelocity = pressure.second,
            .shearTraction = shear.first,
            .shearVelocity = shear.second,
            .planeTrace = 0.0,
            .planeDeviator = 0.0};
  }

  /// Whether the undamaged materials of the two sides of a face differ in what its flux depends on.
  static auto differentMedia(const MaterialT& material, const Material& neighbor) -> bool {
    return material.getDensity() != neighbor.getDensity() ||
           material.getLambdaBar() != neighbor.getLambdaBar() ||
           material.getMuBar() != neighbor.getMuBar();
  }

  /// The weights of the Rusanov flux at a face between the material of the cell and another one, of
  /// the neighbor: those of the Godunov flux, and on top what the Rusanov flux of a material damps
  /// beyond its Godunov flux. That is the jump of the shear waves, by (c_p - c_s) / (2 mu) [sigma]
  /// and rho (c_p - c_s) / 2 [v], and the jump of the strain in the plane of the face, by c_p / 2.
  /// Of either, both sides take the smaller of the two materials, so that the damping exceeds that
  /// of neither, nor needs smaller timesteps.
  ///
  /// The strain in the plane of the face does not jump between two welded solids, unlike the rest
  /// of it. A side is damped by a strain in the plane that has no traction on the face, so that it
  /// does no work on the waves, and whose stress in the plane is the same on both sides: then the
  /// flux takes energy out of the jump whatever the two materials are, which the damping of each
  /// side with its own speed would not. Without this part, a contrast however small would make
  /// another flux of the Rusanov flux, one that lets the normal traction of a fault drift like the
  /// Godunov flux.
  static auto rusanovWeights(const MaterialT& material, const Material& neighbor) -> FamilyWeights {
    const auto excess = [](const Material& side) -> std::pair<double, double> {
      const double difference = 0.5 * (side.getPWaveSpeed() - side.getSWaveSpeed());
      return {difference / side.getMuBar(), difference * side.getDensity()};
    };
    const auto own = excess(material);
    const auto other = excess(neighbor);
    const double speed = material.getSWaveSpeed();
    const double impedance = material.getDensity() * speed;
    const double speedRatio = speed / std::max(speed, neighbor.getSWaveSpeed());

    auto weights = familyWeights(material, neighbor);
    weights.shearTraction += 2 * impedance * std::min(own.first, other.first) * speedRatio;
    weights.shearVelocity += 2 / impedance * std::min(own.second, other.second) * speedRatio;

    // the moduli of the trace and of the deviator of a strain in the plane without a traction
    const auto planeModuli = [](const Material& side) -> std::pair<double, double> {
      const double lambda = side.getLambdaBar();
      const double mu = side.getMuBar();
      return {2 * mu * (3 * lambda + 2 * mu) / (lambda + 2 * mu), 2 * mu};
    };
    const auto ownModuli = planeModuli(material);
    const auto otherModuli = planeModuli(neighbor);
    const double ownSpeed = material.getPWaveSpeed();
    const double otherSpeed = neighbor.getPWaveSpeed();
    const auto planeWeight = [&](double ownModulus, double otherModulus) {
      return std::min(ownSpeed * ownModulus, otherSpeed * otherModulus) /
             (ownModulus * std::max(ownSpeed, otherSpeed));
    };
    weights.planeTrace = planeWeight(ownModuli.first, otherModuli.first);
    weights.planeDeviator = planeWeight(ownModuli.second, otherModuli.second);
    return weights;
  }

  /// What the flux of a face damps: the wave families and the strain in the plane of the face, by
  /// their weights, and the jump of the state itself, by a share of the speed of the P waves.
  struct FaceDamping {
    FamilyWeights families{};
    double state{0.0};
  };

  /// The damping of the Godunov flux (`upwind`) or of the Rusanov flux at a face between the
  /// material of the cell and the one of the neighbor. The latter damps the state itself within a
  /// material. Between two, the exact strain jumps but for its part in the plane of the face, so
  /// that it is the jump of the traction that is an error, and the damping of the whole strain
  /// would send waves off a face at rest.
  static auto faceDamping(bool upwind, const MaterialT& material, const Material& neighbor)
      -> FaceDamping {
    if (upwind) {
      return {.families = familyWeights(material, neighbor)};
    }
    if (differentMedia(material, neighbor)) {
      return {.families = rusanovWeights(material, neighbor)};
    }
    return {.state = 1.0};
  }

  /// The two matrices a face frame splits its coupled quantities into, rotated
  /// into the frame the flux is applied in.
  ///
  /// Together they are the absolute value of the flux Jacobian of the face
  /// normal, which is what an upwind flux dissipates with. For a system whose
  /// state is a strain that is
  ///
  ///   |A| = diag( S Q^(-1/2) T , Q^(1/2) ),
  ///
  /// with Q the acoustic tensor of the face normal, T the map from a strain to
  /// the traction it carries over the density, and S the lift of a vector back
  /// onto a strain. The point of writing it this way is that T of the state is
  /// the traction, and the traction is transported: the strain rows read the
  /// stress a cell hands over, not its own strain, so no material crosses a
  /// face here either. In the face frame it reads
  ///
  ///   eps_nn  <- sigma_nn  / (rho c_p),   v_n <- c_p v_n,
  ///   eps_nt  <- sigma_nt  / (2 rho c_s), v_t <- c_s v_t,
  ///
  /// and the three strain components a face normal does not transport are fed
  /// by nothing, which is what their zero eigenvalue says -- unless `weights`
  /// damps their jump as well, as the Rusanov flux does (rusanovWeights): then
  /// by themselves, with the speed of the P waves, and with them the normal
  /// strain that keeps the normal traction of the damping at zero.
  ///
  /// Reading the strain instead would not merely be a different amount of
  /// dissipation. Dissipativity is M |A| being symmetric and positive
  /// semi-definite for the energy metric M = diag(W C, rho), and a family
  /// written as an index projector on the strain fails both: it has
  /// eigenvalues of either sign, so a face built that way feeds the modes it
  /// is there to damp. The form above is symmetric and semi-definite by
  /// construction -- the strain part of the rate is rho tau . Q^(-1/2) tau
  /// with tau the traction jump over the density -- and it stays so for any
  /// positive pair of speeds, which is what keeps it safe once the damage has
  /// made the tangent anisotropic and the two families only a surrogate.
  ///
  /// The entries carry the undamaged moduli, so that a scalar per family is
  /// still all a step has to supply: the speeds the kernel multiplies with are
  /// the damaged ones, and rho c^2 of the undamaged material is what turns
  /// them back into the reciprocal the strain rows want. That is exact in the
  /// elastic limit and errs towards more dissipation away from it. `weights`
  /// makes them those of a face between two materials (familyWeights).
  static void writeUpwindDissipation(const CoordinateT& normal,
                                     const CoordinateT& tangent1,
                                     const CoordinateT& tangent2,
                                     double scale,
                                     const MaterialT& material,
                                     const FamilyWeights& weights,
                                     ProjectorView& pressure,
                                     ProjectorView& shear) {
    real rotationData[tensor::ghostMap<Cfg>::size()]{};
    real inverseData[tensor::ghostMap<Cfg>::size()]{};
    auto rotation = init::ghostMap<Cfg>::view::create(rotationData);
    auto inverse = init::ghostMap<Cfg>::view::create(inverseData);
    rotation.setZero();
    inverse.setZero();
    model::detail::writeRotationBlocks<false>(
        MaterialT::TransportGroups, normal, tangent1, tangent2, rotation);
    model::detail::writeRotationBlocks<true>(
        MaterialT::TransportGroups, normal, tangent1, tangent2, inverse);

    const double lambda = material.getLambdaBar();
    const double mu = material.getMuBar();

    // Where each group sits: the strain and the velocity of the state, and the
    // stress and the velocity of what is transported. Asked for by role, so a
    // layout that moves a group does not silently move a dissipation with it.
    constexpr std::size_t StrainRow = roleOffset(MaterialT::PrimaryGroups, FaceRole::Traction);
    constexpr std::size_t StrainExtent = roleExtent(MaterialT::PrimaryGroups, FaceRole::Traction);
    constexpr std::size_t VelocityRow = roleOffset(MaterialT::PrimaryGroups, FaceRole::Velocity);
    constexpr std::size_t VelocityExtent = roleExtent(MaterialT::PrimaryGroups, FaceRole::Velocity);
    constexpr std::size_t StressColumn = roleOffset(MaterialT::TransportGroups, FaceRole::Traction);
    constexpr std::size_t VelocityColumn =
        roleOffset(MaterialT::TransportGroups, FaceRole::Velocity);

    // Voigt order, so the normal component of a face frame is 0 and the two
    // shear components naming it are 3 and 5.
    const std::array<FamilyEntry, 2> pressureFamily{
        {{StrainRow + 0, StressColumn + 0, weights.pressureTraction / (lambda + 2.0 * mu)},
         {VelocityRow + 0, VelocityColumn + 0, weights.pressureVelocity}}};
    const double shearStrain = weights.shearTraction * 0.5 / mu;
    const std::array<FamilyEntry, 4> shearFamily{
        {{StrainRow + 3, StressColumn + 3, shearStrain},
         {StrainRow + 5, StressColumn + 5, shearStrain},
         {VelocityRow + 1, VelocityColumn + 1, weights.shearVelocity},
         {VelocityRow + 2, VelocityColumn + 2, weights.shearVelocity}}};
    // The strain in the plane of the face is 1, 2, and 4. What is transported begins with the state
    // the cells couple through, so a strain has the same place in both.
    const double planeOwn = 0.5 * (weights.planeTrace + weights.planeDeviator);
    const double planeOther = 0.5 * (weights.planeTrace - weights.planeDeviator);
    const double planeNormal = -lambda / (lambda + 2.0 * mu) * weights.planeTrace;
    const std::array<FamilyEntry, 7> planeFamily{
        {{StrainRow + 1, StrainRow + 1, planeOwn},
         {StrainRow + 1, StrainRow + 2, planeOther},
         {StrainRow + 2, StrainRow + 1, planeOther},
         {StrainRow + 2, StrainRow + 2, planeOwn},
         {StrainRow + 4, StrainRow + 4, weights.planeDeviator},
         {StrainRow + 0, StrainRow + 1, planeNormal},
         {StrainRow + 0, StrainRow + 2, planeNormal}}};

    // Per pair of groups rather than over the block: a rotation mixes the rows
    // of a group among themselves and no further, so the conjugation is zero
    // between any two that this does not name. The matrix is indexed by what
    // feeds it first and what it feeds second, which is the order the flux
    // kernel contracts it in.
    const auto conjugate = [&](const auto& family,
                               std::size_t rowBegin,
                               std::size_t rowExtent,
                               std::size_t columnBegin,
                               std::size_t columnExtent,
                               auto& target) {
      for (std::size_t row = rowBegin; row < rowBegin + rowExtent; ++row) {
        for (std::size_t column = columnBegin; column < columnBegin + columnExtent; ++column) {
          real sum = 0.0;
          for (const auto& entry : family) {
            const bool inBlock = entry.row >= rowBegin && entry.row < rowBegin + rowExtent &&
                                 entry.column >= columnBegin &&
                                 entry.column < columnBegin + columnExtent;
            if (inBlock) {
              sum += rotation(row, entry.row) * entry.weight * inverse(entry.column, column);
            }
          }
          target(column, row) = scale * sum;
        }
      }
    };
    conjugate(pressureFamily, StrainRow, StrainExtent, StressColumn, StrainExtent, pressure);
    conjugate(
        pressureFamily, VelocityRow, VelocityExtent, VelocityColumn, VelocityExtent, pressure);
    conjugate(planeFamily, StrainRow, StrainExtent, StrainRow, StrainExtent, pressure);
    conjugate(shearFamily, StrainRow, StrainExtent, StressColumn, StrainExtent, shear);
    conjugate(shearFamily, VelocityRow, VelocityExtent, VelocityColumn, VelocityExtent, shear);
  }

  /// `materialNeighbor` is the material on the other side of the face, or that of the cell where
  /// there is none.
  static void assembleTabulatedFaceFlux(FaceType faceType,
                                        std::size_t /*side*/,
                                        double surface,
                                        double volume,
                                        const CoordinateT& normal,
                                        const CoordinateT& tangent1,
                                        const CoordinateT& tangent2,
                                        const MaterialT& materialLocal,
                                        const Material& materialNeighbor,
                                        real* aPlusT,
                                        real* aMinusT,
                                        real* aMinusTShear,
                                        bool upwind) {
    static_assert(tensor::fluxConstant<Cfg>::size() == tensor::AplusT<Cfg>::size(),
                  "The constant half of the flux solver is stored in the slot of the "
                  "solver it is half of.");

    real normalData[3];
    for (std::size_t i = 0; i < 3; ++i) {
      normalData[i] = static_cast<real>(normal[i]);
    }

    // A face without a neighbour reads a trace of zeros for it (LTS::ZeroFaceTrace). An outflow
    // face takes that as its ghost state, the state at rest: it applies the pair of a face with a
    // neighbour, so that what reaches it leaves through the dissipation of its flux, as the
    // absorbing boundary of a linear medium does. (The local state on both sides instead would
    // dissipate nothing, and at order 6 the scheme grows from such a face.) A free surface needs a
    // mirror, folded into the pair, and the mirror needs the rotation of the transported
    // quantities.
    const bool outflow = faceType == FaceType::Outflow;
    const bool freeSurface = faceType == FaceType::FreeSurface;

    // A fault carries its own flux, imposed by the friction it is
    // under, so the pair of a rupture face is zero on both matrices
    // and the face contributes nothing from here. The linear solver
    // says the same thing by scaling its flux solver with zero.
    const bool rupture = faceType == FaceType::DynamicRupture;

    if (faceType != FaceType::Regular && !outflow && !freeSurface && !rupture) {
      logError() << "The nonlinear solver has no ghost rule for face type"
                 << static_cast<int>(faceType) << "yet.";
    }

    kernel::damageFluxSolver<Cfg> fluxSolver;
    // Scale with |S_side|/|J|, negated because the flux matrices are
    // subtracted -- as the linear path does a few lines further down.
    const double faceScale = -2.0 * surface / (6.0 * volume);
    fluxSolver.fluxScale = rupture ? 0.0 : faceScale;
    fluxSolver.rhoInv = 1.0 / materialLocal.rho;
    fluxSolver.faceNormal = normalData;
    fluxSolver.fluxConstant = aPlusT;
    fluxSolver.bindGlobals(seissol::Pool<Cfg>::host());
    fluxSolver.execute();

    // The dissipation of a face with a neighbour, and of an outflow face, is the identity on the
    // quantities the two cells couple through, scaled the way the flux is.
    // Which flux this is, is what stands in these two and nothing else: the
    // kernel adds a bound times each of them, and never learns which it has.
    // The identity in the first and nothing in the second means the first
    // bound scales every mode -- and the first bound is the larger of the
    // two, so that is Rusanov. The two projectors mean each family is scaled
    // with its own speed, and the modes that do not propagate with neither.
    // Between two materials, the Rusanov flux takes them as well (faceDamping).
    auto dissipation = init::fluxDissipation<Cfg>::view::create(aMinusT);
    auto shear = init::fluxDissipation<Cfg>::view::create(aMinusTShear);
    dissipation.setZero();
    shear.setZero();
    if (!rupture) {
      const auto damping = faceDamping(upwind, materialLocal, materialNeighbor);
      if (damping.state != 0.0) {
        for (std::size_t row = 0; row < generated::Quantities<Cfg>::CoupledQuantities; ++row) {
          dissipation(row, row) = 0.5 * faceScale * damping.state;
        }
      } else {
        writeUpwindDissipation(normal,
                               tangent1,
                               tangent2,
                               0.5 * faceScale,
                               materialLocal,
                               damping.families,
                               dissipation,
                               shear);
      }
    }

    if (freeSurface) {
      // The traction of the face has to vanish, and with the stress
      // transported the condition is that and nothing else: a ghost
      // state whose traction is the negated local one averages to
      // zero traction, and its velocity is the local one, so the
      // jump the dissipation sees is the traction alone.
      //
      // Negating a traction is a reflection in the face-local frame,
      // so the map is the rotation there, the signs, and the rotation
      // back. It is folded into the pair here, which is why a free
      // surface costs a regular face's arithmetic afterwards.
      real toGlobalData[tensor::ghostMap<Cfg>::size()]{};
      real toFaceData[tensor::ghostMap<Cfg>::size()]{};
      auto toGlobal = init::ghostMap<Cfg>::view::create(toGlobalData);
      auto toFace = init::ghostMap<Cfg>::view::create(toFaceData);
      toGlobal.setZero();
      toFace.setZero();
      model::detail::writeRotationBlocks<false>(
          MaterialT::TransportGroups, normal, tangent1, tangent2, toGlobal);
      model::detail::writeRotationBlocks<true>(
          MaterialT::TransportGroups, normal, tangent1, tangent2, toFace);

      std::array<real, tensor::ghostMap<Cfg>::Shape[0]> mirror{};
      mirror.fill(1.0);
      std::size_t offset = 0;
      for (const auto& group : MaterialT::TransportGroups) {
        if (group.kind == model::QuantityKind::SymTensor2) {
          for (const auto component : model::SymTensor2Traction) {
            mirror[offset + component] = -1.0;
          }
        }
        offset += group.extent();
      }

      real ghostData[tensor::ghostMap<Cfg>::size()]{};
      auto ghost = init::ghostMap<Cfg>::view::create(ghostData);
      ghost.setZero();
      for (std::size_t row = 0; row < tensor::ghostMap<Cfg>::Shape[0]; ++row) {
        for (std::size_t column = 0; column < tensor::ghostMap<Cfg>::Shape[1]; ++column) {
          real sum = 0.0;
          for (std::size_t k = 0; k < tensor::ghostMap<Cfg>::Shape[0]; ++k) {
            sum += toGlobal(row, k) * mirror[k] * toFace(k, column);
          }
          ghost(row, column) = sum;
        }
      }

      real foldedData[tensor::fluxFolded<Cfg>::size()]{};
      kernel::damageFluxGhost<Cfg> fold;
      fold.ghostMap = ghostData;
      fold.fluxFolded = foldedData;
      // Every matrix the two halves are assembled from, with the sign the
      // ghost state enters that half with: the constant part adds its mirror,
      // each dissipation subtracts it, and the halves then read
      // C + G^T C +- lambda (D - G^T D). One matrix per wave family, so the
      // families are folded one by one -- a family left out of this would
      // scale the local trace of the face against nothing.
      for (const auto& [sign, slot] : {std::pair<double, real*>{1.0, aPlusT},
                                       std::pair<double, real*>{-1.0, aMinusT},
                                       std::pair<double, real*>{-1.0, aMinusTShear}}) {
        fold.ghostSign = sign;
        fold.fluxSource = slot;
        fold.execute();
        std::copy_n(foldedData, tensor::fluxFolded<Cfg>::size(), slot);
      }
    }
  }

  /// The pair of matrices of a face towards a neighbor of another family (see
  /// kernels::CoupledIntoNeighborTrace): the Godunov flux between the undamaged material of the
  /// cell, `materialLocal`, and the neighbor, of the impedance `neighborImpedance` in the
  /// coordinates of the face, with a skin of the conductance `conductance` between them (see
  /// model::interfaceGodunov).
  ///
  /// The corrector forms own (C + lambda_p D_p + lambda_s D_s) + neighbor (C - lambda_p D_p -
  /// lambda_s D_s) from the traces of both sides, the neighbor's converted into what the cell
  /// transports. The flux of the face normal A reads the traction and the velocity at the face, and
  /// the Godunov state there is G_cell q_cell + G_neighbor q_neighbor, whose two parts add up to
  /// the identity. So the flux A G_cell q_cell + A G_neighbor q_neighbor is that of the pair with
  /// C = A / 2, as for a face between two cells of the material, and with the dissipation
  /// lambda_p D_p + lambda_s D_s = E, where E = A (G_cell - G_neighbor) / 2. Of E, the rows of the
  /// normal strain and the normal velocity go to D_p, the others to D_s, each divided by the speed
  /// of the undamaged material that the step scales them with: the converted trace of the neighbor
  /// carries no bounds, so that the face takes the ones of the cell. As long as the cell is
  /// undamaged at the face, the flux is so the Godunov flux of the two materials; where it is
  /// damaged, its parts scale with the speeds of the damaged material, as the upwind flux between
  /// two cells of it does (writeUpwindDissipation), to which it reduces between two cells of the
  /// same undamaged material.
  static void assembleCoupledFaceFlux(double surface,
                                      double volume,
                                      const CoordinateT& normal,
                                      const CoordinateT& tangent1,
                                      const CoordinateT& tangent2,
                                      const MaterialT& materialLocal,
                                      const Eigen::Matrix4d& neighborImpedance,
                                      double conductance,
                                      real* aPlusT,
                                      real* aMinusT,
                                      real* aMinusTShear) {
    // the constant half, as for a face between two cells of the material
    real normalData[3];
    for (std::size_t i = 0; i < 3; ++i) {
      normalData[i] = static_cast<real>(normal[i]);
    }
    const double faceScale = -2.0 * surface / (6.0 * volume);
    kernel::damageFluxSolver<Cfg> fluxSolver;
    fluxSolver.fluxScale = faceScale;
    fluxSolver.rhoInv = 1.0 / materialLocal.rho;
    fluxSolver.faceNormal = normalData;
    fluxSolver.fluxConstant = aPlusT;
    fluxSolver.bindGlobals(seissol::Pool<Cfg>::host());
    fluxSolver.execute();

    // The difference of the two parts of the Godunov state, from the stress (Voigt) and the
    // velocity of either side, in the coordinates of the face.
    const auto godunov =
        interfaceGodunov(faceImpedance(materialLocal), neighborImpedance, conductance);
    const Eigen::MatrixXd in = interfaceIn<ElasticMaterial>();
    const Eigen::MatrixXd difference = (godunov.local - godunov.neighbor) * in;

    // A of the face normal in its coordinates, from the traction and the velocity at the face
    // (the interface variables) into the rate of the strain (Voigt) and of the velocity, as the
    // constant half has it (see fluxSolverStatements of codegen/kernels/equations/damage.py)
    Eigen::MatrixXd flux = Eigen::MatrixXd::Zero(9, 8);
    flux(0, 4) = -1.0;
    flux(3, 5) = -0.5;
    flux(5, 6) = -0.5;
    for (Eigen::Index i = 0; i < 3; ++i) {
      flux(6 + i, i) = -1.0 / materialLocal.rho;
    }
    const Eigen::MatrixXd e = 0.5 * faceScale * flux * difference;

    // per wave family: its rows, divided by the speed of the undamaged material, and in the global
    // coordinates
    const auto toGlobal =
        quantityRotation<false>(ElasticMaterial::PrimaryGroups, normal, tangent1, tangent2);
    const auto toFace =
        quantityRotation<true>(ElasticMaterial::PrimaryGroups, normal, tangent1, tangent2);
    const auto family = [&](std::initializer_list<Eigen::Index> rows, double speed) {
      Eigen::MatrixXd part = Eigen::MatrixXd::Zero(9, 9);
      for (const auto row : rows) {
        part.row(row) = e.row(row) / speed;
      }
      return Eigen::MatrixXd(toGlobal * part * toFace);
    };
    const auto pressurePart = family(
        {0, 6}, std::sqrt((materialLocal.lambda0 + 2.0 * materialLocal.mu0) / materialLocal.rho));
    const auto shearPart = family({3, 5, 7, 8}, std::sqrt(materialLocal.mu0 / materialLocal.rho));

    // into the slots of the pair, indexed by what feeds them first and what they feed second, as
    // the flux kernel contracts them
    constexpr std::size_t StrainRow = roleOffset(MaterialT::PrimaryGroups, FaceRole::Traction);
    constexpr std::size_t VelocityRow = roleOffset(MaterialT::PrimaryGroups, FaceRole::Velocity);
    constexpr std::size_t StressColumn = roleOffset(MaterialT::TransportGroups, FaceRole::Traction);
    constexpr std::size_t VelocityColumn =
        roleOffset(MaterialT::TransportGroups, FaceRole::Velocity);
    const auto stateIndex = [&](Eigen::Index row) {
      return row < 6 ? StrainRow + static_cast<std::size_t>(row)
                     : VelocityRow + static_cast<std::size_t>(row - 6);
    };
    const auto transportIndex = [&](Eigen::Index column) {
      return column < 6 ? StressColumn + static_cast<std::size_t>(column)
                        : VelocityColumn + static_cast<std::size_t>(column - 6);
    };
    auto pressure = init::fluxDissipation<Cfg>::view::create(aMinusT);
    auto shear = init::fluxDissipation<Cfg>::view::create(aMinusTShear);
    pressure.setZero();
    shear.setZero();
    for (Eigen::Index row = 0; row < 9; ++row) {
      for (Eigen::Index column = 0; column < 9; ++column) {
        pressure(transportIndex(column), stateIndex(row)) =
            static_cast<real>(pressurePart(row, column));
        shear(transportIndex(column), stateIndex(row)) = static_cast<real>(shearPart(row, column));
      }
    }
  }

  static void initializeSpecificNeighborData(
      const MaterialT& material,
      kernels::solver::nonlinearck::NonLinearNeighborData<Cfg>* neighborData) {
    neighborData->maxWaveSpeedBound.fill(static_cast<real>(material.getMaxWaveSpeed()));
  }

  /// Where the scalars of a face that may be curved sit in curvedFaceKind: the order of
  /// CurvedFaceKindNames of the codegen (damage.py).
  enum class CurvedFaceKind : std::size_t {
    Neighbor = 0,
    Own,
    Mirror,
    RusanovStrain,
    RusanovVelocity,
    PressureStrain,
    PressureVelocity,
    ShearStrain,
    ShearVelocity,
    PlaneStrain,
    PlaneTrace,
    PlaneNormal,
    Density,
    Count
  };

  /// The reference coordinates of the point `point` the step evaluates the response at, where the
  /// metric of a cell that may be curved is taken (the operatorNodes of the codegen).
  static auto curvedNodePoint(std::size_t point) -> geometry::CellTransform::VectorEigenT {
    const auto nodes =
        init::operatorNodes<Cfg>::view::create(const_cast<real*>(init::operatorNodes<Cfg>::Values));
    geometry::CellTransform::VectorEigenT result = geometry::CellTransform::VectorEigenT::Zero();
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      if (nodes.isInRange(point, d)) {
        result(d) = nodes(point, d);
      }
    }
    return result;
  }

  /// The reference coordinates, on the reference face, of the point `node` the flux of a face is
  /// integrated at.
  static auto curvedFacePoint(std::size_t node) -> geometry::FaceTransform::FaceVectorT {
    const auto points = init::faceQuadPoints<Cfg>::view::create(
        const_cast<real*>(init::faceQuadPoints<Cfg>::Values));
    geometry::FaceTransform::FaceVectorT result = geometry::FaceTransform::FaceVectorT::Zero();
    for (std::size_t d = 0; d < Face::Dim; ++d) {
      if (points.isInRange(node, d)) {
        result(d) = points(node, d);
      }
    }
    return result;
  }

  /// What a cell that may be curved (CurvedParameters) carries of its geometry at the points its
  /// step evaluates the response at, from its map `transform` (geometry::cellTransformOf): the rows
  /// of the inverse Jacobian, those times the Jacobian determinant J, and 1 / J. A straight-sided
  /// cell gets the same at every point.
  template <typename TransformT>
  static void
      initializeCurvedCell(const TransformT& transform,
                           kernels::solver::nonlinearck::NonLinearLocalData<Cfg>* localData) {
    if constexpr (CurvedParameters<Cfg>) {
      auto weight = init::curvedWeight<Cfg>::view::create(localData->curvedWeight);
      auto gradients0 =
          init::curvedGradients<Cfg>::template view<0>::create(localData->curvedGradients[0]);
      auto gradients1 =
          init::curvedGradients<Cfg>::template view<1>::create(localData->curvedGradients[1]);
      auto gradients2 =
          init::curvedGradients<Cfg>::template view<2>::create(localData->curvedGradients[2]);
      auto cofactor0 =
          init::curvedCofactor<Cfg>::template view<0>::create(localData->curvedCofactor[0]);
      auto cofactor1 =
          init::curvedCofactor<Cfg>::template view<1>::create(localData->curvedCofactor[1]);
      auto cofactor2 =
          init::curvedCofactor<Cfg>::template view<2>::create(localData->curvedCofactor[2]);
      for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
        const auto reference = curvedNodePoint(point);
        const auto inverse = transform.refToSpaceJacobianInverse(reference);
        // positive for a cell that is not turned inside out, whichever way round its vertices are
        // numbered
        const double determinant = std::abs(transform.refToSpaceJacobian(reference).determinant());
        weight(point) = static_cast<real>(1.0 / determinant);
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          gradients0(point, d) = static_cast<real>(inverse(0, d));
          gradients1(point, d) = static_cast<real>(inverse(1, d));
          gradients2(point, d) = static_cast<real>(inverse(2, d));
          cofactor0(point, d) = static_cast<real>(determinant * inverse(0, d));
          cofactor1(point, d) = static_cast<real>(determinant * inverse(1, d));
          cofactor2(point, d) = static_cast<real>(determinant * inverse(2, d));
        }
      }
    }
  }

  /// What the face `side` of a cell that may be curved carries, from its map `face`
  /// (geometry::faceTransformOf, as the cell sees it): at each point its flux is integrated at, the
  /// outward unit normal, and the scale the flux takes there -- half the surface Jacobian, the half
  /// of the average of the two sides, negated since the flux is subtracted, and without 1 / J,
  /// which the weight of the cell carries: what the pair of a straight face is scaled with
  /// (assembleTabulatedFaceFlux, whose surface is the area, half the surface Jacobian) times J. And
  /// what the face is (CurvedFaceKind): which side the flux reads as the other one -- the
  /// neighbour, or the cell's own trace, mirrored at a free surface -- which flux dissipates, with
  /// the moduli of the undamaged materials on both sides as on a straight face, and the density.
  template <typename FaceTransformT>
  static void
      initializeCurvedFace(FaceType faceType,
                           std::size_t side,
                           const FaceTransformT& face,
                           const MaterialT& material,
                           const Material& materialNeighbor,
                           bool upwind,
                           kernels::solver::nonlinearck::NonLinearLocalData<Cfg>* localData) {
    if constexpr (CurvedParameters<Cfg>) {
      auto normal = init::curvedFaceNormal<Cfg>::view::create(localData->curvedFaceNormal[side]);
      auto scale = init::curvedFaceScale<Cfg>::view::create(localData->curvedFaceScale[side]);
      auto kind = init::curvedFaceKind<Cfg>::view::create(localData->curvedFaceKind[side]);
      static_assert(init::curvedFaceKind<Cfg>::Shape[0] ==
                        static_cast<std::size_t>(CurvedFaceKind::Count),
                    "The scalars of a face differ from the ones the codegen names.");
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        const auto pointNormal = face.normal(curvedFacePoint(node));
        const double surfaceJacobian = pointNormal.norm();
        scale(node) = static_cast<real>(-0.5 * surfaceJacobian);
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          normal(node, d) = static_cast<real>(pointNormal(d) / surfaceJacobian);
        }
      }

      // an outflow face reads the trace of zeros a face without a neighbour reads (see
      // assembleTabulatedFaceFlux), a free surface the mirror of its own
      const bool freeSurface = faceType == FaceType::FreeSurface;
      const bool neighbor = !freeSurface;
      const auto set = [&](CurvedFaceKind which, double value) {
        kind(static_cast<std::size_t>(which)) = static_cast<real>(value);
      };
      const double lambda = material.getLambdaBar();
      const double mu = material.getMuBar();
      set(CurvedFaceKind::Neighbor, neighbor ? 1.0 : 0.0);
      set(CurvedFaceKind::Own, neighbor ? 0.0 : 1.0);
      set(CurvedFaceKind::Mirror, freeSurface ? 1.0 : 0.0);
      // The jump of the strain in the plane of the face (writeUpwindDissipation) is that of the
      // strain, minus its parts at the normal, plus the trace of the rest times the identity and
      // times the square of the normal.
      const auto damping = faceDamping(upwind, material, materialNeighbor);
      const auto& weights = damping.families;
      const double planeTrace = 0.5 * (weights.planeTrace - weights.planeDeviator);
      set(CurvedFaceKind::RusanovStrain, damping.state + weights.planeDeviator);
      set(CurvedFaceKind::RusanovVelocity, damping.state);
      set(CurvedFaceKind::PlaneStrain, weights.planeDeviator);
      set(CurvedFaceKind::PlaneTrace, planeTrace);
      set(CurvedFaceKind::PlaneNormal,
          planeTrace + lambda / (lambda + 2.0 * mu) * weights.planeTrace);
      set(CurvedFaceKind::PressureStrain, weights.pressureTraction / (lambda + 2.0 * mu));
      set(CurvedFaceKind::PressureVelocity, weights.pressureVelocity);
      set(CurvedFaceKind::ShearStrain, weights.shearTraction * 0.5 / mu);
      set(CurvedFaceKind::ShearVelocity, weights.shearVelocity);
      set(CurvedFaceKind::Density, 1.0 / material.rho);
    }
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SETUP_H_
