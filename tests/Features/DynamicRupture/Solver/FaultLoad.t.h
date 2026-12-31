// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTLOAD_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTLOAD_T_H_

// Where a fault hands its cells the traction (FaultHandsTraction), a friction law reads of the
// waves only the Riemann problem of its face, at the points of the face and the points in time of
// the law: the traction of a fault that does not slip, and the jump of the velocity across it. One
// kernel forms both from the traces of the two sides, with a matrix per side that the setup writes.
// Checked here against the states of the two sides at these points, which a fault takes otherwise:
//  - the traction and the velocity of a fault that does not slip are those of both sides after
//    waves have left into the two cells, taken from the coefficient matrix of the normal;
//  - what the friction law gets of the kernel, what it hands on, and the energies, which it forms
//    of the Riemann problem alone, are those that the states of the two sides give.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Setup/FaultFlux.t.h"
#include "Features/DynamicRupture/Setup/FaultLoad.h"
#include "Features/DynamicRupture/Solver/DynamicRupture.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/WaveCoupling.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "TractionTraces.t.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Impedance.h"
#include "WavePropagation/Physics/MaterialBuilders.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/TimeCoefficients.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <utility>
#include <yateto/InitTools.h>

namespace seissol::unit_test {

namespace faultload {

using faultflux::Frame;

/// A fault face between two media under waves, all of them random: the matrices that the setup
/// writes for it, what its kernel makes of the traces of the two sides, and the states of the
/// sides.
template <typename Cfg>
struct RandomFace {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
  using StateBlocks = dr::misc::PointColumnBlocks<init::QInterpolated<Cfg>, const real>;

  /// the points of the face, for all simulations, without the padding
  static constexpr std::size_t Points = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  static constexpr double Timestep = 0.8;

  DRGodunovData<Cfg> godunovData{};
  initializer::model::FaultImpedance<MaterialT> impedance;
  /// for either side, the waves that enter its cell, in the coordinates of the fault
  std::array<Eigen::MatrixXd, dr::misc::NumFaceRelations> waves;
  /// the size of the stresses that belongs to a velocity of size one
  double stressScale{};

  alignas(Alignment) real load[1][dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::Load]{};
  /// the states of the plus and the minus side
  alignas(Alignment) real states[dr::misc::NumFaceRelations][dr::misc::TimeSteps<Cfg>]
                                [tensor::QInterpolated<Cfg>::size()]{};

  explicit RandomFace(std::mt19937& rng) {
    std::uniform_real_distribution<double> positive(0.4, 2.5);

    // the normal of a fault points out of the cell of the plus side, into the one of the minus side
    const Frame fault = faultflux::randomFrame(rng);
    const tractiontraces::Rotations<Cfg> rotations(fault);
    const auto viewTinv = init::Tinv<Cfg>::view::create(rotations.into.data());
    init::TinvT<Cfg>::view::create(godunovData.dataTinvT)
        .forall([&](const auto* entry, auto& value) { value = viewTinv(entry[1], entry[0]); });
    godunovData.doubledSurfaceArea = positive(rng);

    std::array<MaterialT, dr::misc::NumFaceRelations> media{};
    for (std::size_t side = 0; side < media.size(); ++side) {
      media[side] = coefficients::configuredMaterial<MaterialT>(rng);
      waves[side] = tractiontraces::wavesAlongAxis<Cfg>(
          tractiontraces::materialIn(fault, media[side]), side == 0 ? -1.0 : 1.0);
      REQUIRE(waves[side].cols() == Cell::Dim);
      stressScale = std::max(stressScale, waves[side].topRows(StressCount).cwiseAbs().maxCoeff());
    }

    if constexpr (dr::CoupledImpedance<Cfg>) {
      impedance = initializer::model::computeFaultImpedance<MaterialT>(
          tractiontraces::materialIn(fault, media[0]), tractiontraces::materialIn(fault, media[1]));
    } else {
      const auto speedsOf = [](const MaterialT& medium) {
        return model::IsotropicWaveSpeeds{.density = medium.getDensity(),
                                          .pWaveVelocity = medium.getPWaveSpeed(),
                                          .sWaveVelocity = medium.getSWaveSpeed()};
      };
      impedance =
          initializer::isotropicFaultImpedance<MaterialT>(speedsOf(media[0]), speedsOf(media[1]));
    }
    initializer::setLoadMatrices<Cfg>(
        godunovData, fault.normal, fault.tangent1, fault.tangent2, impedance);

    evaluate(rng);
  }

  /// The state of the side `side` at the point `point` at the time point `step`.
  [[nodiscard]] Eigen::VectorXd state(std::size_t side, std::size_t step, std::size_t point) const {
    const auto columns = StateBlocks(states[side][0])[step];
    Eigen::VectorXd values(dr::misc::NumQuantities<Cfg>);
    for (Eigen::Index quantity = 0; quantity < values.size(); ++quantity) {
      values(quantity) = columns[quantity][point];
    }
    return values;
  }

  /// The traction of a state, or of a wave, on the fault: along the normal and the two tangents.
  template <typename DerivedT>
  static Eigen::MatrixXd traction(const Eigen::MatrixBase<DerivedT>& state) {
    Eigen::MatrixXd values(Cell::Dim, state.cols());
    values << state.row(0), state.row(3), state.row(5);
    return values;
  }

  template <typename DerivedT>
  static Eigen::MatrixXd velocity(const Eigen::MatrixBase<DerivedT>& state) {
    return state.middleRows(StressCount, Cell::Dim);
  }

  private:
  static constexpr std::size_t StressCount = tensor::QgodLocal<Cfg>::Shape[0] - Cell::Dim;

  /// Lets random waves arrive at the face: cells whose time derivatives are all of the size that
  /// counts, each with the degrees of freedom of its degree.
  void evaluate(std::mt19937& rng) {
    static auto pool = seissol::Pool<Cfg>::host();
    const CompoundGlobalData<Cfg> global{.onHost = &pool, .onDevice = &pool};

    alignas(Alignment) std::array<real, kernels::SolverOf<Cfg>::FaceDerivativesSize> traces[2]{};
    kernels::Spacetime<Cfg> ofCell;
    ofCell.setGlobalData(global);
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      alignas(Alignment) std::array<real, kernels::SolverOf<Cfg>::DerivativesSize> derivatives{};
      fill(derivatives,
           rng,
           std::make_index_sequence<yateto::numFamilyMembers<tensor::dQ<Cfg>>()>{});
      ofCell.computeFaceDerivatives(derivatives.data(), 2 - side, traces[side].data());
    }

    const auto timePoints =
        quadrature::shiftedGaussLegendre(dr::misc::TimeSteps<Cfg>, 0, Timestep).first;
    const auto coeffs = kernels::timeBasis<Cfg>().collocate(timePoints, Timestep);

    kernels::DynamicRupture<Cfg> ofFace;
    ofFace.setGlobalData(global);
    ofFace.spaceTimeInterpolation(
        &godunovData, traces[0].data(), traces[1].data(), load[0], nullptr, nullptr, coeffs);

    kernels::Time<Cfg> timeKernel;
    dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> atPoints{};
    atPoints.bindGlobals(pool);
    kernels::bindFaultRotation<Cfg>(atPoints, godunovData.dataTinvT);
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      for (std::size_t step = 0; step < dr::misc::TimeSteps<Cfg>; ++step) {
        alignas(Alignment) std::array<real, tensor::faceTraceNeighbor<Cfg>::size()> trace{};
        timeKernel.evaluateTrace(coeffs[step], traces[side].data(), trace.data());
        atPoints.faceTraceNeighbor = trace.data();
        atPoints.QInterpolated = states[side][step];
        atPoints.execute(side);
      }
    }
  }

  template <std::size_t... Members>
  void fill(std::array<real, kernels::SolverOf<Cfg>::DerivativesSize>& derivatives,
            std::mt19937& rng,
            std::index_sequence<Members...> /*members*/) const {
    std::normal_distribution<double> gauss(0.0, 1.0);
    const auto fillMember = [&](auto view, const auto& shape, std::size_t member) {
      constexpr auto Mode = multisim::BasisDim<Cfg>;
      // The leading modes of a derivative are those of its degree, whether or not the chain of the
      // solver drops one with every derivative; the rows after them are padding if it does.
      const auto modes = kernels::getNumberOfBasisFunctions(Cfg::ConvergenceOrder - member);
      REQUIRE(modes <= shape[Mode]);
      for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
        for (std::size_t mode = 0; mode < modes; ++mode) {
          for (std::size_t quantity = 0; quantity < shape[Mode + 1]; ++quantity) {
            multisim::multisimWrap<Cfg>(view, simulation, mode, quantity) =
                static_cast<real>(gauss(rng) * (quantity < StressCount ? stressScale : 1.0));
          }
        }
      }
    };
    (fillMember(init::dQ<Cfg>::template view<Members>::create(
                    derivatives.data() + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, Members)),
                tensor::dQ<Cfg>::Shape[Members],
                Members),
     ...);
  }
};

/// How far a result may be from its reference, relative to the size of the values.
template <typename Cfg>
constexpr double Tolerance = std::max(500.0 * std::numeric_limits<Real<Cfg>>::epsilon(), 1e-11);

/// The kernel of the face against the waves of the media: those that leave into the two cells make
/// the traction and the velocity continuous across the fault.
template <typename Cfg>
void solvesTheRiemannProblem(const RandomFace<Cfg>& face) {
  using Face = RandomFace<Cfg>;
  namespace common = dr::friction_law::common;
  Eigen::MatrixXd entering(2 * Cell::Dim, 2 * Cell::Dim);
  entering << Face::traction(face.waves[0]) / face.stressScale,
      -Face::traction(face.waves[1]) / face.stressScale, Face::velocity(face.waves[0]),
      -Face::velocity(face.waves[1]);
  const Eigen::PartialPivLU<Eigen::MatrixXd> solver(entering);

  const common::FaultLoadBlocks<Cfg> load(face.load[0][0]);
  for (std::size_t step = 0; step < dr::misc::TimeSteps<Cfg>; ++step) {
    for (std::size_t point = 0; point < Face::Points; ++point) {
      const auto plus = face.state(0, step, point);
      const auto minus = face.state(1, step, point);
      const Eigen::VectorXd tractionJump = Face::traction(minus) - Face::traction(plus);
      const Eigen::VectorXd velocityJump = Face::velocity(minus) - Face::velocity(plus);
      Eigen::VectorXd jump(2 * Cell::Dim);
      jump << tractionJump / face.stressScale, velocityJump;
      const Eigen::VectorXd amplitudes = solver.solve(jump);
      const Eigen::VectorXd stick =
          Face::traction(plus) + Face::traction(face.waves[0]) * amplitudes.head(Cell::Dim);
      for (std::uint32_t i = 0; i < Cell::Dim; ++i) {
        CAPTURE(i);
        CHECK(load[step][common::LoadColumns::StickNormal + i][point] / face.stressScale ==
              AbsApprox(stick(i) / face.stressScale).epsilon(Tolerance<Cfg>));
        CHECK(load[step][common::LoadColumns::JumpNormal + i][point] ==
              AbsApprox(velocityJump(i)).epsilon(Tolerance<Cfg>));
      }
    }
  }
}

/// What the friction law gets of the waves, hands on to them and adds to the energies, for the
/// points of a face at once (the host) or one after the other (the device).
template <typename Cfg, dr::friction_law::common::RangeType Type>
void couplesTheLaw(const RandomFace<Cfg>& face, bool acrossFaultVelocities, std::mt19937& rng) {
  using namespace seissol::dr;
  using real = Real<Cfg>;
  using Face = RandomFace<Cfg>;
  using friction_law::common::RangeType;
  constexpr auto Padded = misc::NumPaddedPoints<Cfg>;
  constexpr double EtaPDamp = 0.75;
  std::uniform_real_distribution<double> positive(0.4, 2.5);
  std::normal_distribution<double> gauss(0.0, 1.0);

  friction_law::FrictionLawArgs<Cfg> args{};
  for (auto& weight : args.timeWeights) {
    weight = static_cast<real>(positive(rng));
  }
  // a weight for every point with its padding, as the solver is given
  std::array<real, Padded> spaceWeights{};
  for (auto& weight : spaceWeights) {
    weight = static_cast<real>(positive(rng));
  }
  args.spaceWeights = spaceWeights.data();

  // the tractions that the law makes of the stresses
  real tractions[misc::TimeSteps<Cfg>][Cell::Dim][Padded]{};
  for (auto& ofStep : tractions) {
    for (auto& component : ofStep) {
      for (auto& value : component) {
        value = static_cast<real>(face.stressScale * gauss(rng));
      }
    }
  }

  ImpedancesAndEta<Cfg> impAndEta{};
  impAndEta.etaP.fill(face.impedance.eta(0, 0));
  impAndEta.etaS.fill(face.impedance.eta(1, 1));
  ImpedanceMatrices<Cfg> impedanceMatrices{};
  auto viewEta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(0));
  for (std::size_t row = 0; row < Cell::Dim; ++row) {
    for (std::size_t column = 0; column < Cell::Dim; ++column) {
      if (viewEta.isInRange(row, column)) {
        viewEta(row, column) = static_cast<real>(face.impedance.eta(row, column));
      }
    }
  }

  alignas(Alignment) real imposedTraction[1][FaultLoadLayout<Cfg>::Traction]{};
  DREnergyOutput<Cfg> energies{};
  // the energies add up over the steps
  constexpr double Before = 0.5;
  const misc::PointColumns<init::slipInterpolated<Cfg>, real> slip(energies.slip);
  for (std::size_t point = 0; point < Padded; ++point) {
    energies.accumulatedSlip[point] = Before;
    energies.frictionalEnergy[point] = Before * face.stressScale;
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      slip[i][point] = static_cast<real>(Before);
    }
  }

  friction_law::FrictionLawData<Cfg> data{};
  data.faultLoad = face.load;
  data.imposedTraction = imposedTraction;
  data.energyData = &energies;
  data.godunovData = &face.godunovData;
  data.impAndEta = &impAndEta;
  data.impedanceMatrices = &impedanceMatrices;
  data.drParameters.isFrictionEnergyRequired = true;
  data.drParameters.energiesFromAcrossFaultVelocities = acrossFaultVelocities;
  args.data = &data;

  const auto reference = [&](std::size_t step, std::size_t point) {
    const auto plus = face.state(0, step, point);
    const auto minus = face.state(1, step, point);
    const Eigen::Matrix3d averagePlus = face.impedance.bPlus.template topLeftCorner<3, 3>();
    const Eigen::Matrix3d averageMinus = face.impedance.bMinus.template topLeftCorner<3, 3>();
    const Eigen::Vector3d jump = Face::velocity(minus) - Face::velocity(plus);
    // the traction there if no wave left the fault but those of the tractions of the two sides
    const Eigen::Vector3d average =
        averagePlus * Face::traction(plus) + averageMinus * Face::traction(minus);
    return std::make_pair(average, jump);
  };

  const std::size_t rangeStart = Type == RangeType::CPU ? Face::Points - 1 : 0;
  for (std::size_t start = rangeStart; start < Face::Points; ++start) {
    friction_law::FrictionLawContext<Cfg, Type> ctx{};
    ctx.data = &data;
    ctx.args = &args;
    ctx.pointIndex = Type == RangeType::CPU ? 0 : static_cast<std::uint32_t>(start);
    const std::size_t first = Type == RangeType::CPU ? 0 : start;
    const std::size_t end = Type == RangeType::CPU ? Face::Points : start + 1;

    friction_law::TractionCoupling<Cfg, Type> waves(ctx, static_cast<real>(EtaPDamp));
    for (std::uint32_t step = 0; step < misc::TimeSteps<Cfg>; ++step) {
      waves.stresses(ctx, step);
      const Eigen::Matrix3d eta = face.impedance.eta.template topLeftCorner<3, 3>();
      for (std::size_t point = first; point < end; ++point) {
        const auto [average, jump] = reference(step, point);
        const Eigen::Vector3d stick = (average + eta * jump) / face.stressScale;
        const auto& stresses = ctx.faultStresses;
        CHECK(stresses.normalStress[point] / face.stressScale ==
              AbsApprox(EtaPDamp * stick(0)).epsilon(Tolerance<Cfg>));
        CHECK(stresses.traction1[point] / face.stressScale ==
              AbsApprox(stick(1)).epsilon(Tolerance<Cfg>));
        CHECK(stresses.traction2[point] / face.stressScale ==
              AbsApprox(stick(2)).epsilon(Tolerance<Cfg>));
      }
      friction_law::forEachPoint(ctx, [&](std::uint32_t point) {
        ctx.tractionResults.normalStress[point] = tractions[step][0][point];
        ctx.tractionResults.traction1[point] = tractions[step][1][point];
        ctx.tractionResults.traction2[point] = tractions[step][2][point];
      });
      waves.impose(ctx, step);
    }
    waves.finish(ctx);
  }

  const misc::PointColumns<init::imposedTraction<Cfg>, const real> imposed(imposedTraction[0]);
  for (std::size_t point = 0; point < Face::Points; ++point) {
    CAPTURE(point);
    Eigen::Vector3d handedOn = Eigen::Vector3d::Zero();
    Eigen::Vector3d slipOfStep = Eigen::Vector3d::Zero();
    double pathLength = 0;
    double work = 0;
    // of what size the terms are that add up to the work, as its rounding errors follow them
    double sizeOfWork = 0;
    for (std::size_t step = 0; step < misc::TimeSteps<Cfg>; ++step) {
      const double weight = args.timeWeights[step];
      const auto [average, jump] = reference(step, point);
      for (std::size_t i = 0; i < Cell::Dim; ++i) {
        handedOn(i) += weight * tractions[step][i][point] / face.stressScale;
      }
      slipOfStep += weight * jump;
      pathLength += weight * jump.norm();
      work += weight * average.template tail<2>().dot(jump.template tail<2>()) / face.stressScale;
      const Eigen::Vector3d locked = face.impedance.eta.template topLeftCorner<3, 3>() * jump;
      sizeOfWork += weight * (average.norm() + locked.norm()) * jump.norm() / face.stressScale;
    }
    const double area =
        face.godunovData.doubledSurfaceArea * spaceWeights[point / Cfg::NumSimulations];
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      CHECK(imposed[i][point] / face.stressScale == AbsApprox(handedOn(i)).epsilon(Tolerance<Cfg>));
      CHECK(slip[i][point] ==
            AbsApprox(Before + slipOfStep(i)).epsilon(Tolerance<Cfg> * (Before + pathLength)));
    }
    CHECK(energies.frictionalEnergy[point] / face.stressScale ==
          AbsApprox(Before - area * work).epsilon(Tolerance<Cfg> * (Before + area * sizeOfWork)));
    CHECK(energies.accumulatedSlip[point] ==
          AbsApprox(Before + (acrossFaultVelocities ? pathLength : 0.0))
              .epsilon(Tolerance<Cfg> * (Before + pathLength)));
  }
}

} // namespace faultload

TEST_CASE_TEMPLATE("What a friction law reads of the waves is the Riemann problem of its face" *
                       doctest::test_suite("dynamicrupture"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (FaultHandsTraction<Cfg> && model::MaterialOf<Cfg>::SupportsDR) {
    using dr::friction_law::common::RangeType;
    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng(20261230);
    for (std::size_t sample = 0; sample < 3; ++sample) {
      const faultload::RandomFace<Cfg> face(rng);
      faultload::solvesTheRiemannProblem<Cfg>(face);
      for (const bool acrossFaultVelocities : {false, true}) {
        faultload::couplesTheLaw<Cfg, RangeType::CPU>(face, acrossFaultVelocities, rng);
        faultload::couplesTheLaw<Cfg, RangeType::GPU>(face, acrossFaultVelocities, rng);
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTLOAD_T_H_
