// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/damage/FaultImpedance.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <type_traits>
#include <utility>

namespace seissol::unit_test {

using namespace seissol;
using namespace seissol::dr;

TEST_CASE_TEMPLATE_DEFINE("Friction Solver Common" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FrictionSolverCommon) {
  using real = Real<Cfg>;
  FaultStresses<Cfg, Executor::Host> faultStresses{};
  TractionResults<Cfg, Executor::Host> tractionResults{};
  ImposedState<Cfg, Executor::Host> imposedState{};
  ImpedancesAndEta<Cfg> impAndEta;
  alignas(Alignment)
      real qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()] = {{}};
  alignas(Alignment)
      real qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()] = {{}};
  alignas(Alignment) real imposedStatePlus[tensor::QInterpolated<Cfg>::size()] = {};
  alignas(Alignment) real imposedStateMinus[tensor::QInterpolated<Cfg>::size()] = {};
  real timeWeights[misc::TimeSteps<Cfg>]{};
  std::iota(std::begin(timeWeights), std::end(timeWeights), 1);
  constexpr real Epsilon = 1e6 * std::numeric_limits<real>::epsilon();

  constexpr auto GpuRange = friction_law::common::RangeType::GPU;

  // a block per time point, which a layout may round up past its columns
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> qIPlus(qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> qIMinus(qInterpolatedMinus[0]);
  using ImposedStateShapeT = real(*)[misc::NumPaddedPoints<Cfg>];
  auto* iSPlus = reinterpret_cast<ImposedStateShapeT>(imposedStatePlus);
  auto* iSMinus = reinterpret_cast<ImposedStateShapeT>(imposedStateMinus);

  const real zp = 10.0;
  const real zs = 20.0;
  const real zpNeig = 15.0;
  const real zsNeig = 25.0;
  const real etaP = zp * zpNeig / (zp + zpNeig);
  const real etaS = zs * zsNeig / (zs + zsNeig);
  const real invZp = 1.0 / zp;
  const real invZs = 1.0 / zs;
  const real invZpNeig = 1.0 / zpNeig;
  const real invZsNeig = 1.0 / zsNeig;
  // the pore pressure of a porous medium against the filtration through the fault
  const real invZf = 1.0 / 12.0;
  const real invZfNeig = 1.0 / 18.0;
  const real etaF = 1.0 / (invZf + invZfNeig);
  impAndEta.zp.fill(zp);
  impAndEta.zs.fill(zs);
  impAndEta.zpNeig.fill(zpNeig);
  impAndEta.zsNeig.fill(zsNeig);
  impAndEta.etaP.fill(etaP);
  impAndEta.etaS.fill(etaS);
  impAndEta.invZp.fill(invZp);
  impAndEta.invZs.fill(invZs);
  impAndEta.invZpNeig.fill(invZpNeig);
  impAndEta.invZsNeig.fill(invZsNeig);

  ImpedanceMatrices<Cfg> impMats;
  // (the impedances of the materials of the tests belong to the face, not to the points)
  const NodalImpedanceParameters<Cfg> nodalParams{};
  for (std::size_t point = 0; point < ImpedancePoints<Cfg>; ++point) {
    auto etaView = init::eta<Cfg>::view::create(impMats.eta.at(point));
    etaView(0, 0) = etaP;
    etaView(1, 1) = etaS;
    etaView(2, 2) = etaS;
    auto impedanceView = init::Zplus<Cfg>::view::create(impMats.impedance.at(point));
    impedanceView(0, 0) = invZp;
    impedanceView(1, 1) = invZs;
    impedanceView(2, 2) = invZs;
    auto impedanceNeigView = init::Zminus<Cfg>::view::create(impMats.impedanceNeig.at(point));
    impedanceNeigView(0, 0) = invZpNeig;
    impedanceNeigView(1, 1) = invZsNeig;
    impedanceNeigView(2, 2) = invZsNeig;
    if constexpr (PorousFault<Cfg>) {
      etaView(3, 3) = etaF;
      impedanceView(3, 3) = invZf;
      impedanceNeigView(3, 3) = invZfNeig;
    }
  }

  auto qP = [](size_t o, size_t q, size_t p) { return static_cast<real>(o + q + p); };
  auto qM = [](size_t o, size_t q, size_t p) { return static_cast<real>(2 * (o + q + p)); };
  auto t1 = [](size_t o, size_t p) { return static_cast<real>(o + p); };
  auto t2 = [](size_t o, size_t p) { return static_cast<real>(2 * (o + p)); };
  // deliberately different from faultStresses.normalStress, so that the postcompute test
  // discriminates between the trial and the post-solve normal stress
  auto tn = [](size_t o, size_t p) { return static_cast<real>(3 * (o + p) + 1); };
  // likewise for the pore pressure
  auto tf = [](size_t o, size_t p) { return static_cast<real>(4 * (o + p) + 1); };

  // qInterpolated still carries every time step; FaultStresses and TractionResults do not --
  // they hold a single time slice and are refilled on every step of the friction loop.
  for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
    for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
      for (size_t q = 0; q < misc::NumQuantities<Cfg>; q++) {
        qIPlus[o][q][p] = qP(o, q, p);
        qIMinus[o][q][p] = qM(o, q, p);
      }
    }
  }

  // stands in for the friction law: fills the single-slice traction results for step o
  const auto seedTractionResults = [&](size_t o) {
    for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
      tractionResults.normalStress[p] = tn(o, p);
      tractionResults.traction1[p] = t1(o, p);
      tractionResults.traction2[p] = t2(o, p);
      tractionResults.fluidPressure[p] = tf(o, p);
    }
  };

  // the trial stresses precomputeStressFromQInterpolated is expected to produce for step o
  const auto trialNormalStress = [&](size_t o, size_t p) {
    return etaP * (qM(o, 6, p) - qP(o, 6, p) + invZp * qP(o, 0, p) + invZpNeig * qM(o, 0, p));
  };
  const auto trialTraction1 = [&](size_t o, size_t p) {
    return etaS * (qM(o, 7, p) - qP(o, 7, p) + invZs * qP(o, 3, p) + invZsNeig * qM(o, 3, p));
  };
  const auto trialTraction2 = [&](size_t o, size_t p) {
    return etaS * (qM(o, 8, p) - qP(o, 8, p) + invZs * qP(o, 5, p) + invZsNeig * qM(o, 5, p));
  };
  const auto trialFluidPressure = [&](size_t o, size_t p) {
    return etaF * (qM(o, 10, p) - qP(o, 10, p) + invZf * qP(o, 9, p) + invZfNeig * qM(o, 9, p));
  };

  SUBCASE("Precompute Stress") {
    for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
      friction_law::common::precomputeStressFromQInterpolated<Cfg>(faultStresses,
                                                                   impAndEta,
                                                                   impMats,
                                                                   nodalParams,
                                                                   qInterpolatedPlus,
                                                                   qInterpolatedMinus,
                                                                   1.0,
                                                                   o);

      // Assure that the faultstresses of *this* step were computed correctly. Since the struct
      // holds a single slice, a step index that is ignored somewhere would show up right here.
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        CHECK(faultStresses.normalStress[p] == AbsApprox(trialNormalStress(o, p)).epsilon(Epsilon));
        CHECK(faultStresses.traction1[p] == AbsApprox(trialTraction1(o, p)).epsilon(Epsilon));
        CHECK(faultStresses.traction2[p] == AbsApprox(trialTraction2(o, p)).epsilon(Epsilon));
        if constexpr (PorousFault<Cfg>) {
          CHECK(faultStresses.fluidPressure[p] ==
                AbsApprox(trialFluidPressure(o, p)).epsilon(Epsilon));
        }
      }
    }

    // Assure that qInterpolatedPlus and qInterpolatedMinus are const.
    for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
      for (size_t q = 0; q < misc::NumQuantities<Cfg>; q++) {
        for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
          CHECK(qIPlus[o][q][p] == qP(o, q, p));
          CHECK(qIMinus[o][q][p] == qM(o, q, p));
        }
      }
    }
  }

  SUBCASE("Initialize Traction Results") {
    // the seeding has to happen on every step now, not once up front -- comparing against the
    // trial stress of the current step catches a seed that is left over from an earlier one
    for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
      seedTractionResults(o);
      friction_law::common::precomputeStressFromQInterpolated<Cfg>(faultStresses,
                                                                   impAndEta,
                                                                   impMats,
                                                                   nodalParams,
                                                                   qInterpolatedPlus,
                                                                   qInterpolatedMinus,
                                                                   1.0,
                                                                   o);
      friction_law::common::initializeTractionResults<Cfg>(faultStresses, tractionResults);

      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        // the trial normal stress of *this* step is seeded ...
        CHECK(tractionResults.normalStress[p] ==
              AbsApprox(trialNormalStress(o, p)).epsilon(Epsilon));
        // ... i.e. the value put there beforehand is really gone ...
        CHECK(tractionResults.normalStress[p] != AbsApprox(tn(o, p)).epsilon(Epsilon));
        // ... the pore pressure of a porous medium as well ...
        if constexpr (PorousFault<Cfg>) {
          CHECK(tractionResults.fluidPressure[p] ==
                AbsApprox(trialFluidPressure(o, p)).epsilon(Epsilon));
          CHECK(tractionResults.fluidPressure[p] != AbsApprox(tf(o, p)).epsilon(Epsilon));
        }
        // ... and nothing else is touched
        CHECK(tractionResults.traction1[p] == AbsApprox(t1(o, p)).epsilon(Epsilon));
        CHECK(tractionResults.traction2[p] == AbsApprox(t2(o, p)).epsilon(Epsilon));
      }
    }
  }

  SUBCASE("Postcompute Imposed State") {
    // finalizeImposedState has to overwrite the output, not accumulate into it
    for (size_t i = 0; i < tensor::QInterpolated<Cfg>::size(); i++) {
      imposedStatePlus[i] = static_cast<real>(-1.0);
      imposedStateMinus[i] = static_cast<real>(-1.0);
    }

    for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
      seedTractionResults(o);
      friction_law::common::postcomputeImposedStateFromNewStress<Cfg>(imposedState,
                                                                      faultStresses,
                                                                      tractionResults,
                                                                      impAndEta,
                                                                      impMats,
                                                                      qInterpolatedPlus,
                                                                      qInterpolatedMinus,
                                                                      o,
                                                                      timeWeights[o]);
    }
    friction_law::common::finalizeImposedState<Cfg>(
        imposedState, imposedStatePlus, imposedStateMinus);

    for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
      // index 0: Minus side
      // index 1: Plus side
      real expectedNormalStress[2]{};
      real expectedTraction1[2]{};
      real expectedTraction2[2]{};
      real expectedU[2]{};
      real expectedV[2]{};
      real expectedW[2]{};
      real expectedFluidPressure[2]{};
      real expectedFluidU[2]{};
      for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
        expectedNormalStress[0] += timeWeights[o] * tn(o, p);
        expectedTraction1[0] += timeWeights[o] * t1(o, p);
        expectedTraction2[0] += timeWeights[o] * t2(o, p);
        expectedU[0] += timeWeights[o] * (qM(o, 6, p) - invZpNeig * (tn(o, p) - qM(o, 0, p)));
        expectedV[0] += timeWeights[o] * (qM(o, 7, p) - invZsNeig * (t1(o, p) - qM(o, 3, p)));
        expectedW[0] += timeWeights[o] * (qM(o, 8, p) - invZsNeig * (t2(o, p) - qM(o, 5, p)));

        expectedNormalStress[1] += timeWeights[o] * tn(o, p);
        expectedTraction1[1] += timeWeights[o] * t1(o, p);
        expectedTraction2[1] += timeWeights[o] * t2(o, p);
        expectedU[1] += timeWeights[o] * (qP(o, 6, p) + invZp * (tn(o, p) - qP(o, 0, p)));
        expectedV[1] += timeWeights[o] * (qP(o, 7, p) + invZs * (t1(o, p) - qP(o, 3, p)));
        expectedW[1] += timeWeights[o] * (qP(o, 8, p) + invZs * (t2(o, p) - qP(o, 5, p)));

        expectedFluidPressure[0] += timeWeights[o] * tf(o, p);
        expectedFluidU[0] += timeWeights[o] * (qM(o, 10, p) - invZfNeig * (tf(o, p) - qM(o, 9, p)));
        expectedFluidPressure[1] += timeWeights[o] * tf(o, p);
        expectedFluidU[1] += timeWeights[o] * (qP(o, 10, p) + invZf * (tf(o, p) - qP(o, 9, p)));
      }
      CHECK(iSMinus[0][p] == AbsApprox(expectedNormalStress[0]).epsilon(Epsilon));
      CHECK(iSMinus[3][p] == AbsApprox(expectedTraction1[0]).epsilon(Epsilon));
      CHECK(iSMinus[5][p] == AbsApprox(expectedTraction2[0]).epsilon(Epsilon));
      CHECK(iSMinus[6][p] == AbsApprox(expectedU[0]).epsilon(Epsilon));
      CHECK(iSMinus[7][p] == AbsApprox(expectedV[0]).epsilon(Epsilon));
      CHECK(iSMinus[8][p] == AbsApprox(expectedW[0]).epsilon(Epsilon));
      CHECK(iSPlus[0][p] == AbsApprox(expectedNormalStress[1]).epsilon(Epsilon));
      CHECK(iSPlus[3][p] == AbsApprox(expectedTraction1[1]).epsilon(Epsilon));
      CHECK(iSPlus[5][p] == AbsApprox(expectedTraction2[1]).epsilon(Epsilon));
      CHECK(iSPlus[6][p] == AbsApprox(expectedU[1]).epsilon(Epsilon));
      CHECK(iSPlus[7][p] == AbsApprox(expectedV[1]).epsilon(Epsilon));
      CHECK(iSPlus[8][p] == AbsApprox(expectedW[1]).epsilon(Epsilon));
      if constexpr (PorousFault<Cfg>) {
        CHECK(iSMinus[9][p] == AbsApprox(expectedFluidPressure[0]).epsilon(Epsilon));
        CHECK(iSMinus[10][p] == AbsApprox(expectedFluidU[0]).epsilon(Epsilon));
        CHECK(iSPlus[9][p] == AbsApprox(expectedFluidPressure[1]).epsilon(Epsilon));
        CHECK(iSPlus[10][p] == AbsApprox(expectedFluidU[1]).epsilon(Epsilon));
      }

      // YY, ZZ, YZ take no part in the fault-normal Riemann problem; the accumulator never
      // touches them, so finalizeImposedState has to write the zeros through
      CHECK(iSMinus[1][p] == AbsApprox(0.0).epsilon(Epsilon));
      CHECK(iSMinus[2][p] == AbsApprox(0.0).epsilon(Epsilon));
      CHECK(iSMinus[4][p] == AbsApprox(0.0).epsilon(Epsilon));
      CHECK(iSPlus[1][p] == AbsApprox(0.0).epsilon(Epsilon));
      CHECK(iSPlus[2][p] == AbsApprox(0.0).epsilon(Epsilon));
      CHECK(iSPlus[4][p] == AbsApprox(0.0).epsilon(Epsilon));
    }
  }

  SUBCASE("Subtract Own Traces") {
    // the jump against the own trace of either side in the velocity, of the solid and, in a
    // poroelastic medium, of the fluid, the trace integrated with the time weights; the stress
    // stays as it is
    const auto before = [](int side, size_t q, size_t p) {
      return static_cast<real>(side * (1.0 + q) + 0.01 * p);
    };
    ImposedState<Cfg, Executor::Host> state{};
    for (size_t q = 0; q < misc::NumQuantities<Cfg>; q++) {
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        state.plus[q][p] = before(1, q, p);
        state.minus[q][p] = before(-2, q, p);
      }
    }
    friction_law::common::subtractOwnTraces<Cfg>(
        state, qInterpolatedPlus, qInterpolatedMinus, timeWeights);
    for (size_t q = 0; q < misc::NumQuantities<Cfg>; q++) {
      using QI = misc::TransportIndices<Cfg>;
      const bool velocity =
          q == QI::U || q == QI::V || q == QI::W || q == QI::FU || q == QI::FV || q == QI::FW;
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        real tracePlus = 0;
        real traceMinus = 0;
        for (size_t o = 0; velocity && o < misc::TimeSteps<Cfg>; o++) {
          tracePlus += timeWeights[o] * qP(o, q, p);
          traceMinus += timeWeights[o] * qM(o, q, p);
        }
        CHECK(state.plus[q][p] == AbsApprox(before(1, q, p) - tracePlus).epsilon(Epsilon));
        CHECK(state.minus[q][p] == AbsApprox(before(-2, q, p) - traceMinus).epsilon(Epsilon));
      }
    }
  }

  SUBCASE("Device Range Matches Host Range") {
    // The device specializations collapse every point-indexed array to a scalar and address the
    // padded point through startIndex instead. Instantiating them for RangeType::GPU on the host
    // is the only coverage that path gets in a CPU build, and it pins down the host/device index
    // handling that the single-slice rework touches.
    alignas(Alignment) real deviceImposedStatePlus[tensor::QInterpolated<Cfg>::size()] = {};
    alignas(Alignment) real deviceImposedStateMinus[tensor::QInterpolated<Cfg>::size()] = {};
    auto* dSPlus = reinterpret_cast<ImposedStateShapeT>(deviceImposedStatePlus);
    auto* dSMinus = reinterpret_cast<ImposedStateShapeT>(deviceImposedStateMinus);

    for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
      friction_law::common::precomputeStressFromQInterpolated<Cfg>(faultStresses,
                                                                   impAndEta,
                                                                   impMats,
                                                                   nodalParams,
                                                                   qInterpolatedPlus,
                                                                   qInterpolatedMinus,
                                                                   1.0,
                                                                   o);
      friction_law::common::initializeTractionResults<Cfg>(faultStresses, tractionResults);
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        tractionResults.traction1[p] = t1(o, p);
        tractionResults.traction2[p] = t2(o, p);
      }
      friction_law::common::postcomputeImposedStateFromNewStress<Cfg>(imposedState,
                                                                      faultStresses,
                                                                      tractionResults,
                                                                      impAndEta,
                                                                      impMats,
                                                                      qInterpolatedPlus,
                                                                      qInterpolatedMinus,
                                                                      o,
                                                                      timeWeights[o]);
    }
    friction_law::common::finalizeImposedState<Cfg>(
        imposedState, imposedStatePlus, imposedStateMinus);

    for (std::uint32_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
      FaultStresses<Cfg, Executor::Device> deviceFaultStresses{};
      TractionResults<Cfg, Executor::Device> deviceTractionResults{};
      ImposedState<Cfg, Executor::Device> deviceImposedState{};

      for (std::uint32_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
        friction_law::common::precomputeStressFromQInterpolated<Cfg, GpuRange>(deviceFaultStresses,
                                                                               impAndEta,
                                                                               impMats,
                                                                               nodalParams,
                                                                               qInterpolatedPlus,
                                                                               qInterpolatedMinus,
                                                                               1.0,
                                                                               o,
                                                                               p);
        friction_law::common::initializeTractionResults<Cfg, GpuRange>(
            deviceFaultStresses, deviceTractionResults, p);
        deviceTractionResults.traction1[p] = t1(o, p);
        deviceTractionResults.traction2[p] = t2(o, p);
        friction_law::common::postcomputeImposedStateFromNewStress<Cfg, GpuRange>(
            deviceImposedState,
            deviceFaultStresses,
            deviceTractionResults,
            impAndEta,
            impMats,
            qInterpolatedPlus,
            qInterpolatedMinus,
            o,
            timeWeights[o],
            p);
      }
      friction_law::common::finalizeImposedState<Cfg, GpuRange>(
          deviceImposedState, deviceImposedStatePlus, deviceImposedStateMinus, p);
    }

    for (size_t q = 0; q < misc::NumQuantities<Cfg>; q++) {
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        CHECK(dSPlus[q][p] == AbsApprox(iSPlus[q][p]).epsilon(Epsilon).delta(Epsilon));
        CHECK(dSMinus[q][p] == AbsApprox(iSMinus[q][p]).epsilon(Epsilon).delta(Epsilon));
      }
    }

    SUBCASE("Friction energy accumulates in double") {
      // late in a simulation, the sums of the energy output are large and their increments tiny;
      // in single precision, the increments would be rounded away
      DREnergyOutput<Cfg> energyOutput{};
      real slipRateMagnitude[misc::NumPaddedPoints<Cfg>]{};
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        energyOutput.accumulatedSlip[p] = 1.0;
        slipRateMagnitude[p] = static_cast<real>(1e-9);
      }
      // as the padded weights the solver is given: it reads a weight for every padded point
      real spaceWeights[misc::NumPaddedPoints<Cfg>]{};
      const DRGodunovData<Cfg> godunovData{};
      for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
        friction_law::common::accumulateSlipForEnergy<Cfg>(
            energyOutput, slipRateMagnitude, timeWeights[o]);
      }
      friction_law::common::computeFrictionEnergy<Cfg>(energyOutput,
                                                       qInterpolatedPlus,
                                                       qInterpolatedMinus,
                                                       impAndEta,
                                                       impMats,
                                                       timeWeights,
                                                       spaceWeights,
                                                       godunovData,
                                                       false);
      double gain = 0;
      for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
        gain += static_cast<double>(timeWeights[o] * slipRateMagnitude[0]);
      }
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        CHECK(energyOutput.accumulatedSlip[p] - 1.0 == doctest::Approx(gain).epsilon(1e-6));
      }
    }

    SUBCASE("The slip of the energy output takes the slip rate of every point in time") {
      // the slip rate the friction law computes changes from one point in time to the next; the
      // accumulated slip is the quadrature of all of them, on the host and on the device alike
      DREnergyOutput<Cfg> energyOutput{};
      DREnergyOutput<Cfg> deviceEnergyOutput{};
      double expected = 0;
      for (size_t o = 0; o < misc::TimeSteps<Cfg>; o++) {
        real slipRateMagnitude[misc::NumPaddedPoints<Cfg>]{};
        for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
          slipRateMagnitude[p] = static_cast<real>(o + 1);
        }
        friction_law::common::accumulateSlipForEnergy<Cfg>(
            energyOutput, slipRateMagnitude, timeWeights[o]);
        for (std::uint32_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
          friction_law::common::accumulateSlipForEnergy<Cfg, GpuRange>(
              deviceEnergyOutput, slipRateMagnitude, timeWeights[o], p);
        }
        expected += static_cast<double>(timeWeights[o]) * static_cast<double>(o + 1);
      }
      for (size_t p = 0; p < misc::NumPaddedPoints<Cfg>; p++) {
        CHECK(energyOutput.accumulatedSlip[p] == doctest::Approx(expected).epsilon(1e-6));
        CHECK(deviceEnergyOutput.accumulatedSlip[p] == energyOutput.accumulatedSlip[p]);
      }
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("Friction solver event times" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FrictionSolverEventTimes) {
  using real = Real<Cfg>;
  const auto crossingTime = friction_law::common::crossingTime<Cfg>;
  const auto real0 = [](double x) { return static_cast<real>(x); };

  SUBCASE("A crossing is interpolated linearly, rising or falling") {
    CHECK(crossingTime(real0(0.0), real0(2.0), real0(1.0), real0(10.0), real0(12.0)) ==
          doctest::Approx(11.0));
    CHECK(crossingTime(real0(0.8), real0(0.4), real0(0.6), real0(1.0), real0(2.0)) ==
          doctest::Approx(1.5));
    // landing on the threshold exactly, the crossing is at the current time
    CHECK(crossingTime(real0(0.0), real0(1.0), real0(1.0), real0(1.0), real0(2.0)) ==
          doctest::Approx(2.0));
  }

  SUBCASE("A previous value past the threshold gives the previous time") {
    // moving away from the threshold, back toward it, or not at all
    CHECK(crossingTime(real0(2.0), real0(3.0), real0(1.0), real0(5.0), real0(6.0)) == 5.0);
    CHECK(crossingTime(real0(3.0), real0(2.0), real0(1.0), real0(5.0), real0(6.0)) == 5.0);
    CHECK(crossingTime(real0(2.0), real0(2.0), real0(1.0), real0(5.0), real0(6.0)) == 5.0);
    // and so continuously as the current value passes the previous one
    CHECK(crossingTime(real0(2.0), real0(2.001), real0(1.0), real0(5.0), real0(6.0)) == 5.0);
    CHECK(crossingTime(real0(2.0), real0(1.999), real0(1.0), real0(5.0), real0(6.0)) == 5.0);
  }

  // the time points of a step as the time stepping gets them
  const double stepLength = 0.7;
  const auto timePoints =
      seissol::quadrature::shiftedGaussLegendre(misc::TimeSteps<Cfg>, 0, stepLength).first;
  const auto frictionTime = friction_law::FrictionSolver::computeDeltaT<Cfg>(timePoints);
  real deltaT[misc::TimeSteps<Cfg>]{};
  for (std::size_t i = 0; i < misc::TimeSteps<Cfg>; ++i) {
    deltaT[i] = static_cast<real>(frictionTime.deltaT[i]);
  }
  const double tolerance = 64 * std::numeric_limits<real>::epsilon();

  SUBCASE("Sub-step times follow the time points of the step") {
    const double stepStart = 3.0;
    // the last time point of a previous step of the same length
    const double previousStepPoint = stepStart - (stepLength - timePoints.back());
    for (uint32_t k = 0; k < misc::TimeSteps<Cfg>; ++k) {
      CAPTURE(k);
      const auto times = friction_law::common::subStepTimes<Cfg>(real0(stepStart), deltaT, k);
      CHECK(times.point == doctest::Approx(stepStart + timePoints[k]).epsilon(tolerance));
      const double previous = k == 0 ? previousStepPoint : stepStart + timePoints[k - 1];
      CHECK(times.previousPoint == doctest::Approx(previous).epsilon(tolerance));
      const double start = k == 0 ? stepStart : stepStart + timePoints[k - 1];
      CHECK(times.start == doctest::Approx(start).epsilon(tolerance));
      const double end =
          k + 1 < misc::TimeSteps<Cfg> ? stepStart + timePoints[k] : stepStart + stepLength;
      CHECK(times.end == doctest::Approx(end).epsilon(tolerance));
    }
  }

  SUBCASE("The first evaluation of a simulation has no previous one") {
    const auto first = friction_law::common::subStepTimes<Cfg>(real0(0.0), deltaT, 0);
    CHECK(first.previousPoint == 0.0);
    CHECK(first.point == 0.0);
    const auto second = friction_law::common::subStepTimes<Cfg>(real0(0.0), deltaT, 1);
    CHECK(second.previousPoint == doctest::Approx(timePoints[0]).epsilon(tolerance));

    // a prescribed slip rate keeps them too
    const auto rate = friction_law::common::slipRateTimes<Cfg>(first, true);
    CHECK(rate.previousPoint == 0.0);
    CHECK(rate.point == 0.0);
  }

  SUBCASE("A prescribed slip rate belongs to the ends of the sub-step interval") {
    for (uint32_t k = 0; k < misc::TimeSteps<Cfg>; ++k) {
      CAPTURE(k);
      const auto times = friction_law::common::subStepTimes<Cfg>(real0(3.0), deltaT, k);
      const auto rate = friction_law::common::slipRateTimes<Cfg>(times, true);
      CHECK(rate.previousPoint == times.start);
      CHECK(rate.point == times.end);
      const auto solved = friction_law::common::slipRateTimes<Cfg>(times, false);
      CHECK(solved.previousPoint == times.previousPoint);
      CHECK(solved.point == times.point);
    }
  }

  // per point: a previous slip rate below the threshold of 1 mm/s, and a current one above it
  // for all points but the last
  constexpr auto NumPoints = misc::NumPaddedPoints<Cfg>;
  bool pending[NumPoints]{};
  real ruptureTime[NumPoints]{};
  real previousSlipRate[NumPoints]{};
  real slipRate[NumPoints]{};
  for (std::size_t p = 0; p < NumPoints; ++p) {
    pending[p] = true;
    previousSlipRate[p] = static_cast<real>(0.0005 * p / NumPoints);
    slipRate[p] = p + 1 < NumPoints ? static_cast<real>(0.001 * (2 + p)) : 0.0;
  }

  SUBCASE("The rupture time moves with the crossing") {
    friction_law::common::saveRuptureFrontOutput<Cfg>(
        pending, ruptureTime, previousSlipRate, slipRate, real0(2.0), real0(3.0));
    for (std::size_t p = 0; p + 1 < NumPoints; ++p) {
      CAPTURE(p);
      CHECK_FALSE(pending[p]);
      CHECK(ruptureTime[p] ==
            crossingTime(previousSlipRate[p], slipRate[p], real0(0.001), real0(2.0), real0(3.0)));
      CHECK(ruptureTime[p] > 2.0);
      CHECK(ruptureTime[p] <= 3.0);
    }
    CHECK(pending[NumPoints - 1]);
    CHECK(ruptureTime[NumPoints - 1] == 0.0);
  }

  SUBCASE("A rupture at the first evaluation of a simulation is at 0") {
    friction_law::common::saveRuptureFrontOutput<Cfg>(
        pending, ruptureTime, previousSlipRate, slipRate, real0(0.0), real0(0.0));
    CHECK_FALSE(pending[0]);
    CHECK(ruptureTime[0] == 0.0);
  }

  SUBCASE("The device range matches the host range") {
    // the device variant takes the previous slip rate of its point alone
    bool devicePending[NumPoints]{};
    real deviceRuptureTime[NumPoints]{};
    std::copy_n(pending, NumPoints, devicePending);
    for (uint32_t p = 0; p < NumPoints; ++p) {
      const real previous = previousSlipRate[p];
      friction_law::common::saveRuptureFrontOutput<Cfg, friction_law::common::RangeType::GPU>(
          devicePending, deviceRuptureTime, &previous, slipRate, real0(2.0), real0(3.0), p);
    }
    friction_law::common::saveRuptureFrontOutput<Cfg>(
        pending, ruptureTime, previousSlipRate, slipRate, real0(2.0), real0(3.0));
    for (std::size_t p = 0; p < NumPoints; ++p) {
      CAPTURE(p);
      CHECK(devicePending[p] == pending[p]);
      CHECK(deviceRuptureTime[p] == ruptureTime[p]);
    }
  }
}

// ---------------------------------------------------------------------------
// Where the impedance belongs to the point (a damaged material), the precomputation forms it from
// what both sides transport at the point, solves the Riemann problem of the point with it, and
// keeps it with the stresses for the rest of the timestep; the face's own impedances are not read.
// ---------------------------------------------------------------------------
TEST_CASE_TEMPLATE_DEFINE("Friction solver precomputation with the impedance of a point" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          NodalPrecomputation) {
  using real = Real<Cfg>;
  using QI = misc::TransportIndices<Cfg>;
  constexpr auto Points = misc::NumPaddedPoints<Cfg>;
  // relative: the same arithmetic, up to the order of the sums and contractions of products
  const double epsilon = std::is_same_v<real, float> ? 1e-4 : 1e-10;

  const auto faultStresses = std::make_unique<FaultStresses<Cfg, Executor::Host>>();
  // the face holds no impedance: a precomputation that read it would come out as zero
  const ImpedancesAndEta<Cfg> impAndEta{};
  const auto impMats = std::make_unique<ImpedanceMatrices<Cfg>>();

  // the material of the two sides at every point of the face; where it varies inside a cell, the
  // face keeps it per point, and the precomputation reads each point's own (at)
  model::damage::NodalImpedanceParameters<real> point{};
  point.rhoPlus = 2700.0;
  point.rhoMinus = 2600.0;
  point.lambda0Plus = 3.2e10;
  point.lambda0Minus = 2.9e10;
  point.mu0Plus = 3.0e10;
  point.mu0Minus = 2.7e10;
  point.gammaRPlus = point.gammaRMinus = 3.5e10;
  point.xi0Plus = point.xi0Minus = 0.8;
  point.granularPlus[0] = point.granularMinus[0] = 1.2e10;
  point.granularPlus[2] = point.granularMinus[2] = 0.9e10;
  NodalImpedanceParameters<Cfg> params{};
  for (std::size_t p = 0; p < NodalImpedanceParameters<Cfg>::Count; ++p) {
    params.values[p] = point;
    // a material that differs from point to point, where the face keeps one per point
    params.values[p].mu0Plus =
        static_cast<real>(point.mu0Plus * (1.0 + 0.01 * static_cast<double>(p)));
  }

  alignas(Alignment)
      real qInterpolatedPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()] = {{}};
  alignas(Alignment)
      real qInterpolatedMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()] = {{}};
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> qPlus(qInterpolatedPlus[0]);
  const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> qMinus(qInterpolatedMinus[0]);
  constexpr std::uint32_t Step = 1;
  constexpr std::uint32_t Strain[6] = {QI::EXX, QI::EYY, QI::EZZ, QI::EXY, QI::EYZ, QI::EXZ};
  for (std::size_t p = 0; p < Points; ++p) {
    const auto shift = static_cast<real>(p) / Points;
    for (std::size_t k = 0; k < 6; ++k) {
      qPlus[Step][Strain[k]][p] =
          static_cast<real>(1.0e-4 * (k % 2 == 0 ? -1.0 : 1.0) + 1e-5 * shift);
      qMinus[Step][Strain[k]][p] = static_cast<real>(-0.5e-4 * (k % 3 == 0 ? -1.0 : 1.0));
    }
    qPlus[Step][QI::ALPHA][p] = static_cast<real>(0.1 + 0.3 * shift);
    qMinus[Step][QI::ALPHA][p] = static_cast<real>(0.05);
    qPlus[Step][QI::BREAKAGE][p] = static_cast<real>(0.2 * shift);
    qMinus[Step][QI::BREAKAGE][p] = static_cast<real>(0.1);
    qPlus[Step][QI::N][p] = static_cast<real>(-1.0e6 + 1e4 * shift);
    qMinus[Step][QI::N][p] = static_cast<real>(-1.2e6);
    qPlus[Step][QI::T1][p] = static_cast<real>(2.0e5);
    qMinus[Step][QI::T1][p] = static_cast<real>(1.0e5 * shift);
    qPlus[Step][QI::T2][p] = static_cast<real>(-3.0e5);
    qMinus[Step][QI::T2][p] = static_cast<real>(-1.0e5);
    qPlus[Step][QI::U][p] = static_cast<real>(0.1);
    qMinus[Step][QI::U][p] = static_cast<real>(-0.2 * shift);
    qPlus[Step][QI::V][p] = static_cast<real>(0.3);
    qMinus[Step][QI::V][p] = static_cast<real>(0.4);
    qPlus[Step][QI::W][p] = static_cast<real>(-0.1);
    qMinus[Step][QI::W][p] = static_cast<real>(0.05);
  }

  friction_law::common::precomputeStressFromQInterpolated<Cfg>(*faultStresses,
                                                               impAndEta,
                                                               *impMats,
                                                               params,
                                                               qInterpolatedPlus,
                                                               qInterpolatedMinus,
                                                               1.0,
                                                               Step);

  for (std::size_t p = 0; p < Points; ++p) {
    CAPTURE(p);
    real strainPlus[6];
    real strainMinus[6];
    for (std::size_t k = 0; k < 6; ++k) {
      strainPlus[k] = qPlus[Step][Strain[k]][p];
      strainMinus[k] = qMinus[Step][Strain[k]][p];
    }
    real admittancePlus[9];
    real admittanceMinus[9];
    real eta[9];
    real lateralStress[9];
    model::damage::nodalAdmittance(params.at(p),
                                   qPlus[Step][QI::ALPHA][p],
                                   qPlus[Step][QI::BREAKAGE][p],
                                   strainPlus,
                                   qMinus[Step][QI::ALPHA][p],
                                   qMinus[Step][QI::BREAKAGE][p],
                                   strainMinus,
                                   admittancePlus,
                                   admittanceMinus,
                                   eta,
                                   lateralStress);
    // T* = eta (v- - v+ + Y+ T+ + Y- T-), the matrices dense and column major
    const std::uint32_t traction[3] = {QI::N, QI::T1, QI::T2};
    const std::uint32_t velocity[3] = {QI::U, QI::V, QI::W};
    real rhs[3];
    for (std::size_t row = 0; row < 3; ++row) {
      rhs[row] = qMinus[Step][velocity[row]][p] - qPlus[Step][velocity[row]][p];
      for (std::size_t col = 0; col < 3; ++col) {
        rhs[row] += admittancePlus[3 * col + row] * qPlus[Step][traction[col]][p] +
                    admittanceMinus[3 * col + row] * qMinus[Step][traction[col]][p];
      }
    }
    real expected[3]{};
    for (std::size_t row = 0; row < 3; ++row) {
      for (std::size_t col = 0; col < 3; ++col) {
        expected[row] += eta[3 * col + row] * rhs[col];
      }
    }
    CHECK(faultStresses->normalStress[p] == doctest::Approx(expected[0]).epsilon(epsilon));
    CHECK(faultStresses->traction1[p] == doctest::Approx(expected[1]).epsilon(epsilon));
    CHECK(faultStresses->traction2[p] == doctest::Approx(expected[2]).epsilon(epsilon));
    // the matrices the rest of the timestep reads
    for (std::size_t k = 0; k < 9; ++k) {
      CHECK(faultStresses->admittance[k][p] ==
            doctest::Approx(admittancePlus[k]).epsilon(epsilon).scale(admittancePlus[0]));
      CHECK(faultStresses->admittanceNeig[k][p] ==
            doctest::Approx(admittanceMinus[k]).epsilon(epsilon).scale(admittanceMinus[0]));
      CHECK(faultStresses->eta[k][p] == doctest::Approx(eta[k]).epsilon(epsilon).scale(eta[0]));
      CHECK(faultStresses->lateralStress[k][p] ==
            doctest::Approx(lateralStress[k]).epsilon(epsilon).scale(1.0));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(FrictionSolverCommon, LinearDynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(FrictionSolverEventTimes, DynamicRuptureConfigs);
TEST_CASE_TEMPLATE_APPLY(NodalPrecomputation, ConfigsOfMaterial<model::MaterialType::Damage>);

} // namespace seissol::unit_test
