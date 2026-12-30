// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace faultskintest {

/// The traction (sigma_nn, sigma_ns, sigma_nd, -p) and the velocity (v_n, v_s, v_d, q_n) of a side
/// of a face, as FaceCoupling.h has them.
using InterfaceState = Eigen::Matrix<double, 8, 1>;

/// The conductances of the skins (m / (Pa s)): sealed, below, near and above the compliance of the
/// pores (about 1e-7), and none.
constexpr std::array<double, 5> Conductances{
    0, 1e-9, 1e-7, 1e-5, std::numeric_limits<double>::infinity()};

inline model::PoroElasticMaterial sandstone(double porosity, double tortuosity) {
  return model::PoroElasticMaterial(std::vector<double>{
      3.60e10, 2650.0, 4.0e9, 6.0e9, porosity, 1.0e-13, tortuosity, 2.2e9, 1000.0, 1.0e-3});
}

/// What `state` is in the coordinates of the other side, whose normal points the other way.
inline InterfaceState reversed(const InterfaceState& state) {
  InterfaceState signs;
  signs << 1, -1, 1, 1, -1, 1, -1, -1;
  return state.cwiseProduct(signs);
}

/// A face of a fault between two sandstones, with arbitrary unknowns on both sides.
template <typename Cfg>
struct Face {
  using real = Real<Cfg>;
  using Points = real[misc::NumQuantities<Cfg>][misc::NumPaddedPoints<Cfg>];

  model::PoroElasticMaterial plus{sandstone(0.1, 1.0)};
  model::PoroElasticMaterial minus{sandstone(0.3, 2.0)};
  initializer::model::FaultImpedance<model::PoroElasticMaterial> impedance{
      initializer::model::computeFaultImpedance(plus, minus)};
  dr::ImpedancesAndEta<Cfg> impAndEta{};
  dr::ImpedanceMatrices<Cfg> matrices{};
  alignas(Alignment) real qPlus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()]{};
  alignas(Alignment) real qMinus[misc::TimeSteps<Cfg>][tensor::QInterpolated<Cfg>::size()]{};

  Face() {
    for (Eigen::Index col = 0; col < 4; ++col) {
      for (Eigen::Index row = 0; row < 4; ++row) {
        const auto index = col * 4 + row;
        matrices.impedance[index] = static_cast<real>(impedance.admittancePlus(row, col));
        matrices.impedanceNeig[index] = static_cast<real>(impedance.admittanceMinus(row, col));
        matrices.eta[index] = static_cast<real>(impedance.eta(row, col));
      }
    }

    // stresses of a few MPa and the velocities that go with them
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(3);
    std::uniform_real_distribution<double> distribution(-1, 1);
    for (auto* q : {qPlus, qMinus}) {
      for (std::size_t o = 0; o < misc::TimeSteps<Cfg>; ++o) {
        auto& values = *reinterpret_cast<Points*>(q[o]);
        for (std::size_t quantity = 0; quantity < misc::NumQuantities<Cfg>; ++quantity) {
          for (auto& value : values[quantity]) {
            value = static_cast<real>(scaleOf(quantity) * distribution(generator));
          }
        }
      }
    }
  }

  static double scaleOf(std::size_t quantity) {
    using namespace dr::misc::quantity_indices;
    return quantity < U || quantity == FP ? 1e6 : 0.1;
  }

  /// the unknowns `values` of a side at the point `point`
  static InterfaceState stateOf(const Points& values, std::size_t point) {
    using namespace dr::misc::quantity_indices;
    InterfaceState state;
    state << values[N][point], values[T1][point], values[T2][point], -values[FP][point],
        values[U][point], values[V][point], values[W][point], values[FU][point];
    return state;
  }

  [[nodiscard]] InterfaceState plusState(std::size_t step, std::size_t point) const {
    return stateOf(*reinterpret_cast<const Points*>(qPlus[step]), point);
  }
  [[nodiscard]] InterfaceState minusState(std::size_t step, std::size_t point) const {
    return stateOf(*reinterpret_cast<const Points*>(qMinus[step]), point);
  }
};

/// What a fault that does not slip makes of the unknowns of a face at a time point: the stresses,
/// and the states of both sides.
template <typename Cfg, Executor Exec>
struct LockedFault {
  dr::FaultStresses<Cfg, Exec> stresses{};
  dr::TractionResults<Cfg, Exec> tractions{};
  dr::ImposedState<Cfg, Exec> imposed{};

  template <dr::friction_law::common::RangeType Type>
  static LockedFault solve(const Face<Cfg>& face,
                           const dr::FaultSkin<Cfg>& skin,
                           misc::StrengthPorePressure strengthPorePressure,
                           std::uint32_t step,
                           std::uint32_t point) {
    using namespace dr::friction_law::common;
    LockedFault fault;
    precomputeStressFromQInterpolated<Cfg, Type>(
        fault.stresses, face.impAndEta, face.matrices, face.qPlus, face.qMinus, 1, step, point);
    holdBackPoreFluid<Cfg, Type>(
        fault.stresses, skin, strengthPorePressure, face.qPlus, face.qMinus, 1, step, point);
    initializeTractionResults<Cfg, Type>(fault.stresses, fault.tractions, point);
    using Range = NumPoints<Cfg, Type>::Range;
    for (auto index = Range::Start; index < Range::End; index += Range::Step) {
      const auto i = point + index;
      fault.tractions.traction1[i] = fault.stresses.traction1[i];
      fault.tractions.traction2[i] = fault.stresses.traction2[i];
    }
    postcomputeImposedStateFromNewStress<Cfg, Type>(fault.imposed,
                                                    fault.stresses,
                                                    fault.tractions,
                                                    face.impAndEta,
                                                    face.matrices,
                                                    face.qPlus,
                                                    face.qMinus,
                                                    step,
                                                    1,
                                                    point);
    return fault;
  }
};

/// Checks that the states `actual` and `expected` agree up to rounding in the precision `T`.
template <typename T>
void checkState(const InterfaceState& actual, const InterfaceState& expected) {
  constexpr double Tolerance = 1e3 * std::numeric_limits<T>::epsilon();
  for (Eigen::Index i = 0; i < expected.size(); ++i) {
    CAPTURE(i);
    const double scale = i < 4 ? 1e6 : 0.1;
    CHECK(std::abs(actual(i) - expected(i)) <= Tolerance * scale);
  }
}

} // namespace faultskintest

TEST_CASE_TEMPLATE_DEFINE("A locked fault that holds back the pore fluid is a face with a skin" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          LockedFaultSkin) {
  using real = Real<Cfg>;
  using namespace faultskintest;
  using Locked = LockedFault<Cfg, Executor::Host>;
  constexpr auto Host = dr::friction_law::common::RangeType::CPU;

  const Face<Cfg> face;
  const auto zPlus = model::faceImpedance(face.plus);
  const auto zMinus = model::faceImpedance(face.minus);

  for (const double conductance : Conductances) {
    CAPTURE(conductance);
    const auto skin = initializer::model::faultSkin<Cfg>(face.impedance, conductance);
    CHECK(skin.exists == !std::isinf(conductance));
    CHECK(skin.pressureCompliance > 0);

    // the states on both sides, each in the coordinates in which the normal leaves the side
    const auto ofPlus = model::interfaceGodunov(zPlus, zMinus, conductance);
    const auto ofMinus = model::interfaceGodunov(zMinus, zPlus, conductance);

    for (std::uint32_t step = 0; step < misc::TimeSteps<Cfg>; ++step) {
      const auto fault =
          Locked::template solve<Host>(face, skin, misc::StrengthPorePressure::Mean, step, 0);
      const auto larger =
          Locked::template solve<Host>(face, skin, misc::StrengthPorePressure::Maximum, step, 0);

      for (std::size_t point = 0; point < misc::NumPaddedPoints<Cfg>; ++point) {
        const auto plus = face.plusState(step, point);
        const auto minus = face.minusState(step, point);
        const InterfaceState expectedPlus = ofPlus.local * plus + ofPlus.neighbor * minus;
        const InterfaceState expectedMinus =
            reversed(ofMinus.local * reversed(minus) + ofMinus.neighbor * reversed(plus));
        checkState<real>(Face<Cfg>::stateOf(fault.imposed.plus, point), expectedPlus);
        checkState<real>(Face<Cfg>::stateOf(fault.imposed.minus, point), expectedMinus);

        // the strength does not change the waves, but takes one of two pressures
        const double tolerance = 1e9 * std::numeric_limits<real>::epsilon();
        const double pressurePlus = -expectedPlus(3);
        const double pressureMinus = -expectedMinus(3);
        CHECK(fault.stresses.normalStress[point] == larger.stresses.normalStress[point]);
        CHECK(std::abs(fault.stresses.fluidPressure[point] - (pressurePlus + pressureMinus) / 2) <=
              tolerance);
        CHECK(std::abs(larger.stresses.fluidPressure[point] -
                       std::max(pressurePlus, pressureMinus)) <= tolerance);
      }
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("The skin of a fault on the device is the one on the host" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultSkinRanges) {
  using real = Real<Cfg>;
  using namespace faultskintest;
  using dr::friction_law::common::RangeType;
  using OnHost = LockedFault<Cfg, Executor::Host>;
  using OnDevice = LockedFault<Cfg, Executor::Device>;
  constexpr double Tolerance = 1e2 * std::numeric_limits<real>::epsilon();

  const Face<Cfg> face;
  // another conductance at each point
  auto skin = initializer::model::faultSkin<Cfg>(face.impedance, 0);
  for (std::size_t point = 0; point < misc::NumPaddedPoints<Cfg>; ++point) {
    skin.conductance[point] = static_cast<real>(Conductances[point % Conductances.size()]);
  }

  for (const auto rule : {misc::StrengthPorePressure::Mean, misc::StrengthPorePressure::Maximum}) {
    const auto host = OnHost::template solve<RangeType::CPU>(face, skin, rule, 0, 0);
    for (std::uint32_t point = 0; point < misc::NumPaddedPoints<Cfg>; ++point) {
      const auto device = OnDevice::template solve<RangeType::GPU>(face, skin, rule, 0, point);
      const auto agree = [&](double onDevice, double onHost, double scale) {
        CHECK(std::abs(onDevice - onHost) <= Tolerance * scale);
      };
      agree(device.stresses.normalStress[point], host.stresses.normalStress[point], 1e6);
      agree(device.stresses.fluidPressure[point], host.stresses.fluidPressure[point], 1e6);
      agree(
          device.stresses.sidePressures.plus[point], host.stresses.sidePressures.plus[point], 1e6);
      agree(device.stresses.sidePressures.minus[point],
            host.stresses.sidePressures.minus[point],
            1e6);
      for (std::size_t quantity = 0; quantity < misc::NumQuantities<Cfg>; ++quantity) {
        const double scale = Face<Cfg>::scaleOf(quantity);
        agree(device.imposed.plus[quantity][point], host.imposed.plus[quantity][point], scale);
        agree(device.imposed.minus[quantity][point], host.imposed.minus[quantity][point], scale);
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(LockedFaultSkin, ConfigsOfMaterial<model::MaterialType::Poroelastic>);
TEST_CASE_TEMPLATE_APPLY(FaultSkinRanges, ConfigsOfMaterial<model::MaterialType::Poroelastic>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_T_H_
