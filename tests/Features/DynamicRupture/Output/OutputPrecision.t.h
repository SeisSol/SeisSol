// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/BasisFunction.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Output/ReferenceSum.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/MaterialOperators.h"

#include <cmath>
#include <cstddef>
#include <random>

namespace seissol::unit_test {

// The fault output computes in double precision in every configuration, from what the solver stores
// in the precision of the configuration: the slip rate is the difference of two tractions.

TEST_CASE_TEMPLATE_DEFINE("What a cell transports at an output point is in double precision" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          FaultPointPrecision) {
  constexpr auto Variant = configIdOf<Cfg>();
  constexpr std::size_t Transported = model::totalExtent(model::MaterialOf<Cfg>::TransportGroups);

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  alignas(Alignment) Real<Cfg> dofs[tensor::I<Cfg>::size()]{};
  auto dofsView = init::I<Cfg>::view::create(dofs);
  fillRandom(dofsView, generator);

  // the frame of a face in general position
  const double cos1 = std::cos(0.7);
  const double sin1 = std::sin(0.7);
  const double cos2 = std::cos(0.4);
  const double sin2 = std::sin(0.4);
  const CoordinateT normal{cos1 * cos2, sin1 * cos2, sin2};
  const CoordinateT tangent1{-sin1, cos1, 0};
  const CoordinateT tangent2{-cos1 * sin2, -sin1 * sin2, cos2};
  alignas(Alignment) double rotation[tensor::rotateToFace<Cfg>::size()]{};
  auto rotationView = init::rotateToFace<Cfg>::view::create(rotation);
  model::detail::writeRotationBlocks<true>(
      model::MaterialOf<Cfg>::TransportGroups, normal, tangent1, tangent2, rotationView);

  const basis_function::SampledBasisFunctions<double> basis(Cfg::ConvergenceOrder, 0.17, 0.0, 0.31);

  alignas(Alignment) double values[tensor::QAtFacePoint<Cfg>::size()]{};
  runtime::dynamicRupture::kernel::evaluateFaceAlignedDOFSAtPoint krnl;
  krnl.rotateToFace = runtime::init::rotateToFace::view(Variant, rotation);
  krnl.I = runtime::init::I::view(Variant, dofs);
  krnl.basisFunctionsAtPoint =
      runtime::init::basisFunctionsAtPoint::view(Variant, basis.data().data());
  krnl.QAtFacePoint = runtime::init::QAtFacePoint::view(Variant, values);
  krnl.execute(Variant);
  auto valuesView = init::QAtFacePoint<Cfg>::view::create(values);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto q = multisim::simtensor<Cfg>(dofsView, sim);
    const auto qAtPoint = multisim::simtensor<Cfg>(valuesView, sim);
    // (not the memory variables that a solver may have among the quantities: a fault reads none)
    for (std::size_t i = 0; i < Transported; ++i) {
      CAPTURE(i);
      ReferenceSum value;
      for (std::size_t j = 0; j < q.shape(1); ++j) {
        if (!rotationView.isInRange(i, j)) {
          continue;
        }
        for (std::size_t k = 0; k < basis.size(); ++k) {
          value.add(rotationView(i, j) * q(k, j) * basis.data()[k]);
        }
      }
      CHECK(qAtPoint(i) == value.approx());
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(FaultPointPrecision, DynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE("The static frictional work of a fault is in double precision" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          StaticWorkPrecision) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20261223);
  alignas(Alignment) real plus[tensor::QInterpolatedPlus<Cfg>::size()]{};
  auto plusView = init::QInterpolatedPlus<Cfg>::view::create(plus);
  fillRandom(plusView, generator);
  alignas(Alignment) real minus[tensor::QInterpolatedMinus<Cfg>::size()]{};
  auto minusView = init::QInterpolatedMinus<Cfg>::view::create(minus);
  fillRandom(minusView, generator);
  alignas(Alignment) real plusMatrix[tensor::tractionPlusMatrix<Cfg>::size()]{};
  auto plusMatrixView = init::tractionPlusMatrix<Cfg>::view::create(plusMatrix);
  fillRandom(plusMatrixView, generator);
  alignas(Alignment) real minusMatrix[tensor::tractionMinusMatrix<Cfg>::size()]{};
  auto minusMatrixView = init::tractionMinusMatrix<Cfg>::view::create(minusMatrix);
  fillRandom(minusMatrixView, generator);
  alignas(Alignment) real slip[tensor::slipInterpolated<Cfg>::size()]{};
  auto slipView = init::slipInterpolated<Cfg>::view::create(slip);
  fillRandom(slipView, generator);

  alignas(Alignment) double traction[tensor::tractionInterpolated<Cfg>::size()]{};
  runtime::dynamicRupture::kernel::computeTractionInterpolated tractionKrnl;
  tractionKrnl.QInterpolatedPlus = runtime::init::QInterpolatedPlus::view(Variant, plus);
  tractionKrnl.QInterpolatedMinus = runtime::init::QInterpolatedMinus::view(Variant, minus);
  tractionKrnl.tractionPlusMatrix = runtime::init::tractionPlusMatrix::view(Variant, plusMatrix);
  tractionKrnl.tractionMinusMatrix = runtime::init::tractionMinusMatrix::view(Variant, minusMatrix);
  tractionKrnl.tractionInterpolated = runtime::init::tractionInterpolated::view(Variant, traction);
  tractionKrnl.execute(Variant);
  auto tractionView = init::tractionInterpolated<Cfg>::view::create(traction);

  // (the kernel adds to what is there)
  constexpr double Before = 0.3;
  constexpr double Area = 0.7;
  alignas(Alignment) double work[tensor::staticFrictionalWork<Cfg>::size()]{};
  auto workView = init::staticFrictionalWork<Cfg>::view::create(work);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    multisim::simtensor<Cfg>(workView, sim)(0) = Before;
  }
  runtime::dynamicRupture::kernel::accumulateStaticFrictionalWork workKrnl;
  workKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, slip);
  workKrnl.tractionInterpolated = runtime::init::tractionInterpolated::view(Variant, traction);
  workKrnl.staticFrictionalWork = runtime::init::staticFrictionalWork::view(Variant, work);
  workKrnl.minusSurfaceArea = -Area;
  workKrnl.execute(Variant);

  const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto qPlus = multisim::simtensor<Cfg>(plusView, sim);
    const auto qMinus = multisim::simtensor<Cfg>(minusView, sim);
    const auto slipSim = multisim::simtensor<Cfg>(slipView, sim);
    const auto tractionSim = multisim::simtensor<Cfg>(tractionView, sim);
    ReferenceSum energy;
    energy.add(Before);
    for (std::size_t point = 0; point < tractionSim.shape(0); ++point) {
      CAPTURE(point);
      for (std::size_t p = 0; p < tractionSim.shape(1); ++p) {
        CAPTURE(p);
        ReferenceSum component;
        for (std::size_t q = 0; q < qPlus.shape(1); ++q) {
          if (plusMatrixView.isInRange(q, p)) {
            component.add(static_cast<double>(qPlus(point, q)) * plusMatrixView(q, p));
          }
          if (minusMatrixView.isInRange(q, p)) {
            component.add(static_cast<double>(qMinus(point, q)) * minusMatrixView(q, p));
          }
        }
        CHECK(tractionSim(point, p) == component.approx());
        energy.add(-Area * tractionSim(point, p) * slipSim(point, p) * weights(point));
      }
    }
    CHECK(multisim::simtensor<Cfg>(workView, sim)(0) == energy.approx());
  }
}

TEST_CASE_TEMPLATE_APPLY(StaticWorkPrecision, DynamicRuptureConfigs);

} // namespace seissol::unit_test
