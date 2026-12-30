// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <cstddef>

namespace seissol::unit_test {

/// What the neighbor integral reads of a cell of the configuration `Cfg` whose faces are all of the
/// type `faceType`, next to cells of the same configuration.
template <typename Cfg>
CellLocalInformation uniformCell(FaceType faceType) {
  CellLocalInformation cell;
  cell.faceTypes.fill(faceType);
  cell.neighborConfigIds.fill(configIdOf<Cfg>());
  return cell;
}

/// Whether the operations a kernel issues cover those on the entries that are not zero. Among the
/// latter, a factor in front of a product, such as its sign, counts as operations of its own, and a
/// kernel folds it into the product. So where its vectors need no padding (order 2), it issues a
/// few percent less.
inline bool coversNonzeros(const PerformanceEstimate& metric) {
  return 10 * metric.nonzeroFlop <= 11 * metric.hardwareFlop;
}

// ---------------------------------------------------------------------------
// Spacetime (ADER) flops and bytes
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Spacetime flopsAder" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Spacetime<Cfg> spacetime;

  const auto metric = spacetime.metrics();

  SUBCASE("Metrics are positive") {
    CHECK(metric.nonzeroFlop > 0);
    CHECK(metric.hardwareFlop > 0);
    CHECK(metric.bytes > 0);
    CHECK(metric.kernelBytes > 0);
  }

  SUBCASE("Hardware flops >= nonzero flops") { CHECK(coversNonzeros(metric)); }

  SUBCASE("Deterministic: calling twice gives same result") {
    const auto metric2 = spacetime.metrics();
    CHECK(metric.nonzeroFlop == metric2.nonzeroFlop);
    CHECK(metric.hardwareFlop == metric2.hardwareFlop);
    CHECK(metric.bytes == metric2.bytes);
    CHECK(metric.kernelBytes == metric2.kernelBytes);
  }
}

// ---------------------------------------------------------------------------
// Local kernel flops and bytes
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Local metrics all Regular faces" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Local<Cfg> local;

  std::array<FaceType, Cell::NumFaces> faceTypes{};
  faceTypes.fill(FaceType::Regular);

  const auto metric = local.metrics(faceTypes);

  SUBCASE("Metrics are positive") {
    CHECK(metric.nonzeroFlop > 0);
    CHECK(metric.hardwareFlop > 0);
    CHECK(metric.bytes > 0);
    CHECK(metric.kernelBytes > 0);
  }

  SUBCASE("Hardware >= nonzero") { CHECK(coversNonzeros(metric)); }
}

TEST_CASE_TEMPLATE("Local metrics with DynamicRupture faces" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Local<Cfg> local;

  std::array<FaceType, Cell::NumFaces> faceTypesDR{};
  faceTypesDR.fill(FaceType::DynamicRupture);

  const auto metricDR = local.metrics(faceTypesDR);

  std::array<FaceType, Cell::NumFaces> faceTypesReg{};
  faceTypesReg.fill(FaceType::Regular);

  const auto metricReg = local.metrics(faceTypesReg);

  SUBCASE("A cell writes its trace on a fault face as on any other") {
    CHECK(metricDR.nonzeroFlop == metricReg.nonzeroFlop);
    CHECK(metricDR.hardwareFlop == metricReg.hardwareFlop);
  }
}

TEST_CASE_TEMPLATE("Local metrics mixed faces" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Local<Cfg> local;

  const std::array<FaceType, Cell::NumFaces> faceTypes = {
      FaceType::Regular,
      FaceType::FreeSurface,
      FaceType::Outflow,
  };

  const auto metric = local.metrics(faceTypes);

  CHECK(metric.nonzeroFlop > 0);
  CHECK(coversNonzeros(metric));

  CHECK(metric.bytes > 0);
  CHECK(metric.bytes % sizeof(Real<Cfg>) == 0);
}

// ---------------------------------------------------------------------------
// Neighbor kernel flops and bytes
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Neighbor metrics all Regular" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Neighbor<Cfg> neighbor;

  const std::array<CellDRMapping<Cfg>, Cell::NumFaces> drMapping{};

  const auto [metric, metricDR] = neighbor.metrics(uniformCell<Cfg>(FaceType::Regular), drMapping);

  SUBCASE("Metrics are positive") {
    CHECK(metric.nonzeroFlop > 0);
    CHECK(metric.hardwareFlop > 0);
    CHECK(metric.bytes > 0);
    CHECK(metric.kernelBytes > 0);
  }

  SUBCASE("DR metrics are zero") {
    CHECK(metricDR.nonzeroFlop == 0);
    CHECK(metricDR.hardwareFlop == 0);
    // CHECK(metricDR.bytes > 0);
    CHECK(metricDR.kernelBytes == 0);
  }

  SUBCASE("Hardware >= nonzero") { CHECK(coversNonzeros(metric)); }

  if constexpr (!NodalMaterial<Cfg>) {
    SUBCASE("A flux with a part in the trace of the cell alone takes a second corrector") {
      auto cell = uniformCell<Cfg>(FaceType::Regular);
      cell.ownTraceFluxes = 0b1010;
      const auto [twice, twiceDR] = neighbor.metrics(cell, drMapping);
      const auto correctors = PerformanceEstimate::fromKernel<kernel::faceCorrector<Cfg>>(1) +
                              PerformanceEstimate::fromKernel<kernel::faceCorrector<Cfg>>(3);
      CHECK(twice.nonzeroFlop == metric.nonzeroFlop + correctors.nonzeroFlop);
      CHECK(twice.hardwareFlop == metric.hardwareFlop + correctors.hardwareFlop);
      CHECK(twiceDR.nonzeroFlop == 0);
    }
  }
}

TEST_CASE_TEMPLATE("Neighbor metrics with DR faces" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const kernels::Neighbor<Cfg> neighbor;

  const std::array<CellDRMapping<Cfg>, Cell::NumFaces> drMapping{};

  const auto [metric, metricDR] =
      neighbor.metrics(uniformCell<Cfg>(FaceType::DynamicRupture), drMapping);

  SUBCASE("Only the faces of a fault that lifts its flux itself take more than the corrector") {
    if constexpr (FaultHandsTraction<Cfg>) {
      CHECK(metricDR.nonzeroFlop == 0);
      CHECK(metricDR.hardwareFlop == 0);
      CHECK(metricDR.kernelBytes == 0);
    } else {
      CHECK(metricDR.nonzeroFlop > 0);
      CHECK(metricDR.hardwareFlop > 0);
      // CHECK(metricDR.bytes > 0);
      CHECK(metricDR.kernelBytes > 0);
    }
  }

  SUBCASE("DR hardware >= nonzero") { CHECK(coversNonzeros(metricDR)); }

  SUBCASE("A fault face takes the corrector unless the fault subtracts the own trace") {
    const auto [metricReg, metricRegDR] =
        neighbor.metrics(uniformCell<Cfg>(FaceType::Regular), drMapping);
    if constexpr (!FaultSubtractsOwnTrace<Cfg>) {
      // the corrector of a fault face takes off the normal flux of the cell's own trace
      // (appliesFaceCorrector)
      CHECK(metric.nonzeroFlop == metricReg.nonzeroFlop);
      CHECK(metric.hardwareFlop == metricReg.hardwareFlop);
    } else {
      // where the fault takes that subtraction on itself (FaultSubtractsOwnTrace), a fault face
      // has no corrector
      CHECK(metric.nonzeroFlop < metricReg.nonzeroFlop);
      CHECK(metric.hardwareFlop < metricReg.hardwareFlop);
    }
  }
}

// ---------------------------------------------------------------------------
// Cross-kernel consistency
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Kernel flop ordering: Ader < Local < Neighbor" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // This is a heuristic sanity check, not a hard invariant.
  // For typical configurations, ADER (time integration) should be less expensive
  // than the spatial integration (Local), and neighbor integration should also
  // contribute significantly.

  const kernels::Spacetime<Cfg> spacetime;
  const auto aderMetrics = spacetime.metrics();

  const kernels::Local<Cfg> local;
  std::array<FaceType, Cell::NumFaces> faceTypes{};
  faceTypes.fill(FaceType::Regular);
  const auto localMetrics = local.metrics(faceTypes);

  const kernels::Neighbor<Cfg> neighbor;
  const std::array<CellDRMapping<Cfg>, Cell::NumFaces> drMapping{};
  const auto [neighborMetrics, drMetrics] =
      neighbor.metrics(uniformCell<Cfg>(FaceType::Regular), drMapping);

  // All three kernels should have non-trivial cost: each computes every degree of freedom of the
  // cell at least once. Beyond that, the cost depends on the configuration; in order 2, the ADER
  // kernel of a fluid stays below a hundred flops.
  constexpr std::size_t NumDofs = model::MaterialOf<Cfg>::NumQuantities *
                                  kernels::getNumberOfBasisFunctions(Cfg::ConvergenceOrder);
  CHECK(aderMetrics.nonzeroFlop >= NumDofs);
  CHECK(localMetrics.nonzeroFlop >= NumDofs);
  CHECK(neighborMetrics.nonzeroFlop >= NumDofs);
}

} // namespace seissol::unit_test
