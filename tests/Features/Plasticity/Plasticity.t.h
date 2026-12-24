// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::unit_test {

// ---------------------------------------------------------------------------
// computeRelaxTime: pure constexpr math
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Plasticity computeRelaxTime" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using Plasticity = seissol::kernels::Plasticity<Cfg>;
  SUBCASE("tV = 0 → factor = 1 (instantaneous relaxation)") {
    CHECK(Plasticity::computeRelaxTime(0.0, 1.0) == doctest::Approx(1.0));
    CHECK(Plasticity::computeRelaxTime(0.0, 0.5) == doctest::Approx(1.0));
    CHECK(Plasticity::computeRelaxTime(0.0, 0.001) == doctest::Approx(1.0));
  }

  SUBCASE("tV > 0 → exponential decay factor") {
    // computeRelaxTime(tV, dt) = -expm1(-dt/tV) = 1 - exp(-dt/tV)
    const double tV = 0.1;
    const double dt = 0.05;
    const double expected = 1.0 - std::exp(-dt / tV);
    CHECK(Plasticity::computeRelaxTime(tV, dt) == doctest::Approx(expected));
  }

  SUBCASE("Small dt/tV ratio (nearly no relaxation)") {
    const double tV = 100.0;
    const double dt = 0.001;
    double result = Plasticity::computeRelaxTime(tV, dt);
    // For small dt/tV: result ≈ dt/tV
    CHECK(result == doctest::Approx(dt / tV).epsilon(1e-4));
    CHECK(result > 0.0);
    CHECK(result < 1.0);
  }

  SUBCASE("Large dt/tV ratio (full relaxation)") {
    const double tV = 0.001;
    const double dt = 10.0;
    double result = Plasticity::computeRelaxTime(tV, dt);
    // For large dt/tV: result ≈ 1
    CHECK(result == doctest::Approx(1.0).epsilon(1e-6));
  }

  SUBCASE("dt = tV → known value") {
    const double tV = 1.0;
    const double dt = 1.0;
    // 1 - exp(-1) ≈ 0.6321
    CHECK(Plasticity::computeRelaxTime(tV, dt) == doctest::Approx(1.0 - std::exp(-1.0)));
  }

  SUBCASE("Result is always in (0, 1] for tV > 0") {
    for (const double tV : {0.01, 0.1, 1.0, 10.0, 100.0}) {
      for (const double dt : {0.001, 0.01, 0.1, 1.0, 10.0}) {
        double result = Plasticity::computeRelaxTime(tV, dt);
        CHECK(result > 0.0);
        CHECK(result <= 1.0);
      }
    }
  }

  SUBCASE("Monotone in dt for fixed tV") {
    const double tV = 1.0;
    double prev = 0.0;
    for (const double dt : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0}) {
      double result = Plasticity::computeRelaxTime(tV, dt);
      CHECK(result > prev);
      prev = result;
    }
  }
}

// ---------------------------------------------------------------------------
// flopsPlasticity: generated code constants
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("Plasticity metrics" * doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using Plasticity = seissol::kernels::Plasticity<Cfg>;
  const auto [metricsCheck, metricsYield] = Plasticity::metrics();

  SUBCASE("Check flops are positive") {
    CHECK(metricsCheck.nonzeroFlop > 0);
    CHECK(metricsCheck.hardwareFlop > 0);
  }

  SUBCASE("Yield flops are positive") {
    CHECK(metricsYield.nonzeroFlop > 0);
    CHECK(metricsYield.hardwareFlop > 0);
  }

  SUBCASE("Hardware flops >= nonzero flops") {
    CHECK(metricsCheck.hardwareFlop >= metricsCheck.nonzeroFlop);
    CHECK(metricsYield.hardwareFlop >= metricsYield.nonzeroFlop);
  }
}

// ---------------------------------------------------------------------------
// computePlasticity: which cells get the plastic correction
// ---------------------------------------------------------------------------

// One cell under uniform pure shear: the modal DOFs are zero, and the initial loading is
// sigma_xy = ShearStress at every node. The mean stress then vanishes and tau = ShearStress at
// every node, and with zero bulk friction the yield stress of a node is its cohesion. Each node is
// given a cohesion of either half or twice ShearStress, so it is chosen exactly which nodes yield.
template <typename Cfg>
class ShearedPlasticityCell {
  public:
  using Plasticity = seissol::kernels::Plasticity<Cfg>;
  using real = Real<Cfg>;

  static constexpr std::size_t NumNodes = model::PlasticityData<Cfg>::PointCount;
  static constexpr std::size_t ComponentXY = 3;

  static constexpr double ShearStress = 1.0e6;
  static constexpr double Mu = 3.0e10;
  static constexpr double RelaxationTime = 0.1;
  static constexpr double TimeStep = 1.0e-3;

  // At a yielding node, the yield factor is (taulim / tau - 1) r = -r / 2, with
  // r = 1 - exp(-dt / tV): the relaxation releases r ShearStress / 2 of the shear stress, which
  // turns into the plastic strain strain_xy = -yield s_xy / (2 mu) = r ShearStress / (4 mu), while
  // the other components stay zero. eta grows by sqrt(0.5 dstrain_ij dstrain_ij), in which
  // strain_xy occurs as strain_xy and as strain_yx, by strain_xy.
  static double yieldingNodeStrainXY(double relaxationTime = RelaxationTime) {
    return Plasticity::computeRelaxTime(relaxationTime, TimeStep) * ShearStress / (4 * Mu);
  }
  static double yieldingNodeEta(double relaxationTime = RelaxationTime) {
    return yieldingNodeStrainXY(relaxationTime);
  }

  // Runs the kernel once on the zero DOFs and plastic strains, with the relaxation time
  // `relaxationTime`; node `i` yields iff `yields(i)`.
  template <typename YieldsT>
  std::size_t run(const YieldsT& yields, double relaxationTime = RelaxationTime) {
    std::vector<model::Plasticity> parameters(NumNodes);
    for (std::size_t node = 0; node < NumNodes; ++node) {
      parameters[node].bulkFriction = 0;
      parameters[node].plastCo = yields(node) ? ShearStress / 2 : ShearStress * 2;
      parameters[node].sXY = ShearStress;
    }
    std::array<const model::Plasticity*, Cfg::NumSimulations> perSimulation{};
    perSimulation.fill(parameters.data());

    model::ElasticMaterial material;
    material.mu = Mu;
    material.lambda = Mu;
    const model::PlasticityData<Cfg> plasticityData(perSimulation, &material, true);

    dofs_.fill(0);
    pstrain_.fill(0);
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    return Plasticity::computePlasticity(
        static_cast<real>(Plasticity::computeRelaxTime(relaxationTime, TimeStep)),
        &global,
        &plasticityData,
        dofs_.data(),
        pstrain_.data());
  }

  [[nodiscard]] bool dofsUnchanged() const {
    return std::all_of(dofs_.begin(), dofs_.end(), [](real value) { return value == 0; });
  }

  [[nodiscard]] bool plasticStrainUnchanged() const {
    return std::all_of(pstrain_.begin(), pstrain_.end(), [](real value) { return value == 0; });
  }

  // pstrain_ holds the plastic strain (in the layout of QStressNodal), followed by eta
  [[nodiscard]] double
      plasticStrain(std::size_t sim, std::size_t node, std::size_t component) const {
    auto view = init::QStressNodal<Cfg>::view::create(pstrain_.data());
    return multisim::simtensor<Cfg>(view, static_cast<int>(sim))(node, component);
  }

  [[nodiscard]] double eta(std::size_t sim, std::size_t node) const {
    auto view =
        init::QEtaNodal<Cfg>::view::create(pstrain_.data() + tensor::QStressNodal<Cfg>::size());
    return multisim::simtensor<Cfg>(view, static_cast<int>(sim))(node);
  }

  private:
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs_{};
  alignas(Alignment)
      std::array<real,
                 tensor::QStressNodal<Cfg>::size() + tensor::QEtaNodal<Cfg>::size()> pstrain_{};
};

TEST_CASE_TEMPLATE("Plasticity computePlasticity corrects every cell with a yielding node" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // a fluid has a test of its own
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using Cell = ShearedPlasticityCell<Cfg>;
  constexpr auto NumNodes = Cell::NumNodes;
  Cell cell;

  SUBCASE("No node yields: the cell stays unchanged") {
    CHECK(cell.run([](std::size_t /*node*/) { return false; }) == 0);
    CHECK(cell.dofsUnchanged());
    CHECK(cell.plasticStrainUnchanged());
  }

  SUBCASE("Exactly one node yields, at every position in turn") {
    // The yield check reduces over all nodes in SIMD chunks; a single yielding node has to trigger
    // the correction wherever it is, from the first to the last real node.
    for (std::size_t yieldingNode = 0; yieldingNode < NumNodes; ++yieldingNode) {
      CAPTURE(yieldingNode);
      CHECK(cell.run([&](std::size_t node) { return node == yieldingNode; }) == 1);
      CHECK_FALSE(cell.dofsUnchanged());
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        for (std::size_t node = 0; node < NumNodes; ++node) {
          if (node == yieldingNode) {
            CHECK(cell.plasticStrain(sim, node, Cell::ComponentXY) / Cell::yieldingNodeStrainXY() ==
                  doctest::Approx(1.0));
            CHECK(cell.eta(sim, node) / Cell::yieldingNodeEta() == doctest::Approx(1.0));
          } else {
            CHECK(cell.plasticStrain(sim, node, Cell::ComponentXY) == 0);
            CHECK(cell.eta(sim, node) == 0);
          }
        }
      }
    }
  }

  SUBCASE("Every node yields") {
    CHECK(cell.run([](std::size_t /*node*/) { return true; }) == 1);
    CHECK_FALSE(cell.dofsUnchanged());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      for (std::size_t node = 0; node < NumNodes; ++node) {
        CAPTURE(node);
        CHECK(cell.eta(sim, node) / Cell::yieldingNodeEta() == doctest::Approx(1.0));
      }
    }
  }

  SUBCASE(
      "Without a relaxation time, the stress beyond the yield turns into plastic strain at once") {
    CHECK(cell.run([](std::size_t /*node*/) { return true; }, 0.0) == 1);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      for (std::size_t node = 0; node < NumNodes; ++node) {
        CAPTURE(node);
        CHECK(cell.plasticStrain(sim, node, Cell::ComponentXY) /
                  (Cell::ShearStress / (4 * Cell::Mu)) ==
              doctest::Approx(1.0));
        CHECK(cell.eta(sim, node) / Cell::yieldingNodeEta(0.0) == doctest::Approx(1.0));
      }
    }
  }
}

TEST_CASE_TEMPLATE("Plasticity computePlasticity leaves the cells of a fluid unchanged" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // a material without the stresses of a solid has nothing that yields
  if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  ShearedPlasticityCell<Cfg> cell;
  // the loading a solid yields under at every node
  CHECK(cell.run([](std::size_t /*node*/) { return true; }) == 0);
  CHECK(cell.dofsUnchanged());
  CHECK(cell.plasticStrainUnchanged());
}

// The plastic moment is computed in double precision in every configuration. Its kernel
// interpolates the plastic strain from the nodes of the plasticity to quadrature points: a constant
// stays one.
TEST_CASE_TEMPLATE("Plasticity interpolates the plastic strain in double precision" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  constexpr auto Variant = configIdOf<Cfg>();

  alignas(Alignment) Real<Cfg> nodal[tensor::QEtaNodal<Cfg>::size()]{};
  auto nodalView = init::QEtaNodal<Cfg>::view::create(nodal);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto nodes = multisim::simtensor<Cfg>(nodalView, static_cast<int>(sim));
    for (std::size_t node = 0; node < nodes.shape(0); ++node) {
      nodes(node) = static_cast<Real<Cfg>>(0.1 * static_cast<double>(sim + 1));
    }
  }

  alignas(Alignment) double projected[tensor::QEtaNodalProject<Cfg>::size()]{};
  runtime::kernel::plProject krnl;
  krnl.QEtaNodal = runtime::init::QEtaNodal::view(Variant, nodal);
  krnl.QEtaNodalProject = runtime::init::QEtaNodalProject::view(Variant, projected);
  krnl.execute(Variant);
  auto projectedView = init::QEtaNodalProject<Cfg>::view::create(projected);

  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    CAPTURE(sim);
    const auto nodes = multisim::simtensor<Cfg>(nodalView, static_cast<int>(sim));
    const auto points = multisim::simtensor<Cfg>(projectedView, static_cast<int>(sim));
    for (std::size_t point = 0; point < points.shape(0); ++point) {
      CAPTURE(point);
      CHECK(points(point) == doctest::Approx(static_cast<double>(nodes(0))).epsilon(1e-12));
    }
  }
}

TEST_CASE_TEMPLATE("The Drucker-Prager correction of a node" * doctest::test_suite("kernel"),
                   RealT,
                   float,
                   double) {
  using namespace seissol::model::plasticity;
  // a shear stress of 2 on a mean stress of -1: the deviator is the shear alone, and tau = 2
  const RealT stress[StressComponents] = {-1, -1, -1, 2, 0, 0};
  RealT stressUpdate[StressComponents]{};
  RealT pstrainUpdate[StressComponents]{};

  SUBCASE("A node inside the yield surface does not yield, and its relaxation changes nothing") {
    const auto node = yieldOfNode<RealT>(stress, 3, 0, 1);
    CHECK_FALSE(node.yields);
    CHECK(node.factor == 0);
    CHECK(node.deviator[3] == 2);
    CHECK(relaxNode<RealT>(node, 0.25, stressUpdate, pstrainUpdate) == 0);
    for (int i = 0; i < StressComponents; ++i) {
      CHECK(stressUpdate[i] == 0);
      CHECK(pstrainUpdate[i] == 0);
    }
  }

  SUBCASE("The friction raises the yield stress with the pressure") {
    // tau_c = c cos(phi) - m sin(phi) = 1.5 + 0.5 = 2 = tau: on the surface, not beyond it
    CHECK_FALSE(yieldOfNode<RealT>(stress, 1.5, 0.5, 1).yields);
    CHECK(yieldOfNode<RealT>(stress, 1.4, 0.5, 1).yields);
  }

  SUBCASE("An instant relaxation takes the stress onto the yield surface and turns the released "
          "stress into plastic strain") {
    // tau_c = 1, tau = 2: yield = tau_c / tau - 1 = -1/2
    const auto node = yieldOfNode<RealT>(stress, 1, 0, 1);
    CHECK(node.yields);
    CHECK(node.factor == doctest::Approx(-0.5));
    // 1 / (2 mu) for mu = 2
    const auto eta = relaxNode<RealT>(node, 0.25, stressUpdate, pstrainUpdate);
    RealT relaxed[StressComponents];
    for (int i = 0; i < StressComponents; ++i) {
      relaxed[i] = stress[i] + stressUpdate[i];
    }
    // the shear halves, the pressure stays
    CHECK(relaxed[3] == doctest::Approx(1));
    CHECK(relaxed[0] + relaxed[1] + relaxed[2] == doctest::Approx(-3));
    const auto after = yieldOfNode<RealT>(relaxed, 1, 0, 1);
    CHECK(after.deviator[3] == doctest::Approx(1));
    // the stress released, 1, over 2 mu
    CHECK(pstrainUpdate[3] == doctest::Approx(0.25));
    CHECK(eta == doctest::Approx(0.25));
  }

  SUBCASE("A relaxation over a part of the relaxation time moves the stress part of the way") {
    const auto node = yieldOfNode<RealT>(stress, 1, 0, 0.5);
    CHECK(node.factor == doctest::Approx(-0.25));
    relaxNode<RealT>(node, 0.25, stressUpdate, pstrainUpdate);
    CHECK(stress[3] + stressUpdate[3] == doctest::Approx(1.5));
  }
}

} // namespace seissol::unit_test
