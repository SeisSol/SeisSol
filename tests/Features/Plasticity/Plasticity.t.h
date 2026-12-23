// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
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
  const auto host = Plasticity::metrics(Executor::Host);
  const auto device = Plasticity::metrics(Executor::Device);

  SUBCASE("Every part of the correction takes FLOPs, of the hardware not fewer than nonzero ones") {
    for (const auto& estimate : {host.cell, host.check, host.yield, device.cell, device.yield}) {
      CHECK(estimate.nonzeroFlop > 0);
      CHECK(estimate.hardwareFlop >= estimate.nonzeroFlop);
    }
  }

  SUBCASE("The bound of the stress takes fewer FLOPs than the check of the nodes") {
    CHECK(host.cell.nonzeroFlop < host.check.nonzeroFlop);
  }

  SUBCASE("The device checks the nodes of every cell") {
    CHECK(device.cell.nonzeroFlop == host.check.nonzeroFlop);
    CHECK(device.check.nonzeroFlop == 0);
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
  kernels::PlasticityOutcome run(const YieldsT& yields, double relaxationTime = RelaxationTime) {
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
    std::array<double, model::PlasticityData<Cfg>::PointCount> muBar{};
    muBar.fill(material.getMuBar());
    const model::PlasticityData<Cfg> plasticityData(perSimulation, muBar, true);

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
    CHECK_FALSE(cell.run([](std::size_t /*node*/) { return false; }).yielded);
    CHECK(cell.dofsUnchanged());
    CHECK(cell.plasticStrainUnchanged());
  }

  SUBCASE("Exactly one node yields, at every position in turn") {
    // The yield check reduces over all nodes in SIMD chunks; a single yielding node has to trigger
    // the correction wherever it is, from the first to the last real node.
    for (std::size_t yieldingNode = 0; yieldingNode < NumNodes; ++yieldingNode) {
      CAPTURE(yieldingNode);
      CHECK(cell.run([&](std::size_t node) { return node == yieldingNode; }).yielded);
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
    CHECK(cell.run([](std::size_t /*node*/) { return true; }).yielded);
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
    CHECK(cell.run([](std::size_t /*node*/) { return true; }, 0.0).yielded);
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
  CHECK_FALSE(cell.run([](std::size_t /*node*/) { return true; }).yielded);
  CHECK(cell.dofsUnchanged());
  CHECK(cell.plasticStrainUnchanged());
}

// ---------------------------------------------------------------------------
// The yield margin: which cells need no check of their nodes
// ---------------------------------------------------------------------------

// A cell under the initial loading and with the strength given per node, for any stress of the
// waves.
template <typename Cfg>
class LoadedPlasticityCell {
  public:
  using Plasticity = seissol::kernels::Plasticity<Cfg>;
  using real = Real<Cfg>;

  static constexpr std::size_t NumNodes = model::PlasticityData<Cfg>::PointCount;

  // a loading in the direction `direction` (a deviator of any norm) up to the part `load` of the
  // strength, under the pressure `pressure`
  static model::Plasticity parameters(const std::array<double, 6>& direction,
                                      double load,
                                      double pressure,
                                      double cohesion,
                                      double friction) {
    const double angle = std::atan(friction);
    const double strength = cohesion * std::cos(angle) + pressure * std::sin(angle);
    const double scale = load * strength / norm(direction);
    model::Plasticity parameters{};
    parameters.bulkFriction = friction;
    parameters.plastCo = cohesion;
    parameters.sXX = scale * direction[0] - pressure;
    parameters.sYY = scale * direction[1] - pressure;
    parameters.sZZ = scale * direction[2] - pressure;
    parameters.sXY = scale * direction[3];
    parameters.sYZ = scale * direction[4];
    parameters.sXZ = scale * direction[5];
    return parameters;
  }

  // sqrt(0.5 s_ij s_ij)
  static double norm(const std::array<double, 6>& s) {
    return std::sqrt(0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + s[3] * s[3] + s[4] * s[4] +
                     s[5] * s[5]);
  }

  explicit LoadedPlasticityCell(const std::vector<model::Plasticity>& parameters)
      : data_(pointers(parameters), muBar(), true) {}

  // a cell that checks its nodes under any stress
  [[nodiscard]] LoadedPlasticityCell alwaysChecked() const {
    auto cell = *this;
    std::fill(std::begin(cell.data_.yieldMargin),
              std::end(cell.data_.yieldMargin),
              -std::numeric_limits<real>::infinity());
    return cell;
  }

  // the bound of the stress of the dofs over the yield margin, the largest one of the simulations
  [[nodiscard]] double boundOverMargin() const {
    alignas(Alignment) real stressBound[tensor::stressBound<Cfg>::size()]{};
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    kernel::plBoundStress<Cfg> kernel;
    kernel.bindGlobals(global);
    kernel.QStress = dofs.data();
    kernel.stressBound = stressBound;
    kernel.execute();
    double largest = 0;
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      REQUIRE(data_.yieldMargin[sim] > 0);
      largest = std::max(largest, static_cast<double>(stressBound[sim]) / data_.yieldMargin[sim]);
    }
    return largest;
  }

  kernels::PlasticityOutcome run() {
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    return Plasticity::computePlasticity(
        static_cast<real>(0.5), &global, &data_, dofs.data(), pstrain.data());
  }

  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs{};
  alignas(Alignment)
      std::array<real,
                 tensor::QStressNodal<Cfg>::size() + tensor::QEtaNodal<Cfg>::size()> pstrain{};

  private:
  static std::array<const model::Plasticity*, Cfg::NumSimulations>
      pointers(const std::vector<model::Plasticity>& parameters) {
    std::array<const model::Plasticity*, Cfg::NumSimulations> perSimulation{};
    perSimulation.fill(parameters.data());
    return perSimulation;
  }

  static std::array<double, NumNodes> muBar() {
    std::array<double, NumNodes> muBar{};
    muBar.fill(3.0e10);
    return muBar;
  }

  model::PlasticityData<Cfg> data_;
};

TEST_CASE_TEMPLATE("Plasticity skips the check of the nodes only where none of them yields" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using real = Real<Cfg>;
  using Cell = LoadedPlasticityCell<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator(20261222);
  const auto uniform = [&](double from, double to) {
    return std::uniform_real_distribution<double>(from, to)(generator);
  };

  std::size_t yielded = 0;
  std::size_t checkedInVain = 0;
  for (int sample = 0; sample < 20; ++sample) {
    // a loading and a strength that vary from node to node
    std::vector<model::Plasticity> parameters;
    parameters.reserve(Cell::NumNodes);
    for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
      std::array<double, 6> direction{uniform(-1, 1), uniform(-1, 1), 0};
      direction[2] = -direction[0] - direction[1];
      for (std::size_t i = 3; i < direction.size(); ++i) {
        direction[i] = uniform(-1, 1);
      }
      parameters.push_back(Cell::parameters(
          direction, uniform(0, 0.9), uniform(1e6, 6e7), uniform(1e6, 5e6), uniform(0.1, 1)));
    }
    Cell cell(parameters);
    for (auto& value : cell.dofs) {
      value = static_cast<real>(uniform(-1, 1));
    }
    const auto unscaled = cell.dofs;
    const double scale = 1 / cell.boundOverMargin();

    // stresses around the yield margin of the cell, and far beyond it
    for (const double load : {0.1, 0.9, 0.999, 1.001, 1.1, 2.0, 10.0, 100.0}) {
      CAPTURE(sample);
      CAPTURE(load);
      auto guarded = cell;
      for (std::size_t i = 0; i < guarded.dofs.size(); ++i) {
        guarded.dofs[i] = static_cast<real>(unscaled[i] * scale * load);
      }
      auto reference = guarded.alwaysChecked();

      const auto outcome = guarded.run();
      const auto expected = reference.run();
      CHECK(outcome.checked == (load > 1));
      CHECK(expected.checked);
      CHECK(outcome.yielded == expected.yielded);
      CHECK(guarded.dofs == reference.dofs);
      CHECK(guarded.pstrain == reference.pstrain);
      yielded += outcome.yielded ? 1 : 0;
      checkedInVain += outcome.checked && !outcome.yielded ? 1 : 0;
    }
  }
  // the stresses take both ways past the margin
  CHECK(yielded > 0);
  CHECK(checkedInVain > 0);
}

TEST_CASE_TEMPLATE("Plasticity: the nodes of a cell yield right beyond its yield margin under the "
                   "worst stress" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using real = Real<Cfg>;
  using Cell = LoadedPlasticityCell<Cfg>;

  // the same loading and strength at every node
  constexpr double Load = 0.6;
  constexpr double Pressure = 2.0e7;
  constexpr double Cohesion = 3.0e6;
  constexpr double Friction = 0.75;
  const std::array<double, 6> direction{1, -0.25, -0.75, 0.5, -0.5, 1};
  const Cell cell(std::vector<model::Plasticity>(
      Cell::NumNodes, Cell::parameters(direction, Load, Pressure, Cohesion, Friction)));

  // The stress that reaches the yield surface with the smallest norm: its deviator adds to the one
  // of the loading, and its mean takes some of the pressure away, m = 2/3 sin(phi) |s - m|.
  const double sine = std::sin(std::atan(Friction));
  const double strength = Cohesion * std::cos(std::atan(Friction)) + Pressure * sine;
  const double deviator = (1 - Load) * strength / (1 + 2.0 / 3.0 * sine * sine);
  std::array<double, 6> worst{};
  for (std::size_t i = 0; i < worst.size(); ++i) {
    worst[i] = deviator * (direction[i] / Cell::norm(direction) + (i < 3 ? 2.0 / 3.0 * sine : 0));
  }

  for (const double load : {0.99, 1.01}) {
    CAPTURE(load);
    // the dofs of this stress everywhere in the cell
    alignas(Alignment) std::array<real, tensor::QStressNodal<Cfg>::size()> nodal{};
    auto nodalView = init::QStressNodal<Cfg>::view::create(nodal.data());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      auto ofSimulation = multisim::simtensor<Cfg>(nodalView, static_cast<int>(sim));
      for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
        for (std::size_t i = 0; i < worst.size(); ++i) {
          ofSimulation(node, i) = static_cast<real>(load * worst[i]);
        }
      }
    }
    auto guarded = cell;
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    kernel::plConvertToModal<Cfg> toModal;
    toModal.bindGlobals(global);
    toModal.QStressNodal = nodal.data();
    toModal.QStress = guarded.dofs.data();
    toModal.execute();
    auto reference = guarded.alwaysChecked();

    CHECK(guarded.boundOverMargin() == doctest::Approx(load).epsilon(0.005));
    CHECK(reference.run().yielded == (load > 1));
    const auto outcome = guarded.run();
    CHECK(outcome.checked == (load > 1));
    CHECK(outcome.yielded == (load > 1));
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
