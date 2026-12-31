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
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Features/Plasticity/Physics/Backbone.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/Hysteresis.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/anisotropic/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <optional>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/Plasticity/Solver/PlasticityRecorder.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Solver/Storage.h"

#include <Device/device.h>
#include <cstdint>
#endif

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

  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    // a fluid has no plastic correction
    for (const auto& estimate :
         {host.cell, host.check, host.yield, device.cell, device.check, device.yield}) {
      CHECK(estimate.hardwareFlop == 0);
      CHECK(estimate.nonzeroFlop == 0);
    }
    return;
  }

  SUBCASE("Every part of the correction takes FLOPs, of the hardware not fewer than nonzero ones") {
    for (const auto& estimate : {host.cell, host.check, host.yield, device.cell, device.yield}) {
      CHECK(estimate.nonzeroFlop > 0);
      CHECK(estimate.hardwareFlop >= estimate.nonzeroFlop);
    }
  }

  SUBCASE("The bound of the stress takes fewer FLOPs than the check of the nodes") {
    CHECK(host.cell.nonzeroFlop < host.check.nonzeroFlop);
  }

  SUBCASE("The device takes the same way as the host, or checks the nodes of every cell") {
    if constexpr (std::is_void_v<kernel::gpu_plConvertToNodal<Cfg>>) {
      CHECK(device.cell.nonzeroFlop == host.cell.nonzeroFlop);
      CHECK(device.check.nonzeroFlop == host.check.nonzeroFlop);
    } else {
      CHECK(device.cell.nonzeroFlop == host.check.nonzeroFlop);
      CHECK(device.check.nonzeroFlop == 0);
    }
    CHECK(device.yield.nonzeroFlop == host.yield.nonzeroFlop);
  }

  SUBCASE("The elements of a cell with hysteresis add to the check of the nodes and the yield") {
    const auto soil = Plasticity::metrics(Executor::Host, true);
    // (what comes before the check asks each node whether it has yielded before)
    CHECK(soil.cell.nonzeroFlop ==
          host.cell.nonzeroFlop + 2 * Cfg::NumSimulations * tensor::v<Cfg>::Shape[0]);
    CHECK(soil.check.nonzeroFlop > host.check.nonzeroFlop);
    CHECK(soil.yield.nonzeroFlop > host.yield.nonzeroFlop);
    if (Plasticity::supportsHysteresis(Executor::Device)) {
      const auto onDevice = Plasticity::metrics(Executor::Device, true);
      CHECK(onDevice.cell.nonzeroFlop == soil.cell.nonzeroFlop);
      CHECK(onDevice.check.nonzeroFlop == soil.check.nonzeroFlop);
      CHECK(onDevice.yield.nonzeroFlop == soil.yield.nonzeroFlop);
    }
  }

  SUBCASE("The parts of the one kernel make up all that it does") {
    if constexpr (!std::is_void_v<kernel::plasticity<Cfg>>) {
      const auto parts = host.cell + host.check + host.yield;
      const auto kernel = PerformanceEstimate::fromKernel<kernel::plasticity<Cfg>>();
      CHECK(parts.hardwareFlop == kernel.hardwareFlop);
      CHECK(parts.nonzeroFlop == kernel.nonzeroFlop);
    }
    if constexpr (!std::is_void_v<kernel::plasticityHysteresis<Cfg>>) {
      const auto soil = Plasticity::metrics(Executor::Host, true);
      const auto parts = soil.cell + soil.check + soil.yield;
      const auto kernel = PerformanceEstimate::fromKernel<kernel::plasticityHysteresis<Cfg>>();
      CHECK(parts.hardwareFlop == kernel.hardwareFlop);
      CHECK(parts.nonzeroFlop == kernel.nonzeroFlop);
    }
    if constexpr (KernelHardwareFlopSource == HardwareFlopSource::DeviceKernels &&
                  !std::is_void_v<kernel::gpu_plasticity<Cfg>>) {
      const auto parts = device.cell + device.check + device.yield;
      const auto kernel = PerformanceEstimate::fromKernel<kernel::gpu_plasticity<Cfg>>();
      CHECK(parts.hardwareFlop == kernel.hardwareFlop);
      CHECK(parts.kernelBytes == kernel.kernelBytes);
      CHECK(device.cell.hardwareFlop < device.check.hardwareFlop);
    }
  }
}

// ---------------------------------------------------------------------------
// computePlasticity: which cells get the plastic correction
// ---------------------------------------------------------------------------

// a solid of the material of `Cfg` that answers alike in every direction
template <typename Cfg>
model::MaterialOf<Cfg> isotropicSolid(double mu, double lambda) {
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    model::ElasticMaterial elastic;
    elastic.mu = mu;
    elastic.lambda = lambda;
    return model::MaterialOf<Cfg>(elastic);
  } else {
    model::MaterialOf<Cfg> material;
    material.setLameParameters(mu, lambda);
    return material;
  }
}

// the stress with which the material answers a strain, both as xx, yy, zz, xy, yz, xz
template <typename MaterialT>
std::array<double, model::plasticity::StressComponents>
    stressOf(const MaterialT& material,
             const double (&strain)[model::plasticity::StressComponents]) {
  constexpr std::array<std::array<std::size_t, 2>, model::plasticity::StressComponents> Pairs{
      {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
  std::array<double, 81> stiffness{};
  material.getFullStiffnessTensor(stiffness);
  std::array<double, model::plasticity::StressComponents> stress{};
  for (std::size_t p = 0; p < Pairs.size(); ++p) {
    for (std::size_t q = 0; q < Pairs.size(); ++q) {
      const auto entry = Pairs[p][0] + 3 * (Pairs[p][1] + 3 * (Pairs[q][0] + 3 * Pairs[q][1]));
      stress[p] += (q < 3 ? 1 : 2) * stiffness[entry] * strain[q];
    }
  }
  return stress;
}

// a solid of the material of `Cfg` with random constants, which vary with the direction where the
// material is an anisotropic one; the mechanisms of an attenuating one have the same frequencies in
// all of them, as in a run
template <typename Cfg>
model::MaterialOf<Cfg> randomSolid(std::mt19937& generator) {
  std::uniform_real_distribution<double> modulus(2e10, 4e10);
  const double mu = modulus(generator);
  const double lambda = modulus(generator);
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    auto material = isotropicSolid<Cfg>(mu, lambda);
    // (a stiffness plus A A^T stays positive definite)
    std::uniform_real_distribution<double> entry(-1e5, 1e5);
    std::array<std::array<double, 6>, 6> a{};
    for (auto& row : a) {
      for (auto& value : row) {
        value = entry(generator);
      }
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
      for (std::size_t j = i; j < a.size(); ++j) {
        const auto name = "c" + std::to_string(i + 1) + std::to_string(j + 1);
        auto& constant = material.*model::AnisotropicMaterial::ParameterMap.at(name);
        for (std::size_t k = 0; k < a.size(); ++k) {
          constant += a[i][k] * a[j][k];
        }
      }
    }
    return material;
  } else if constexpr (model::PlasticityData<Cfg>::Mechanisms > 0) {
    auto material = isotropicSolid<Cfg>(mu, lambda);
    double frequency = 0.3;
    for (std::size_t mechanism = 0; mechanism < model::PlasticityData<Cfg>::Mechanisms;
         ++mechanism) {
      material.omega[mechanism] = frequency;
      frequency *= 10;
    }
    return material;
  } else {
    return isotropicSolid<Cfg>(mu, lambda);
  }
}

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

    const auto material = isotropicSolid<Cfg>(Mu, Mu);
    std::array<const model::MaterialOf<Cfg>*, NumNodes> materials{};
    materials.fill(&material);
    const model::PlasticityData<Cfg> plasticityData(
        perSimulation, materials, true, initializer::parameters::AttenuationStrain::Total);

    dofs_.fill(0);
    memory_.fill(0);
    pstrain_.fill(0);
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    return Plasticity::computePlasticity(
        static_cast<real>(Plasticity::computeRelaxTime(relaxationTime, TimeStep)),
        &global,
        &plasticityData,
        dofs_.data(),
        memory_.data(),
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
  alignas(Alignment) std::array<real, zeroGuard(kernels::size<tensor::Qane<Cfg>>())> memory_{};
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

// the larger one of `largest` and `difference`; a NaN counts as infinite
inline double raised(double largest, double difference) {
  return std::max(largest,
                  std::isnan(difference) ? std::numeric_limits<double>::infinity() : difference);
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

  using AttenuationStrain = initializer::parameters::AttenuationStrain;

  static constexpr std::size_t NumNodes = model::PlasticityData<Cfg>::PointCount;
  static constexpr std::size_t NumModes = tensor::v<Cfg>::Shape[1];
  static constexpr auto Components = static_cast<std::size_t>(model::plasticity::StressComponents);

  // the pressure in the pores of a porous solid, among the unknowns
  static constexpr auto Groups = model::MaterialOf<Cfg>::PrimaryGroups;
  static constexpr bool Porous = model::roleExtent(Groups, model::FaceRole::ExtraTraction) > 0;
  static constexpr std::size_t Pressure = model::roleOffset(Groups, model::FaceRole::ExtraTraction);

  // the mechanisms of an attenuating solid, and the memory variables which the solver keeps apart
  // from the other unknowns, if it does
  static constexpr std::size_t Mechanisms = model::PlasticityData<Cfg>::Mechanisms;
  static constexpr std::size_t MemorySize = kernels::size<tensor::Qane<Cfg>>();

  // a step that relaxes about a half of the stress beyond the yield
  static constexpr double RelaxationTime = 1.0;
  static constexpr double TimeStep = 0.7;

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
      : LoadedPlasticityCell(
            parameters,
            std::vector<model::MaterialOf<Cfg>>(NumNodes, isotropicSolid<Cfg>(3.0e10, 3.0e10))) {}

  LoadedPlasticityCell(const std::vector<model::Plasticity>& parameters,
                       const std::vector<model::MaterialOf<Cfg>>& materials,
                       AttenuationStrain attenuationStrain = AttenuationStrain::Elastic)
      : materials(materials),
        data_(pointers(parameters), pointersToMaterials(materials), true, attenuationStrain) {}

  // a cell under a random stress of the waves, with a loading, a strength and a tension cutoff that
  // vary from node to node, some nodes without a cutoff, and so does the material where it may vary
  // inside the cells of the configuration
  static LoadedPlasticityCell
      random(std::mt19937& generator,
             AttenuationStrain attenuationStrain = AttenuationStrain::Elastic) {
    const auto uniform = [&](double from, double to) {
      return std::uniform_real_distribution<double>(from, to)(generator);
    };
    std::vector<model::Plasticity> parametersOfNodes;
    parametersOfNodes.reserve(NumNodes);
    for (std::size_t node = 0; node < NumNodes; ++node) {
      std::array<double, 6> direction{uniform(-1, 1), uniform(-1, 1), 0};
      direction[2] = -direction[0] - direction[1];
      for (std::size_t i = 3; i < direction.size(); ++i) {
        direction[i] = uniform(-1, 1);
      }
      const double load = uniform(0, 0.9);
      const double pressure = uniform(1e6, 6e7);
      const double cohesion = uniform(1e6, 5e6);
      parametersOfNodes.push_back(parameters(direction, load, pressure, cohesion, uniform(0.1, 1)));
      if (node % 3 != 0) {
        parametersOfNodes.back().tensionCutoff = uniform(0, 5e6);
      }
    }
    std::vector<model::MaterialOf<Cfg>> materialsOfNodes;
    materialsOfNodes.reserve(NumNodes);
    for (std::size_t node = 0; node < NumNodes; ++node) {
      if (!NodalMaterial<Cfg> && node > 0) {
        materialsOfNodes.push_back(materialsOfNodes.front());
      } else {
        materialsOfNodes.push_back(randomSolid<Cfg>(generator));
      }
    }
    LoadedPlasticityCell cell(parametersOfNodes, materialsOfNodes, attenuationStrain);
    // (what pads the columns, which the view covers as well, stays zero, as in a simulation)
    init::Q<Cfg>::view::create(cell.dofs.data()).forall([&](const auto* entry, auto& value) {
      if (entry[0] < tensor::Q<Cfg>::Shape[0]) {
        value = static_cast<real>(uniform(-1, 1));
      }
    });
    // (these are strains times the frequency of their mechanism)
    cell.forEachMemoryVariable([&](const auto&... index) {
      cell.memoryVariable(index...) =
          static_cast<real>(uniform(-1, 1) * cell.largestCompliance() * cell.frequency(index...));
    });
    return cell;
  }

  // a memory variable: the solver either keeps them apart, or behind the other unknowns
  [[nodiscard]] real&
      memoryVariable(int sim, std::size_t mode, std::size_t component, std::size_t mechanism) {
    if constexpr (MemorySize > 0) {
      auto view = init::Qane<Cfg>::view::create(memory.data());
      return multisim::simtensor<Cfg>(view, sim)(mode, component, mechanism);
    } else {
      auto view = init::Q<Cfg>::view::create(dofs.data());
      return multisim::simtensor<Cfg>(view, sim)(
          mode, model::totalExtent(Groups) + Components * mechanism + component);
    }
  }

  // the frequency of the mechanism of this memory variable
  [[nodiscard]] double frequency(int /*sim*/,
                                 std::size_t /*mode*/,
                                 std::size_t /*component*/,
                                 [[maybe_unused]] std::size_t mechanism) const {
    if constexpr (Mechanisms > 0) {
      return materials.front().omega[mechanism];
    } else {
      return 1;
    }
  }

  // calls `function(sim, mode, component, mechanism)` for all memory variables
  template <typename FunctionT>
  static void forEachMemoryVariable(const FunctionT& function) {
    if constexpr (Mechanisms > 0) {
      for (int sim = 0; sim < static_cast<int>(Cfg::NumSimulations); ++sim) {
        for (std::size_t mechanism = 0; mechanism < Mechanisms; ++mechanism) {
          for (std::size_t component = 0; component < Components; ++component) {
            for (std::size_t mode = 0; mode < NumModes; ++mode) {
              function(sim, mode, component, mechanism);
            }
          }
        }
      }
    }
  }

  // gives the cell the elements `backbone`, with the reference stresses `referenceStress` at the
  // nodes, those of one of the fused simulations after those of the other
  void addHysteresis(const model::plasticity::Backbone& backbone,
                     const std::vector<double>& referenceStress) {
    REQUIRE(referenceStress.size() == NumNodes * Cfg::NumSimulations);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      hysteresis.emplace();
      model::initHysteresis<Cfg>(
          backbone, referenceStress.data(), hysteresis->elements, hysteresis->stresses, data_);
    }
  }

  // how many elements a cell with hysteresis has
  static constexpr std::size_t hysteresisElements() {
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      return model::hysteresisElements<Cfg>();
    } else {
      return 2;
    }
  }

  // what an element of a cell with hysteresis bears at a node
  [[nodiscard]] real
      elementStress(int sim, std::size_t node, std::size_t component, std::size_t element) const {
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      if (hysteresis.has_value()) {
        const auto view = init::elementStress<Cfg>::view::create(hysteresis->stresses);
        return multisim::simtensor<Cfg>(view, sim)(node, component, element);
      }
    }
    return 0;
  }

  // the cell with its stress scaled such that the bound of it is `load` times the yield margin
  [[nodiscard]] LoadedPlasticityCell scaledTo(double load) const {
    auto cell = *this;
    const double scale = 1 / boundOverMargin();
    for (auto& value : cell.dofs) {
      value = static_cast<real>(value * scale * load);
    }
    for (auto& value : cell.memory) {
      value = static_cast<real>(value * scale * load);
    }
    return cell;
  }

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
    alignas(Alignment) auto effective = dofs;
    if constexpr (Porous) {
      // (the pressure in the pores takes a part of the pressure off the solid)
      auto view = init::Q<Cfg>::view::create(effective.data());
      for (int sim = 0; sim < static_cast<int>(Cfg::NumSimulations); ++sim) {
        auto ofSimulation = multisim::simtensor<Cfg>(view, sim);
        for (std::size_t mode = 0; mode < NumModes; ++mode) {
          for (std::size_t i = 0; i < 3; ++i) {
            ofSimulation(mode, i) += ofSimulation(mode, Pressure);
          }
        }
      }
    }
    const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
    kernel::plBoundStress<Cfg> kernel;
    kernel.bindGlobals(global);
    kernel.QStress = effective.data();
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
    kernels::CellHysteresis<Cfg> ofCell;
    if (hysteresis.has_value()) {
      ofCell = {.elements = &hysteresis->elements, .stresses = hysteresis->stresses};
    }
    return Plasticity::computePlasticity(
        static_cast<real>(Plasticity::computeRelaxTime(RelaxationTime, TimeStep)),
        &global,
        &data_,
        dofs.data(),
        memory.data(),
        pstrain.data(),
        ofCell);
  }

  [[nodiscard]] const model::PlasticityData<Cfg>& data() const { return data_; }

  // the largest entry of what gives the strain of a stress
  [[nodiscard]] double largestCompliance() const {
    double largest = 0;
    for (const auto value : data_.compliance) {
      largest = std::max(largest, std::abs(static_cast<double>(value)));
    }
    return largest;
  }

  // the material at every node
  std::vector<model::MaterialOf<Cfg>> materials;
  alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> dofs{};
  alignas(Alignment) std::array<real, zeroGuard(MemorySize)> memory{};
  alignas(Alignment)
      std::array<real,
                 tensor::QStressNodal<Cfg>::size() + tensor::QEtaNodal<Cfg>::size()> pstrain{};

  // the elements of a cell with hysteresis, and what they bear
  struct Hysteresis {
    model::HysteresisData<Cfg> elements;
    alignas(Alignment) model::ElementStresses<Cfg> stresses{};
  };
  std::optional<Hysteresis> hysteresis;

  private:
  static std::array<const model::Plasticity*, Cfg::NumSimulations>
      pointers(const std::vector<model::Plasticity>& parameters) {
    std::array<const model::Plasticity*, Cfg::NumSimulations> perSimulation{};
    perSimulation.fill(parameters.data());
    return perSimulation;
  }

  static std::array<const model::MaterialOf<Cfg>*, NumNodes>
      pointersToMaterials(const std::vector<model::MaterialOf<Cfg>>& materials) {
    std::array<const model::MaterialOf<Cfg>*, NumNodes> perNode{};
    for (std::size_t node = 0; node < NumNodes; ++node) {
      perNode[node] = &materials.at(node);
    }
    return perNode;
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
  using Cell = LoadedPlasticityCell<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator(20261222);

  std::size_t yielded = 0;
  std::size_t checkedInVain = 0;
  for (int sample = 0; sample < 20; ++sample) {
    const auto cell = Cell::random(generator);

    // stresses around the yield margin of the cell, and far beyond it
    for (const double load : {0.1, 0.9, 0.999, 1.001, 1.1, 2.0, 10.0, 100.0}) {
      CAPTURE(sample);
      CAPTURE(load);
      auto guarded = cell.scaledTo(load);
      auto reference = guarded.alwaysChecked();

      const auto outcome = guarded.run();
      const auto expected = reference.run();
      CHECK(outcome.checked == (load > 1));
      CHECK(expected.checked);
      CHECK(outcome.yielded == expected.yielded);
      CHECK(guarded.dofs == reference.dofs);
      CHECK(guarded.memory == reference.memory);
      CHECK(guarded.pstrain == reference.pstrain);
      yielded += outcome.yielded ? 1 : 0;
      checkedInVain += outcome.checked && !outcome.yielded ? 1 : 0;
    }
  }
  // the stresses take both ways past the margin
  CHECK(yielded > 0);
  CHECK(checkedInVain > 0);
}

// What the elements of a soil do at a node in a step, as model::plasticity::Backbone describes
// them.
struct ElementsAtNode {
  using Stress = std::array<double, model::plasticity::StressComponents>;

  // what each of them bears, and what they release together
  std::vector<Stress> stresses;
  Stress released{};
  bool yield{false};

  // The elements `backbone` with the reference stress `reference`, where the deviator of the stress
  // is `deviator` now: each takes its share of what it has changed by, and goes back to its
  // strength where it exceeds that.
  void take(const model::plasticity::Backbone& backbone,
            double reference,
            const double (&deviator)[model::plasticity::StressComponents]) {
    Stress gained{};
    for (std::size_t i = 0; i < gained.size(); ++i) {
      gained[i] = deviator[i];
      for (const auto& stress : stresses) {
        gained[i] -= stress[i];
      }
    }
    for (std::size_t n = 0; n < stresses.size(); ++n) {
      auto& s = stresses[n];
      for (std::size_t i = 0; i < s.size(); ++i) {
        s[i] += backbone.shares[n] * gained[i];
      }
      const double tau = std::sqrt(0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + s[3] * s[3] +
                                   s[4] * s[4] + s[5] * s[5]);
      const double strength = backbone.strengths[n] * reference;
      if (tau > strength) {
        yield = true;
        for (std::size_t i = 0; i < s.size(); ++i) {
          released[i] += s[i] * (strength / tau - 1);
          s[i] *= strength / tau;
        }
      }
    }
  }
};

TEST_CASE_TEMPLATE("Plasticity corrects the nodes of a cell as the functions of a node do" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using real = Real<Cfg>;
  using Cell = LoadedPlasticityCell<Cfg>;
  constexpr auto Components = Cell::Components;
  constexpr std::size_t NumNodes = tensor::v<Cfg>::Shape[0];
  constexpr std::size_t NumModes = Cell::NumModes;
  // (without memory variables, which may follow them)
  constexpr std::size_t NumQuantities = model::totalExtent(Cell::Groups);
  const auto toNodes = init::v<Cfg>::view::create(init::v<Cfg>::Values);
  const auto toModes = init::vInv<Cfg>::view::create(init::vInv<Cfg>::Values);
  const double relaxation =
      Cell::Plasticity::computeRelaxTime(Cell::RelaxationTime, Cell::TimeStep);

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator(20261229);
  std::uniform_real_distribution<double> uniform(-1, 1);
  std::size_t yieldingNodes = 0;
  std::size_t openingNodes = 0;
  std::size_t otherNodes = 0;
  // the nodes at which some elements of a soil yield, and those where the soil yields besides
  std::size_t nodesWithYieldingElements = 0;
  std::size_t nodesWithBoth = 0;
  for (int sample = 0; sample < 10; ++sample) {
    // whether the mechanisms of an attenuating solid leave the plastic strain out
    const bool elastic = sample % 2 == 0;
    // whether the cell has hysteresis
    const bool soil = sample >= 6;
    const auto random = Cell::random(
        generator, elastic ? Cell::AttenuationStrain::Elastic : Cell::AttenuationStrain::Total);
    // (the largest one takes the pressure off many of the nodes)
    for (const double load : {1.1, 4.0, 40.0, 1e4}) {
      CAPTURE(sample);
      CAPTURE(load);
      auto before = random.scaledTo(load);
      model::plasticity::Backbone backbone;
      std::vector<double> referenceStress(NumNodes * Cfg::NumSimulations);
      if (soil) {
        // at some nodes, and with strengths below and above that of the solid
        for (std::size_t point = 0; point < referenceStress.size(); ++point) {
          referenceStress[point] = point % 4 == 1 ? std::numeric_limits<double>::infinity()
                                                  : 1e7 * std::exp(3 * uniform(generator));
        }
        const auto elements = before.hysteresisElements();
        backbone = model::plasticity::Backbone::sample(elements, sample < 8 ? 1.0 : 0.8);
        before.addHysteresis(backbone, referenceStress);
      }

      // the stresses that the correction rounds
      double largest = 0;
      for (const auto value : before.data().initialLoading) {
        largest = std::max(largest, std::abs(static_cast<double>(value)));
      }
      for (const auto value : before.dofs) {
        largest = std::max(largest, std::abs(static_cast<double>(value)));
      }
      const double stressTolerance = 1e2 * std::numeric_limits<real>::epsilon() * largest;
      const double strainTolerance = stressTolerance * before.largestCompliance();

      // the plastic strain of earlier steps
      init::QStressNodal<Cfg>::view::create(before.pstrain.data())
          .forall([&](const auto* /*entry*/, auto& value) {
            value = static_cast<real>(uniform(generator) * largest * before.largestCompliance());
          });

      auto after = before;
      const auto outcome = after.run();
      CHECK(outcome.checked);

      // the same step node by node
      auto loading = init::initialLoading<Cfg>::view::create(before.data().initialLoading);
      auto cohesion =
          init::meanStress<Cfg>::view::create(before.data().cohesionTimesCosAngularFriction);
      auto friction = init::meanStress<Cfg>::view::create(before.data().sinAngularFriction);
      auto tension = init::meanStress<Cfg>::view::create(before.data().tensionCutoff);
      auto dofsBefore = init::Q<Cfg>::view::create(before.dofs.data());
      auto dofsAfter = init::Q<Cfg>::view::create(after.dofs.data());
      auto strainBefore = init::QStressNodal<Cfg>::view::create(before.pstrain.data());
      auto strainAfter = init::QStressNodal<Cfg>::view::create(after.pstrain.data());
      auto etaAfter = init::QEtaNodal<Cfg>::view::create(after.pstrain.data() +
                                                         tensor::QStressNodal<Cfg>::size());
      bool yields = false;
      double stressError = 0;
      double strainError = 0;
      double otherError = 0;
      double stiffnessError = 0;
      // what the elements of a soil bear in the end, and how far off the cell is
      double elementError = 0;
      std::vector<ElementsAtNode> elementsOfNodes;
      // the growth of the plastic strain in the modes
      std::vector<std::vector<std::array<double, Components>>> growthOfModes;
      for (int sim = 0; sim < static_cast<int>(Cfg::NumSimulations); ++sim) {
        const auto of = [&](auto& view) { return multisim::simtensor<Cfg>(view, sim); };
        std::vector<std::array<double, Components>> released(NumNodes);
        growthOfModes.emplace_back(NumModes);
        for (std::size_t node = 0; node < NumNodes; ++node) {
          double stress[Components];
          for (std::size_t i = 0; i < Components; ++i) {
            stress[i] = of(loading)(node, i);
            for (std::size_t mode = 0; mode < NumModes; ++mode) {
              stress[i] += toNodes(node, mode) * of(dofsBefore)(mode, i);
              if constexpr (Cell::Porous) {
                // (what the solid carries is the stress without the pressure in the pores)
                stress[i] += i < 3 ? toNodes(node, mode) * of(dofsBefore)(mode, Cell::Pressure) : 0;
              }
            }
          }
          // the elements of a soil bear the deviator, and the criterion holds for what they bear
          ElementsAtNode elements;
          if (soil) {
            elements.stresses.resize(backbone.shares.size());
            for (std::size_t n = 0; n < elements.stresses.size(); ++n) {
              for (std::size_t i = 0; i < Components; ++i) {
                elements.stresses[n][i] = before.elementStress(sim, node, i, n);
              }
            }
            elements.take(backbone,
                          referenceStress[node + NumNodes * sim],
                          model::plasticity::SplitStress<double>::of(stress).deviator);
            for (std::size_t i = 0; i < Components; ++i) {
              stress[i] += elements.released[i];
            }
          }
          const auto yield = model::plasticity::yieldOfNode<double>(
              stress, of(cohesion)(node), of(friction)(node), of(tension)(node), relaxation);
          const auto strainOf = before.data().strainAt(sim + Cfg::NumSimulations * node);
          double stressUpdate[Components];
          double strainUpdate[Components];
          auto growth =
              model::plasticity::relaxNode<double>(yield, strainOf, stressUpdate, strainUpdate);
          if (elements.yield) {
            // what they release turns into plastic strain as well
            double released[Components];
            std::copy(elements.released.begin(), elements.released.end(), released);
            std::array<double, Components> grown{};
            for (std::size_t i = 0; i < Components; ++i) {
              stressUpdate[i] += released[i];
              strainUpdate[i] -= strainOf(released, 0.0, static_cast<int>(i));
              grown[i] = strainUpdate[i];
            }
            growth = Cell::norm(grown);
          }
          for (auto& ofElement : elements.stresses) {
            for (auto& value : ofElement) {
              value *= 1 + yield.factor;
            }
          }
          nodesWithYieldingElements += elements.yield ? 1 : 0;
          nodesWithBoth += elements.yield && yield.yields ? 1 : 0;
          // (the stiffness turns the plastic strain into the stress that the node released)
          const auto lost = stressOf(before.materials[node], strainUpdate);
          for (std::size_t i = 0; i < Components; ++i) {
            stiffnessError = raised(stiffnessError, std::abs(lost[i] + stressUpdate[i]));
          }
          for (std::size_t i = 0; i < Components; ++i) {
            released[node][i] = stressUpdate[i];
            for (std::size_t mode = 0; mode < NumModes; ++mode) {
              growthOfModes[sim][mode][i] += toModes(mode, node) * strainUpdate[i];
            }
            strainError = raised(strainError,
                                 std::abs(of(strainBefore)(node, i) + strainUpdate[i] -
                                          static_cast<double>(of(strainAfter)(node, i))));
          }
          strainError = raised(strainError, std::abs(growth - of(etaAfter)(node)));
          yields = yields || yield.yields || elements.yield;
          elementsOfNodes.push_back(std::move(elements));
          ++(yield.yields ? yieldingNodes : otherNodes);
          openingNodes += yield.releasedMean > 0 ? 1 : 0;
        }
        for (std::size_t mode = 0; mode < NumModes; ++mode) {
          for (std::size_t i = 0; i < NumQuantities; ++i) {
            double expected = of(dofsBefore)(mode, i);
            for (std::size_t node = 0; node < NumNodes && i < Components; ++node) {
              expected += toModes(mode, node) * released[node][i];
            }
            const double difference = std::abs(expected - of(dofsAfter)(mode, i));
            auto& error = i < Components ? stressError : otherError;
            error = raised(error, difference);
          }
        }
      }
      // the mechanisms relax towards the strain that is not plastic, and thus lose this one
      double memoryError = 0;
      Cell::forEachMemoryVariable([&](int sim, std::size_t mode, std::size_t i, std::size_t m) {
        const double omega = before.frequency(sim, mode, i, m);
        const double expected = before.memoryVariable(sim, mode, i, m) / omega -
                                (elastic ? growthOfModes[sim][mode][i] : 0);
        memoryError =
            raised(memoryError, std::abs(expected - after.memoryVariable(sim, mode, i, m) / omega));
      });
      CHECK(outcome.yielded == yields);
      for (std::size_t point = 0; soil && point < elementsOfNodes.size(); ++point) {
        const auto sim = static_cast<int>(point / NumNodes);
        for (std::size_t n = 0; n < backbone.shares.size(); ++n) {
          for (std::size_t i = 0; i < Components; ++i) {
            // (without any yield, the stress just grows on, and the elements stay as they are)
            const double expected = yields ? elementsOfNodes[point].stresses[n][i]
                                           : before.elementStress(sim, point % NumNodes, i, n);
            elementError =
                raised(elementError,
                       std::abs(expected - after.elementStress(sim, point % NumNodes, i, n)));
          }
        }
      }
      CHECK(elementError <= stressTolerance);
      CHECK(stressError <= stressTolerance);
      CHECK(strainError <= strainTolerance);
      CHECK(memoryError <= strainTolerance);
      CHECK(stiffnessError <= stressTolerance);
      // (the correction concerns no other unknowns)
      CHECK(otherError == 0);
    }
  }
  CHECK(openingNodes > 0);
  CHECK(yieldingNodes > openingNodes);
  CHECK(otherNodes > 0);
  CHECK(nodesWithBoth > 0);
  CHECK(nodesWithYieldingElements > nodesWithBoth);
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
  auto parameters = Cell::parameters(direction, Load, Pressure, Cohesion, Friction);
  std::array<double, 6> worst{};
  // the reference stress of a soil
  double referenceStress = std::numeric_limits<double>::infinity();
  model::plasticity::Backbone backbone;

  SUBCASE("in shear") {
    // The stress that reaches the yield surface with the smallest norm: its deviator adds to the
    // one of the loading, and its mean takes some of the pressure away, m = 2/3 sin(phi) |s - m|.
    const double sine = std::sin(std::atan(Friction));
    const double strength = Cohesion * std::cos(std::atan(Friction)) + Pressure * sine;
    const double deviator = (1 - Load) * strength / (1 + 2.0 / 3.0 * sine * sine);
    for (std::size_t i = 0; i < worst.size(); ++i) {
      worst[i] = deviator * (direction[i] / Cell::norm(direction) + (i < 3 ? 2.0 / 3.0 * sine : 0));
    }
  }
  SUBCASE("in tension") {
    // The stress that reaches the tension cutoff with the smallest norm is its mean alone. (The
    // cohesion lets the solid bear much more than this in shear.)
    constexpr double Cutoff = 2.0e6;
    parameters.plastCo = 1.0e9;
    parameters.tensionCutoff = Cutoff;
    std::fill_n(worst.begin(), 3, Cutoff + Pressure);
  }
  SUBCASE("in the elements of a soil") {
    // The first element yields where the shear stress has grown to its strength over its share; the
    // initial loading takes a part of that already. The solid itself bears any shear stress.
    parameters.plastCo = std::numeric_limits<double>::infinity();
    backbone = model::plasticity::Backbone::sample(Cell::hysteresisElements(), 1);
    const double initial = Load * (Cohesion * std::cos(std::atan(Friction)) +
                                   Pressure * std::sin(std::atan(Friction)));
    referenceStress = 3 * initial / (backbone.strengths[0] / backbone.shares[0]);
    for (std::size_t i = 0; i < worst.size(); ++i) {
      worst[i] = 2 * initial * direction[i] / Cell::norm(direction);
    }
  }
  Cell cell(std::vector<model::Plasticity>(Cell::NumNodes, parameters));
  if (!backbone.shares.empty()) {
    cell.addHysteresis(backbone,
                       std::vector<double>(Cell::NumNodes * Cfg::NumSimulations, referenceStress));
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

TEST_CASE_TEMPLATE("Plasticity: the elements of a soil bear the initial loading from the start on" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using model::plasticity::Backbone;
  using Cell = LoadedPlasticityCell<Cfg>;
  constexpr double Infinity = std::numeric_limits<double>::infinity();
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator(20261231);
  auto cell = Cell::random(generator);
  const auto backbone = Backbone::sample(Cell::hysteresisElements(), 1);
  std::vector<double> referenceStress(Cell::NumNodes * Cfg::NumSimulations);
  for (std::size_t point = 0; point < referenceStress.size(); ++point) {
    // from soils that cannot bear the loading to those that hardly notice it
    referenceStress[point] =
        point % 5 == 1 ? Infinity : 1e5 * std::pow(10.0, static_cast<double>(point % 7) / 2);
  }
  cell.addHysteresis(backbone, referenceStress);

  std::size_t overloaded = 0;
  std::size_t bent = 0;
  double error = 0;
  auto loading = init::initialLoading<Cfg>::view::create(cell.data().initialLoading);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto ofSimulation = multisim::simtensor<Cfg>(loading, static_cast<int>(sim));
    for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
      double stress[Cell::Components];
      for (std::size_t i = 0; i < Cell::Components; ++i) {
        stress[i] = ofSimulation(node, i);
      }
      const auto split = model::plasticity::SplitStress<double>::of(stress);
      const double reference = referenceStress[node + Cell::NumNodes * sim];
      // the strain up to which the load has grown, in units of the reference strain: the largest
      // one, if the soil cannot bear it
      const double load = split.tau() / reference;
      double strain = 0;
      for (int halvings = 0; halvings < 70; ++halvings) {
        const double step = std::ldexp(Backbone::LargestStrain, -halvings);
        const double further = std::min(strain + step, Backbone::LargestStrain);
        strain = backbone.stressAt(further) <= load ? further : strain;
      }
      overloaded += load > backbone.stressAt(Backbone::LargestStrain) ? 1 : 0;
      bent += load > backbone.strengths[0] / backbone.shares[0] ? 1 : 0;
      for (std::size_t n = 0; n < backbone.shares.size(); ++n) {
        const double borne =
            reference == Infinity
                ? backbone.shares[n]
                : std::min(backbone.shares[n] * strain, backbone.strengths[n]) / load;
        for (std::size_t i = 0; i < Cell::Components; ++i) {
          const double difference =
              cell.elementStress(static_cast<int>(sim), node, i, n) - borne * split.deviator[i];
          error = raised(error, std::abs(difference) / split.tau());
        }
      }
    }
  }
  CHECK(error <= 1e2 * std::numeric_limits<Real<Cfg>>::epsilon());
  CHECK(overloaded > 0);
  CHECK(bent > overloaded);
}

// A shear strain that grows, turns and turns again, in a soil without another strength: the stress
// follows the backbone curve of its elements first, and then, by the rules of Masing, the same
// curve at twice the size from every turn on.
TEST_CASE_TEMPLATE("Plasticity: the stress of a soil runs through the loops of Masing" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return;
  }
  using real = Real<Cfg>;
  using Cell = LoadedPlasticityCell<Cfg>;
  constexpr std::size_t XY = 3;

  model::Plasticity parameters{};
  parameters.plastCo = std::numeric_limits<double>::infinity();
  parameters.bulkFriction = 0.6;
  parameters.sXX = parameters.sYY = parameters.sZZ = -1e7;
  Cell cell(std::vector<model::Plasticity>(Cell::NumNodes, parameters));
  const auto backbone = model::plasticity::Backbone::sample(Cell::hysteresisElements(), 0.919);
  constexpr double ReferenceStress = 1e5;
  cell.addHysteresis(backbone,
                     std::vector<double>(Cell::NumNodes * Cfg::NumSimulations, ReferenceStress));

  // adds the stress of a strain (in units of the reference strain) to the cell, as the waves do
  const GlobalData<Cfg> global = seissol::Pool<Cfg>::host();
  const auto strain = [&](double growth) {
    alignas(Alignment) std::array<real, tensor::QStressNodal<Cfg>::size()> nodal{};
    auto view = init::QStressNodal<Cfg>::view::create(nodal.data());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      auto ofSimulation = multisim::simtensor<Cfg>(view, static_cast<int>(sim));
      for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
        ofSimulation(node, XY) = static_cast<real>(ReferenceStress * growth);
      }
    }
    kernel::plConvertToModal<Cfg> toModal;
    toModal.bindGlobals(global);
    toModal.QStressNodal = nodal.data();
    toModal.QStress = cell.dofs.data();
    toModal.execute();
  };
  // the stress at the nodes, and how far off it is from the one expected
  const auto toNodes = init::v<Cfg>::view::create(init::v<Cfg>::Values);
  const auto errorTo = [&](double expected) {
    const auto view = init::Q<Cfg>::view::create(cell.dofs.data());
    double error = 0;
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto ofSimulation = multisim::simtensor<Cfg>(view, static_cast<int>(sim));
      for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
        double stress = 0;
        for (std::size_t mode = 0; mode < Cell::NumModes; ++mode) {
          stress += toNodes(node, mode) * ofSimulation(mode, XY);
        }
        error = raised(error, std::abs(stress / ReferenceStress - expected));
      }
    }
    return error;
  };

  constexpr int Steps = 40;
  constexpr double Largest = 3;
  const double tolerance = 1e3 * std::numeric_limits<real>::epsilon();
  double turn = 0;
  double stressAtTurn = 0;
  double largestError = 0;
  // the area of the last loop
  double work = 0;
  for (const double end : {Largest, -Largest, Largest}) {
    double before = stressAtTurn;
    work = 0;
    const double start = turn;
    for (int step = 1; step <= Steps; ++step) {
      const double growth = (end - start) / Steps;
      strain(growth);
      const auto outcome = cell.run();
      CHECK((outcome.checked || step == 1));
      const double way = growth * step;
      const double expected =
          turn == 0 ? backbone.stressAt(way)
                    : stressAtTurn + std::copysign(2 * backbone.stressAt(std::abs(way) / 2), way);
      largestError = raised(largestError, errorTo(expected));
      work += growth * (before + expected) / 2;
      before = expected;
    }
    turn = end;
    stressAtTurn = before;
  }
  CHECK(largestError <= tolerance);
  // the loop closes, and has taken energy from the waves
  CHECK(stressAtTurn == doctest::Approx(backbone.stressAt(Largest)));
  CHECK(work > 0);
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
  // 1 / (2 mu) = 1 / 4 for mu = 2, and 1 / (3 K) = 1 / (3 lambda + 2 mu) = 1 / 16 for lambda = 4
  const auto strainOf = IsotropicStrain<RealT>::of(2, 4);
  constexpr RealT NoCutoff = std::numeric_limits<RealT>::infinity();
  RealT stressUpdate[StressComponents]{};
  RealT pstrainUpdate[StressComponents]{};

  SUBCASE("A node inside the yield surface does not yield, and its relaxation changes nothing") {
    const auto node = yieldOfNode<RealT>(stress, 3, 0, NoCutoff, 1);
    CHECK_FALSE(node.yields);
    CHECK(node.factor == 0);
    CHECK(node.deviator[3] == 2);
    CHECK(relaxNode(node, strainOf, stressUpdate, pstrainUpdate) == 0);
    for (int i = 0; i < StressComponents; ++i) {
      CHECK(stressUpdate[i] == 0);
      CHECK(pstrainUpdate[i] == 0);
    }
  }

  SUBCASE("The friction raises the yield stress with the pressure") {
    // tau_c = c cos(phi) - m sin(phi) = 1.5 + 0.5 = 2 = tau: on the surface, not beyond it
    CHECK_FALSE(yieldOfNode<RealT>(stress, 1.5, 0.5, NoCutoff, 1).yields);
    CHECK(yieldOfNode<RealT>(stress, 1.4, 0.5, NoCutoff, 1).yields);
  }

  SUBCASE("An instant relaxation takes the stress onto the yield surface and turns the released "
          "stress into plastic strain") {
    // tau_c = 1, tau = 2: yield = tau_c / tau - 1 = -1/2
    const auto node = yieldOfNode<RealT>(stress, 1, 0, NoCutoff, 1);
    CHECK(node.yields);
    CHECK(node.factor == doctest::Approx(-0.5));
    const auto eta = relaxNode(node, strainOf, stressUpdate, pstrainUpdate);
    RealT relaxed[StressComponents];
    for (int i = 0; i < StressComponents; ++i) {
      relaxed[i] = stress[i] + stressUpdate[i];
    }
    // the shear halves, the pressure stays
    CHECK(relaxed[3] == doctest::Approx(1));
    CHECK(relaxed[0] + relaxed[1] + relaxed[2] == doctest::Approx(-3));
    const auto after = yieldOfNode<RealT>(relaxed, 1, 0, NoCutoff, 1);
    CHECK(after.deviator[3] == doctest::Approx(1));
    // the stress released, 1, over 2 mu
    CHECK(pstrainUpdate[3] == doctest::Approx(0.25));
    CHECK(eta == doctest::Approx(0.25));
  }

  SUBCASE("A relaxation over a part of the relaxation time moves the stress part of the way") {
    const auto node = yieldOfNode<RealT>(stress, 1, 0, NoCutoff, 0.5);
    CHECK(node.factor == doctest::Approx(-0.25));
    relaxNode(node, strainOf, stressUpdate, pstrainUpdate);
    CHECK(stress[3] + stressUpdate[3] == doctest::Approx(1.5));
  }

  SUBCASE("A mean stress beyond the tension cutoff goes back to it, and the solid opens") {
    // the mean stress of -1 exceeds none of these
    for (const RealT cutoff : {static_cast<RealT>(0), static_cast<RealT>(5), NoCutoff}) {
      const auto node = yieldOfNode<RealT>(stress, 3, 0, cutoff, 1);
      CHECK_FALSE(node.yields);
      CHECK(node.releasedMean == 0);
    }
    // a mean stress of 9 and the shear of 2, which is what the cohesion allows at the cutoff of 1
    const RealT tensile[StressComponents] = {9, 9, 9, 2, 0, 0};
    CHECK_FALSE(yieldOfNode<RealT>(tensile, 6.5, 0.5, 9, 1).yields);
    const auto node = yieldOfNode<RealT>(tensile, 2.5, 0.5, 1, 0.5);
    CHECK(node.yields);
    CHECK(node.factor == 0);
    // the half of what is beyond the cutoff
    CHECK(node.releasedMean == doctest::Approx(4));
    const auto eta = relaxNode(node, strainOf, stressUpdate, pstrainUpdate);
    for (int i = 0; i < StressComponents; ++i) {
      CHECK(stressUpdate[i] == doctest::Approx(i < 3 ? -4 : 0));
      CHECK(pstrainUpdate[i] == doctest::Approx(i < 3 ? 0.25 : 0));
    }
    CHECK(eta == doctest::Approx(std::sqrt(1.5) * 0.25));
  }

  SUBCASE("Beyond the tension cutoff, the shear stress goes back to the strength at the cutoff") {
    const RealT tensile[StressComponents] = {9, 9, 9, 2, 0, 0};
    // tau_c = 1.5 - 0.5 = 1 at the cutoff of 1; the mean stress of 9 would leave no strength
    const auto node = yieldOfNode<RealT>(tensile, 1.5, 0.5, 1, 1);
    CHECK(node.yields);
    CHECK(node.factor == doctest::Approx(-0.5));
    CHECK(node.releasedMean == doctest::Approx(8));
    const auto eta = relaxNode(node, strainOf, stressUpdate, pstrainUpdate);
    RealT relaxed[StressComponents];
    for (int i = 0; i < StressComponents; ++i) {
      relaxed[i] = tensile[i] + stressUpdate[i];
      CHECK(relaxed[i] == doctest::Approx(i < 4 ? 1 : 0));
      CHECK(pstrainUpdate[i] == doctest::Approx(i < 3 ? 0.5 : (i == 3 ? 0.25 : 0)));
    }
    CHECK(eta == doctest::Approx(std::sqrt(1.5 * 0.5 * 0.5 + 0.25 * 0.25)));
  }

  SUBCASE("A fluid, which has no shear modulus, opens by its bulk modulus") {
    const RealT tensile[StressComponents] = {3, 3, 3, 0, 0, 0};
    const auto node = yieldOfNode<RealT>(tensile, 1, 0, 1, 1);
    // 1 / (3 lambda) = 1 / 12
    relaxNode(node, IsotropicStrain<RealT>::of(0, 4), stressUpdate, pstrainUpdate);
    for (int i = 0; i < StressComponents; ++i) {
      CHECK(pstrainUpdate[i] == doctest::Approx(i < 3 ? 2.0 / 12.0 : 0));
    }
  }

  SUBCASE("An anisotropic solid turns the released stress into the strain of its compliance") {
    // the released shear stress s_xy of 1 strains x by 0.5 and xy by 0.25
    RealT compliance[StressComponents * StressComponents]{};
    compliance[3 + StressComponents * 0] = 0.5;
    compliance[3 + StressComponents * 3] = 0.25;
    const AnisotropicStrain<RealT> anisotropicStrainOf{compliance, 1};
    const auto eta = relaxNode(yieldOfNode<RealT>(stress, 1, 0, NoCutoff, 1),
                               anisotropicStrainOf,
                               stressUpdate,
                               pstrainUpdate);
    CHECK(stressUpdate[3] == doctest::Approx(-1));
    CHECK(pstrainUpdate[0] == doctest::Approx(0.5));
    CHECK(pstrainUpdate[1] == 0);
    CHECK(pstrainUpdate[3] == doctest::Approx(0.25));
    CHECK(eta == doctest::Approx(std::sqrt(0.5 * 0.5 * 0.5 + 0.25 * 0.25)));
  }
}

// ---------------------------------------------------------------------------
// computePlasticityBatched: the cells of a layer on the device
// ---------------------------------------------------------------------------

#ifdef ACL_DEVICE
// the largest difference of `values` to `expected`
template <typename ArrayT>
double largestDifference(const ArrayT& values, const ArrayT& expected) {
  double largest = 0;
  for (std::size_t i = 0; i < values.size(); ++i) {
    largest = raised(largest, std::abs(static_cast<double>(values[i]) - expected[i]));
  }
  return largest;
}

// some steps of the cells of a layer on the device, against the same steps on the host
template <typename Cfg>
void checkLayerOnDevice() {
  using real = Real<Cfg>;
  using Cell = LoadedPlasticityCell<Cfg>;
  using Plasticity = seissol::kernels::Plasticity<Cfg>;
  constexpr auto OnDevice = initializer::AllocationPlace::Device;
  constexpr int Steps = 3;
  auto& api = ::device::DeviceInstance::instance().api();

  // cells from far below their yield margin to far beyond it, where nodes open as well, and every
  // seventh without plasticity; of the others, every fifth with hysteresis, where the device
  // computes such cells, and every second one of these so strong that no element yields before the
  // solid does
  const std::vector<double> loads{0.1, 0.9, 1.1, 4.0, 100.0, 1e4};
  const std::size_t cellCount = 8 * loads.size();
  const auto isPlastic = [](std::size_t cell) { return cell % 7 != 3; };
  const auto isSoil = [&](std::size_t cell) {
    return Plasticity::supportsHysteresis(Executor::Device) && isPlastic(cell) && cell % 5 == 2;
  };
  const auto backbone = model::plasticity::Backbone::sample(Cell::hysteresisElements(), 1);
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator(20261223);
  std::vector<Cell> cells;
  cells.reserve(cellCount);
  std::vector<std::uint32_t> soils;
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    cells.push_back(Cell::random(generator).scaledTo(loads[cell % loads.size()]));
    if (isSoil(cell)) {
      const double smallest = soils.size() % 2 == 1 ? 1e12 : 1e6;
      std::vector<double> referenceStress(Cell::NumNodes * Cfg::NumSimulations);
      for (std::size_t point = 0; point < referenceStress.size(); ++point) {
        referenceStress[point] = point % 4 == 1 ? std::numeric_limits<double>::infinity()
                                                : smallest * static_cast<double>(1 + point % 50);
      }
      cells.back().addHysteresis(backbone, referenceStress);
      soils.push_back(static_cast<std::uint32_t>(cell));
    }
  }

  // a layer of these cells
  const initializer::LTSColorMap map(initializer::EnumLayer<HaloType>({HaloType::Interior}),
                                     initializer::EnumLayer<std::size_t>({0}),
                                     initializer::EnumLayer<ConfigId>({configIdOf<Cfg>()}));
  LTS::Storage storage;
  LTS::addTo(storage);
  LTS::addWavePropagation(storage,
                          SimulationSettings(false, Cfg::NumSimulations, Cfg::NumSimulations));
  LTSPlasticity::addTo(storage, true);
  storage.setLayerCount(map);
  storage.fixate();
  auto& layer =
      storage.layer(initializer::LayerIdentifier(HaloType::Interior, configIdOf<Cfg>(), 0));
  layer.setNumberOfCells(cellCount);
  storage.allocateVariables();
  storage.touchVariables();
  storage.allocateBuckets();
  auto* cellInformation = layer.template var<LTS::CellInformation>();
  auto* dofs = layer.template var<LTS::Dofs>(Cfg());
  auto* pstrain = layer.template var<LTSPlasticity::PStrain>(Cfg());
  auto* plasticity = layer.template var<LTSPlasticity::Plasticity>(Cfg());
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    cellInformation[cell].plasticityEnabled = isPlastic(cell);
    std::copy(cells[cell].dofs.begin(), cells[cell].dofs.end(), dofs[cell]);
    if constexpr (Cell::MemorySize > 0) {
      auto* memory = layer.template var<LTS::DofsAne>(Cfg());
      std::copy(cells[cell].memory.begin(), cells[cell].memory.end(), memory[cell]);
    }
    std::copy(cells[cell].pstrain.begin(), cells[cell].pstrain.end(), pstrain[cell]);
    plasticity[cell] = cells[cell].data();
  }
  LTSHysteresis::Storage hysteresisStorage;
  LTSHysteresis::addTo(hysteresisStorage, storage);
  std::vector<std::vector<std::uint32_t>> soilsOfLayer(map.size());
  soilsOfLayer[layer.id()] = soils;
  LTSHysteresis::layoutCells(hysteresisStorage, storage, soilsOfLayer);
  auto& hysteresis = hysteresisStorage.layer(layer.id());
  auto* elementStresses = hysteresis.template var<LTSHysteresis::Stresses>(Cfg());
  for (std::size_t i = 0; i < soils.size(); ++i) {
    const auto& ofCell = *cells[soils[i]].hysteresis;
    hysteresis.template var<LTSHysteresis::Elements>(Cfg())[i] = ofCell.elements;
    std::copy(std::begin(ofCell.stresses), std::end(ofCell.stresses), elementStresses[i]);
  }
  storage.synchronizeTo(OnDevice, api.getDefaultStream());
  hysteresisStorage.synchronizeTo(OnDevice, api.getDefaultStream());
  api.syncDefaultStreamWithHost();
  kernels::sizePlasticityScratchpads(storage);
  storage.allocateScratchPads();
  kernels::recordPlasticity(storage);

  // some steps on both
  std::vector<std::int32_t> checkedOnHost(cellCount, 0);
  std::vector<std::int32_t> yieldedOnHost(cellCount, 0);
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    for (int step = 0; step < Steps && isPlastic(cell); ++step) {
      const auto outcome = cells[cell].run();
      checkedOnHost[cell] += outcome.checked ? 1 : 0;
      yieldedOnHost[cell] += outcome.yielded ? 1 : 0;
    }
  }
  const std::vector<std::int32_t> zeros(Plasticity::CountsPerCell * cellCount, 0);
  memory::MemkindArray<std::int32_t> steps(zeros, memory::Memkind::DeviceGlobalMemory);
  {
    memory::ManagedAllocator allocator;
    GlobalData<Cfg> global{};
    initializer::GlobalDataInitializerOnDevice::init<Cfg>(
        global, allocator, memory::Memkind::DeviceGlobalMemory);
    parallel::runtime::StreamRuntime runtime;
    for (int step = 0; step < Steps; ++step) {
      Plasticity::computePlasticityBatched(
          Cell::TimeStep, Cell::RelaxationTime, &global, layer, hysteresis, steps.data(), runtime);
    }
    runtime.wait();
  }
  const memory::MemkindArray<std::int32_t> stepsOnHost(steps, memory::Memkind::Standard);
  storage.synchronizeTo(initializer::AllocationPlace::Host, api.getDefaultStream());
  hysteresisStorage.synchronizeTo(initializer::AllocationPlace::Host, api.getDefaultStream());
  api.syncDefaultStreamWithHost();

  // a single kernel leaves the cells within the margin alone, as the host does; the chain checks
  // the nodes of all of them, and does not count that
  constexpr bool Chain = !std::is_void_v<kernel::gpu_plConvertToNodal<Cfg>>;
  const double tolerance = 1e3 * std::numeric_limits<real>::epsilon();
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    CAPTURE(cell);
    auto& expected = cells[cell];
    auto actual = expected;
    std::copy_n(dofs[cell], actual.dofs.size(), actual.dofs.begin());
    if constexpr (Cell::MemorySize > 0) {
      const auto* memory = layer.template var<LTS::DofsAne>(Cfg());
      std::copy_n(memory[cell], actual.memory.size(), actual.memory.begin());
    }
    std::copy_n(pstrain[cell], actual.pstrain.size(), actual.pstrain.begin());
    // (the cells with hysteresis count for themselves)
    const auto countOnDevice = [&](std::size_t kind) {
      return stepsOnHost.data()[kind * cellCount + cell];
    };
    const std::size_t own = isSoil(cell) ? 2 : 0;
    CHECK(countOnDevice(own) == (Chain ? 0 : checkedOnHost[cell]));
    CHECK(countOnDevice(own + 1) == yieldedOnHost[cell]);
    CHECK(countOnDevice(2 - own) == 0);
    CHECK(countOnDevice(3 - own) == 0);
    if (isSoil(cell)) {
      const auto* slots = layer.template var<LTSPlasticity::HysteresisSlot>();
      std::copy_n(elementStresses[slots[cell] - 1],
                  std::size(actual.hysteresis->stresses),
                  actual.hysteresis->stresses);
    }
    if (yieldedOnHost[cell] == 0) {
      CHECK((!isSoil(cell) || std::equal(std::begin(actual.hysteresis->stresses),
                                         std::end(actual.hysteresis->stresses),
                                         expected.hysteresis->stresses)));
      CHECK(actual.dofs == expected.dofs);
      CHECK(actual.memory == expected.memory);
      CHECK(actual.pstrain == expected.pstrain);
      continue;
    }
    // the relaxation rounds relative to the total stress, and the strain is a part of it
    double stress = 0;
    for (const auto value : expected.data().initialLoading) {
      stress = std::max(stress, std::abs(static_cast<double>(value)));
    }
    for (const auto value : expected.dofs) {
      stress = std::max(stress, std::abs(static_cast<double>(value)));
    }
    CHECK(largestDifference(actual.dofs, expected.dofs) <= tolerance * stress);
    double elementError = 0;
    for (std::size_t i = 0; isSoil(cell) && i < std::size(expected.hysteresis->stresses); ++i) {
      elementError = raised(elementError,
                            std::abs(static_cast<double>(actual.hysteresis->stresses[i]) -
                                     expected.hysteresis->stresses[i]));
    }
    CHECK(elementError <= tolerance * stress);
    CHECK(largestDifference(actual.pstrain, expected.pstrain) <=
          tolerance * stress * expected.largestCompliance());
    double memoryError = 0;
    Cell::forEachMemoryVariable([&](const auto&... index) {
      const double difference = actual.memoryVariable(index...) - expected.memoryVariable(index...);
      memoryError = raised(memoryError, std::abs(difference) / expected.frequency(index...));
    });
    CHECK(memoryError <= tolerance * stress * expected.largestCompliance());
  }
  CHECK(std::count(yieldedOnHost.begin(), yieldedOnHost.end(), 0) > 0);
  CHECK(std::count(yieldedOnHost.begin(), yieldedOnHost.end(), Steps) > 0);
  for (const bool yields : {false, true}) {
    CHECK((soils.empty() || std::ranges::any_of(soils, [&](std::uint32_t cell) {
             return (yieldedOnHost[cell] > 0) == yields;
           })));
  }
}

TEST_CASE("On GPUs the cells of a layer yield as on the host" * doctest::test_suite("kernel")) {
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      const auto config = configName(configValue(configIdOf<Cfg>()));
      CAPTURE(config);
      checkLayerOnDevice<Cfg>();
    }
  });

  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}
#endif

} // namespace seissol::unit_test
