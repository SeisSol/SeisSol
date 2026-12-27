// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Equations/elastic/Model/Datastructures.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Plasticity.h"
#include "Kernels/Precision.h"
#include "Model/Plasticity.h"
#include "Solver/MultipleSimulations.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace seissol::unit_test {

// One cell under uniform pure shear: the modal DOFs are zero, and the initial loading is
// sigma_xy = ShearStress at every node. The mean stress then vanishes and tau = ShearStress at
// every node, and with zero bulk friction the yield stress of a node is its cohesion. Each node is
// given a cohesion of either half or twice ShearStress, so it is chosen exactly which nodes yield.
class ShearedPlasticityCell {
  public:
  using Plasticity = seissol::kernels::Plasticity;

  static constexpr std::size_t NumNodes = model::PlasticityData::PointCount;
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

  // Runs the kernel once on the zero DOFs and plastic strains, with the relaxation time
  // `relaxationTime`; node `i` yields iff `yields(i)`.
  template <typename YieldsT>
  std::size_t run(const YieldsT& yields, double relaxationTime = RelaxationTime) {
    std::vector<model::Plasticity> parameters(NumNodes);
    for (std::size_t node = 0; node < NumNodes; ++node) {
      parameters[node] = model::Plasticity{};
      parameters[node].bulkFriction = 0;
      parameters[node].plastCo = yields(node) ? ShearStress / 2 : ShearStress * 2;
      parameters[node].sXY = ShearStress;
    }
    std::array<const model::Plasticity*, multisim::NumSimulations> perSimulation{};
    perSimulation.fill(parameters.data());

    model::ElasticMaterial material;
    material.mu = Mu;
    material.lambda = Mu;
    alignas(Alignment) const model::PlasticityData plasticityData(perSimulation, &material, true);

    std::copy_n(init::v::Values, tensor::v::size(), vandermonde_.begin());
    std::copy_n(init::vInv::Values, tensor::vInv::size(), vandermondeInverse_.begin());
    GlobalData global{};
    global.vandermondeMatrix = vandermonde_.data();
    global.vandermondeMatrixInverse = vandermondeInverse_.data();

    dofs_.fill(0);
    pstrain_.fill(0);
    return Plasticity::computePlasticity(Plasticity::computeRelaxTime(relaxationTime, TimeStep),
                                         &global,
                                         &plasticityData,
                                         dofs_.data(),
                                         pstrain_.data());
  }

  [[nodiscard]] bool unchanged() const {
    const auto isZero = [](real value) { return value == 0; };
    return std::all_of(dofs_.begin(), dofs_.end(), isZero) &&
           std::all_of(pstrain_.begin(), pstrain_.end(), isZero);
  }

  // pstrain_ holds the plastic strain (in the layout of QStressNodal), followed by eta
  [[nodiscard]] double
      plasticStrain(std::size_t sim, std::size_t node, std::size_t component) const {
    constexpr std::size_t NodesPadded =
        tensor::QStressNodal::size() / (6 * multisim::NumSimulations);
    return pstrain_[sim + multisim::NumSimulations * (node + NodesPadded * component)];
  }

  [[nodiscard]] double eta(std::size_t sim, std::size_t node) const {
    return pstrain_[tensor::QStressNodal::size() + sim + multisim::NumSimulations * node];
  }

  private:
  alignas(Alignment) std::array<real, tensor::v::size()> vandermonde_{};
  alignas(Alignment) std::array<real, tensor::vInv::size()> vandermondeInverse_{};
  alignas(Alignment) std::array<real, tensor::Q::size()> dofs_{};
  alignas(Alignment)
      std::array<real, tensor::QStressNodal::size() + tensor::QEtaNodal::size()> pstrain_{};
};

TEST_CASE("The plastic relaxation turns the stress that it releases into plastic strain") {
  using Cell = ShearedPlasticityCell;
  Cell cell;

  SUBCASE("No node yields: the cell stays unchanged") {
    CHECK(cell.run([](std::size_t /*node*/) { return false; }) == 0);
    CHECK(cell.unchanged());
  }

  SUBCASE("One node yields") {
    for (const std::size_t yieldingNode :
         {std::size_t{0}, Cell::NumNodes / 2, Cell::NumNodes - 1}) {
      CAPTURE(yieldingNode);
      CHECK(cell.run([&](std::size_t node) { return node == yieldingNode; }) == 1);
      for (std::size_t sim = 0; sim < multisim::NumSimulations; ++sim) {
        for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
          const double expected = node == yieldingNode ? 1.0 : 0.0;
          CHECK(cell.plasticStrain(sim, node, Cell::ComponentXY) / Cell::yieldingNodeStrainXY() ==
                doctest::Approx(expected));
          CHECK(cell.eta(sim, node) / Cell::yieldingNodeStrainXY() == doctest::Approx(expected));
        }
      }
    }
  }

  SUBCASE("Without a relaxation time, all stress beyond the yield turns into it at once") {
    CHECK(cell.run([](std::size_t /*node*/) { return true; }, 0.0) == 1);
    for (std::size_t sim = 0; sim < multisim::NumSimulations; ++sim) {
      for (std::size_t node = 0; node < Cell::NumNodes; ++node) {
        CAPTURE(node);
        CHECK(cell.plasticStrain(sim, node, Cell::ComponentXY) /
                  (Cell::ShearStress / (4 * Cell::Mu)) ==
              doctest::Approx(1.0));
        CHECK(cell.eta(sim, node) / Cell::yieldingNodeStrainXY(0.0) == doctest::Approx(1.0));
      }
    }
  }
}

} // namespace seissol::unit_test
