// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_ANALYTICALBOUNDARY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_ANALYTICALBOUNDARY_H_

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <memory>
#include <vector>

namespace seissol::kernels {

/**
 * Samples the analytical solution of the scenario at the given nodes and time.
 */
template <typename Cfg>
struct ApplyAnalyticalSolution {
  using real = Real<Cfg>;

  ApplyAnalyticalSolution(const std::vector<std::unique_ptr<physics::InitialField>>* initConditions,
                          LTS::Ref<Cfg>& data)
      : initConditions_(initConditions), localData_(data) {}

  void operator()(const real* nodes,
                  double time,
                  seissol::init::INodal<Cfg>::view::type& boundaryDofs) const {
    assert(initConditions_ != nullptr);

    constexpr auto NodeCount = seissol::tensor::INodal<Cfg>::Shape[multisim::BasisDim<Cfg>];
    alignas(Alignment) std::array<double, 3> nodesVec[NodeCount];

#pragma omp simd
    for (std::size_t i = 0; i < NodeCount; ++i) {
      nodesVec[i][0] = nodes[i * 3 + 0];
      nodesVec[i][1] = nodes[i * 3 + 1];
      nodesVec[i][2] = nodes[i * 3 + 2];
    }

    // NOTE: not yet tested for multisim setups
    // (only implemented to get the build to work)

    // the copy of the cell holds the simulations from copyId * NumSimulations on
    const auto firstSimulation =
        localData_.template get<LTS::SecondaryInformation>().copyId * Cfg::NumSimulations;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto slicedBoundaryDofs = multisim::simtensor<Cfg>(boundaryDofs, s);
      initConditions_->at((firstSimulation + s) % initConditions_->size())
          ->evaluate(time,
                     nodesVec,
                     NodeCount,
                     localData_.template get<LTS::Material>(),
                     slicedBoundaryDofs);
    }
  }

  private:
  const std::vector<std::unique_ptr<physics::InitialField>>* initConditions_;
  LTS::Ref<Cfg>& localData_;
};

/**
 * Evaluates the analytical solution at the face nodes and integrates it over the
 * timestep. The condition is a function of position and time alone; one that also
 * depended on the interior state would need the time-integrated DOFs passed in.
 */
template <typename Cfg>
class AnalyticalBoundary {
  public:
  using real = Real<Cfg>;

  AnalyticalBoundary() {
    quadrature::gaussLegendre(quadPoints_.data(), quadWeights_.data(), Cfg::ConvergenceOrder);
  }

  /// The state of the boundary at the nodes `nodes` of a face (in global coordinates, see
  /// AnalyticalFace), integrated over the step of the width `timeStepWidth` from `startTime`.
  template <typename Func>
  void evaluate(const real* nodes,
                const Func& evaluateBoundaryCondition,
                real* dofsFaceBoundaryNodal,
                double startTime,
                double timeStepWidth) const {
    auto boundaryDofs = init::INodal<Cfg>::view::create(dofsFaceBoundaryNodal);

    static_assert(nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>] ==
                      tensor::INodal<Cfg>::Shape[multisim::BasisDim<Cfg>],
                  "Need evaluation at all nodes!");

    assert(nodes != nullptr);

    // Compute quad points/weights for interval [t, t+dt]
    double timePoints[Cfg::ConvergenceOrder];
    double timeWeights[Cfg::ConvergenceOrder];
    for (unsigned point = 0; point < Cfg::ConvergenceOrder; ++point) {
      timePoints[point] = (timeStepWidth * quadPoints_[point] + 2 * startTime + timeStepWidth) / 2;
      timeWeights[point] = 0.5 * timeStepWidth * quadWeights_[point];
    }

    alignas(Alignment) real dofsFaceBoundaryNodalTmp[tensor::INodal<Cfg>::size()];
    auto boundaryDofsTmp = init::INodal<Cfg>::view::create(dofsFaceBoundaryNodalTmp);

    boundaryDofs.setZero();
    boundaryDofsTmp.setZero();

    auto updateKernel = kernel::updateINodal<Cfg>{};
    updateKernel.INodal = dofsFaceBoundaryNodal;
    updateKernel.INodalUpdate = dofsFaceBoundaryNodalTmp;
    // Evaluate boundary conditions at precomputed nodes (in global coordinates).

    for (unsigned i = 0; i < Cfg::ConvergenceOrder; ++i) {
      boundaryDofsTmp.setZero();
      evaluateBoundaryCondition(nodes, timePoints[i], boundaryDofsTmp);

      updateKernel.factor = timeWeights[i];
      updateKernel.execute();
    }
  }

  private:
  std::array<double, Cfg::ConvergenceOrder> quadPoints_{};
  std::array<double, Cfg::ConvergenceOrder> quadWeights_{};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_ANALYTICALBOUNDARY_H_
