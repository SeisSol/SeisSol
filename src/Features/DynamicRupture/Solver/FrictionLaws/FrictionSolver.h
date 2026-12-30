// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVER_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/StrengthFit.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"

#include <functional>
#include <memory>
#include <vector>

namespace seissol::dr::friction_law {
/**
 * A friction solver as its users see it, whatever its friction law and the configuration that it
 * computes in (see FrictionSolverImpl, makeFrictionSolverFactory()): setupLayer() points it at the
 * faces of a layer, evaluate() computes the friction of a time step for them. A solver of the host
 * computes at once, one of the device puts its work on the stream of the runtime.
 */
class FrictionSolver {
  public:
  virtual ~FrictionSolver() = default;

  /// The sub-steps of a time step, as computeDeltaT() makes them.
  struct FrictionTime {
    /// The distances (s) between the time points at which the friction is solved, the first one
    /// from the start of the step on. The last one reaches to the end of the step.
    std::vector<double> deltaT;
    /// For the slip rate as the polynomial through its values at the time points (see
    /// FrictionTimeRule::Collocation), the times (s, from the start of the step on) that the slip
    /// is needed at: the time points, and the end of the step.
    std::vector<double> slipTimes;
    /// The slip that the slip rate of the time point j adds to the one at the start of the step, up
    /// to the time i of slipTimes and per slip rate (s), in slipIntegrals[i * misc::TimeSteps + j]:
    /// the integral of the polynomial that is 1 at the time point j and 0 at the others.
    std::vector<double> slipIntegrals;
  };

  virtual void setupLayer(DynamicRupture::Layer& layerData,
                          seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /// The step starts at `fullUpdateTime` (s; see also setClock()). `timeWeights` are the weights of
  /// the time points of the sub-steps in the integral over the step.
  virtual void evaluate(double fullUpdateTime,
                        const FrictionTime& frictionTime,
                        const double* timeWeights,
                        seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /**
   * Makes the device read the time at the start of each step from the given clock, instead of
   * the time passed to evaluate().
   */
  virtual void setClock(const double* /*deviceClock*/) {}

  /**
   * The sub-steps for evaluate(), from the time points of the configuration `Cfg` in the step (s,
   * from its start on), of which there are misc::TimeSteps. They have to lie symmetrically in the
   * step: the last one is taken to be as far from its end as the first one from its start.
   */
  template <typename Cfg>
  static FrictionTime computeDeltaT(const std::vector<double>& timePoints);

  virtual seissol::initializer::AllocationPlace allocationPlace() {
    return seissol::initializer::AllocationPlace::Host;
  }
};

/**
 * What all friction solvers of the configuration `Cfg` keep: the parameters of the friction laws in
 * its reals, the weights of the points of a face, and the fit of the normal stress over it that the
 * strength takes.
 */
template <typename Cfg>
class FrictionSolverImpl : public FrictionSolver {
  public:
  using real = Real<Cfg>;

  explicit FrictionSolverImpl(const FrictionLawParameters<Real<Cfg>>& userDRParameters)
      : drParameters_(userDRParameters) {}

  /// To be called once, before setupLayer(): takes the matrices from `globalData`, which has to
  /// outlive the solver, and allocates what else the solver needs.
  virtual void allocateAuxiliaryMemory(GlobalData<Cfg>* globalData) {
    spaceWeights_ = globalData->*init::quadweights<Cfg>::PoolMember;
    strengthFit_ = strengthFit<Cfg>(*globalData,
                                    drParameters_.strengthNormalStress,
                                    drParameters_.strengthNormalStressWeightExponent);
  }

  protected:
  FrictionLawParameters<Real<Cfg>> drParameters_;
  const real* __restrict spaceWeights_{};
  StrengthFit<Cfg> strengthFit_{};
};

/// Creates a friction solver for the configuration with the given id.
using FrictionSolverFactory = std::function<std::unique_ptr<FrictionSolver>(ConfigId)>;

/// The friction solver that `factory` creates for the configuration `Cfg`.
template <typename Cfg>
std::unique_ptr<FrictionSolverImpl<Cfg>> makeFrictionSolver(const FrictionSolverFactory& factory) {
  // the factory creates the solver of the configuration it is asked for
  return std::unique_ptr<FrictionSolverImpl<Cfg>>(
      static_cast<FrictionSolverImpl<Cfg>*>(factory(configIdOf<Cfg>()).release()));
}

/// The factory of the friction solvers `T<Cfg>`, with the parameters `parameters`.
template <template <typename> typename T>
FrictionSolverFactory
    makeFrictionSolverFactory(const seissol::initializer::parameters::DRParameters& parameters) {
  return [parameters](ConfigId config) {
    return dispatchConfig(config, [&](auto cfg) -> std::unique_ptr<FrictionSolver> {
      using Cfg = decltype(cfg);
      return std::make_unique<T<Cfg>>(FrictionLawParameters<Real<Cfg>>(parameters));
    });
  };
}

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FRICTIONSOLVER_H_
