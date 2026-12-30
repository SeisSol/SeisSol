// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AgingLaw.h"
#include "BaseFrictionSolver.h"
#include "Config.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ViscousFlow.h"
#include "ImposedSlipRates.h"
#include "LinearSlipWeakening.h"
#include "NoFault.h"
#include "PorePressure/Dilatancy.h"
#include "PorePressure/NoPorePressure.h"
#include "PorePressure/ThermalPressurization.h"
#include "SevereVelocityWeakeningLaw.h"
#include "SlipLaw.h"
#include "SourceTimeFunction.h"

#include <cstddef>
#include <sycl/sycl.hpp>

namespace seissol::dr::friction_law::gpu {

template <typename Cfg, typename T>
void BaseFrictionSolver<Cfg, T>::evaluateKernel(seissol::parallel::runtime::StreamRuntime& runtime,
                                                double fullUpdateTime,
                                                const double* timeWeights,
                                                const FrictionSolver::FrictionTime& frictionTime) {
  auto& queue = *reinterpret_cast<sycl::queue*>(runtime.stream());

  // A work-group holds a whole face, all points of all fused simulations, as the points of a face
  // meet in its local memory (resample). GPUs allow at most 1024 work-items in a group (some
  // fewer, which the launch then reports).
  constexpr std::size_t MaxWorkGroupSize = 1024;
  static_assert(misc::NumPaddedPoints<Cfg> <= MaxWorkGroupSize,
                "The points of a fault face, of all fused simulations, need more work-items than a "
                "work-group can have; use fewer fused simulations or a lower order.");

  FrictionLawArgs<Cfg> args{};
  args.data = this->data_;
  args.spaceWeights = this->devSpaceWeights_;
  args.resampleMatrix = this->resampleMatrix_;
  args.strengthFit = this->devStrengthFit_;
  args.tpInverseFourierCoefficients = this->devTpInverseFourierCoefficients_;
  args.tpGridPoints = this->devTpGridPoints_;
  args.heatSource = this->devHeatSource_;
  args.setTimePoints(frictionTime, timeWeights);
  args.fullUpdateTime = fullUpdateTime;
  args.clock = this->clock_;

  sycl::nd_range rng{{this->currLayerSize_ * misc::NumPaddedPoints<Cfg>},
                     {misc::NumPaddedPoints<Cfg>}};
  queue.submit([&](sycl::handler& cgh) {
    // the kernel writes to the local memory through it
    // NOLINTNEXTLINE(misc-const-correctness)
    sycl::local_accessor<real> sharedMemory(misc::NumPaddedPoints<Cfg>, cgh);

    cgh.parallel_for(rng, [=](sycl::nd_item<1> item) {
      FrictionLawContext<Cfg> ctx{};
      ctx.sharedMemory = &sharedMemory[0];
      ctx.item = reinterpret_cast<void*>(&item);
      ctx.data = args.data;
      ctx.args = &args;
      ctx.fullUpdateTime =
          args.clock != nullptr ? static_cast<real>(*args.clock) : args.fullUpdateTime;

      const auto ltsFace = item.get_group().get_group_id(0);
      const auto pointIndex = item.get_local_id(0);

      ctx.ltsFace = ltsFace;
      ctx.pointIndex = pointIndex;

      evaluatePoint(ctx);
    });
  });
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
// a slip weakening law, with and without the nonlinear radiation damping
#define SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, SpecializationT, PorePressureT)                    \
  template class BaseFrictionSolver<                                                               \
      Cfg,                                                                                         \
      LinearSlipWeakeningLaw<Cfg, SpecializationT<Cfg>, PorePressureT<Cfg>, Undamped<Cfg>>>;       \
  template class BaseFrictionSolver<Cfg,                                                           \
                                    LinearSlipWeakeningLaw<Cfg,                                    \
                                                           SpecializationT<Cfg>,                   \
                                                           PorePressureT<Cfg>,                     \
                                                           NonlinearDamping<Cfg>>>;
// a law of rate and state, with each of its strengths
#define SEISSOL_INSTANTIATE_RATE_AND_STATE(Cfg, LawT, PorePressureT)                               \
  template class BaseFrictionSolver<Cfg,                                                           \
                                    LawT<Cfg, PorePressureT<Cfg>, ImmediateNormalStress<Cfg>>>;    \
  template class BaseFrictionSolver<Cfg,                                                           \
                                    LawT<Cfg, PorePressureT<Cfg>, RegularizedNormalStress<Cfg>>>;  \
  template class BaseFrictionSolver<Cfg, LawT<Cfg, PorePressureT<Cfg>, ViscousFlow<Cfg>>>;
// the laws of rate and state
#define SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS(Cfg, PorePressureT)                                \
  SEISSOL_INSTANTIATE_RATE_AND_STATE(Cfg, AgingLaw, PorePressureT)                                 \
  SEISSOL_INSTANTIATE_RATE_AND_STATE(Cfg, SlipLaw, PorePressureT)                                  \
  SEISSOL_INSTANTIATE_RATE_AND_STATE(Cfg, FastVelocityWeakeningLaw, PorePressureT)                 \
  SEISSOL_INSTANTIATE_RATE_AND_STATE(Cfg, SevereVelocityWeakeningLaw, PorePressureT)
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class BaseFrictionSolver<Cfg, NoFault<Cfg>>;                                            \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, NoSpecialization, NoPorePressure)                        \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, NoSpecialization, ThermalPressurization)                 \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, BiMaterialFault, NoPorePressure)                         \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, BiMaterialFault, ThermalPressurization)                  \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, TPApprox, NoPorePressure)                                \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, RegularizedTPApprox, NoPorePressure)                     \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, CollocatedNoSpecialization, NoPorePressure)              \
  SEISSOL_INSTANTIATE_SLIP_WEAKENING(Cfg, CollocatedTPApprox, NoPorePressure)                      \
  SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS(Cfg, NoPorePressure)                                     \
  SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS(Cfg, ThermalPressurization)                              \
  SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS(Cfg, DrainedDilatancy)                                   \
  SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS(Cfg, DilatantThermalPressurization)                      \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, YoffeSTF<Cfg>>>;                    \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, GaussianSTF<Cfg>>>;                 \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, DeltaSTF<Cfg>>>;
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
#undef SEISSOL_INSTANTIATE_SLIP_WEAKENING
#undef SEISSOL_INSTANTIATE_RATE_AND_STATE
#undef SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS

} // namespace seissol::dr::friction_law::gpu
