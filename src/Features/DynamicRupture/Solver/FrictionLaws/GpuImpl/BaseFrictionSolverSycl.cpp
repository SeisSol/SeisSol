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
#include "CoupledTimeSolve.h"
#include "FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "ImposedSlipRates.h"
#include "LinearSlipWeakening.h"
#include "NoFault.h"
#include "SevereVelocityWeakeningLaw.h"
#include "SlipLaw.h"
#include "SourceTimeFunction.h"
#include "ThermalPressurization/NoTP.h"
#include "ThermalPressurization/ThermalPressurization.h"

#include <cstddef>
#include <cstdint>
#include <sycl/sycl.hpp>
#include <utils/logger.h>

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
  args.tpInverseFourierCoefficients = this->devTpInverseFourierCoefficients_;
  args.tpGridPoints = this->devTpGridPoints_;
  args.heatSource = this->devHeatSource_;
  std::copy_n(timeWeights, misc::TimeSteps<Cfg>, args.timeWeights);
  std::copy_n(frictionTime.deltaT.data(), misc::TimeSteps<Cfg>, args.deltaT);
  args.fullUpdateTime = fullUpdateTime;
  args.clock = this->clock_;

  if constexpr (!coupled::Solvable<Cfg, T>) {
    if (this->drParameters_.rsCoupledTimeSolve) {
      static const bool Warned = [] {
        logWarning() << "rstimesolve = 'coupled' does not cover this friction law in this "
                        "configuration (only rate and state without thermal pressurization, in an "
                        "elastic or viscoelastic material, without fused simulations); its faces "
                        "solve the time points of a step one after the other.";
        return true;
      }();
      (void)Warned;
    }
  }
  if constexpr (coupled::Solvable<Cfg, T>) {
    if (this->drParameters_.rsCoupledTimeSolve) {
      // the time points of a step at once (see CoupledTimeSolve.h): the lanes of a point, the
      // points of a face and the faces of a work-group, in this order of the local id; a sub-group
      // holds whole points
      constexpr std::uint32_t Lanes = coupled::lanesFor(misc::TimeSteps<Cfg>);
      constexpr std::uint32_t Points = coupled::pointsOf<Cfg>();
      constexpr std::uint32_t Faces = coupled::facesOf<Cfg>();
      constexpr std::size_t PerFace = static_cast<std::size_t>(Lanes) * Points;
      const std::size_t elements = this->currLayerSize_;
      const std::size_t groups = (elements + Faces - 1) / Faces;
      queue.submit([&](sycl::handler& cgh) {
        // the kernel writes to the local memory through it
        // NOLINTNEXTLINE(misc-const-correctness)
        sycl::local_accessor<real> resampleBuffer(Faces * misc::NumPaddedPoints<Cfg>, cgh);
        cgh.parallel_for(sycl::nd_range<1>{{groups * Faces * PerFace}, {Faces * PerFace}},
                         [=](sycl::nd_item<1> item) {
                           const std::size_t local = item.get_local_id(0);
                           const auto lane = static_cast<std::uint32_t>(local % Lanes);
                           const auto pointIndex =
                               static_cast<std::uint32_t>((local / Lanes) % Points);
                           const std::size_t face = local / PerFace;
                           const std::size_t ltsFace = item.get_group(0) * Faces + face;
                           const coupled::PointLanes<Lanes> lanes(item.get_sub_group());
                           coupled::evaluatePoint<Cfg, T>(
                               *args.data,
                               args,
                               ltsFace,
                               elements,
                               pointIndex,
                               lane,
                               lanes,
                               &resampleBuffer[face * misc::NumPaddedPoints<Cfg>],
                               [&] { item.barrier(sycl::access::fence_space::local_space); });
                         });
      });
      return;
    }
  }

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
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class BaseFrictionSolver<Cfg, NoFault<Cfg>>;                                            \
  template class BaseFrictionSolver<Cfg, LinearSlipWeakeningLaw<Cfg, NoSpecialization<Cfg>>>;      \
  template class BaseFrictionSolver<Cfg, LinearSlipWeakeningLaw<Cfg, BiMaterialFault<Cfg>>>;       \
  template class BaseFrictionSolver<Cfg, LinearSlipWeakeningLaw<Cfg, TPApprox<Cfg>>>;              \
  template class BaseFrictionSolver<Cfg, AgingLaw<Cfg, NoTP<Cfg>>>;                                \
  template class BaseFrictionSolver<Cfg, SlipLaw<Cfg, NoTP<Cfg>>>;                                 \
  template class BaseFrictionSolver<Cfg, FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>;                \
  template class BaseFrictionSolver<Cfg, SevereVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>;              \
  template class BaseFrictionSolver<Cfg, AgingLaw<Cfg, ThermalPressurization<Cfg>>>;               \
  template class BaseFrictionSolver<Cfg, SlipLaw<Cfg, ThermalPressurization<Cfg>>>;                \
  template class BaseFrictionSolver<Cfg,                                                           \
                                    FastVelocityWeakeningLaw<Cfg, ThermalPressurization<Cfg>>>;    \
  template class BaseFrictionSolver<Cfg,                                                           \
                                    SevereVelocityWeakeningLaw<Cfg, ThermalPressurization<Cfg>>>;  \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, YoffeSTF<Cfg>>>;                    \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, GaussianSTF<Cfg>>>;                 \
  template class BaseFrictionSolver<Cfg, ImposedSlipRates<Cfg, DeltaSTF<Cfg>>>;
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::friction_law::gpu
