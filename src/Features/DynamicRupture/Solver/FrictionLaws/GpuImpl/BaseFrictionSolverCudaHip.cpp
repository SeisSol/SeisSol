// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AgingLaw.h"
#include "BaseFrictionSolver.h"
#include "Config.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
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

#ifdef __HIP__
#include "hip/hip_runtime.h"
#endif

namespace seissol::dr::friction_law::gpu {

namespace {

constexpr std::size_t safeblockMultiple(std::size_t block, std::size_t maxmult) {
  const auto unsafe = (maxmult + block - 1) / block;
  if (unsafe == 0) {
    return 1;
  } else {
    return unsafe;
  }
}

constexpr std::size_t BlockTargetsize = 256;
template <typename Cfg>
constexpr std::size_t PaddedMultiple =
    safeblockMultiple(seissol::dr::misc::NumPaddedPoints<Cfg>, BlockTargetsize);

// the most threads a block of CUDA and HIP may have
constexpr std::size_t MaxBlockSize = 1024;

// __grid_constant__ needs sm_70 or higher
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 700
#define SEISSOL_GRID_CONSTANT __grid_constant__
#else
#define SEISSOL_GRID_CONSTANT
#endif

template <typename Cfg, typename T>
__launch_bounds__(PaddedMultiple<Cfg>* seissol::dr::misc::NumPaddedPoints<Cfg>) __global__
    void flkernelwrapper(const std::size_t elements,
                         const SEISSOL_GRID_CONSTANT FrictionLawArgs<Cfg> args) {
  FrictionLawContext<Cfg> ctx{};

  ctx.data = args.data;
  ctx.args = &args;
  ctx.fullUpdateTime =
      args.clock != nullptr ? static_cast<Real<Cfg>>(*args.clock) : args.fullUpdateTime;

  __shared__ Real<Cfg> shm[PaddedMultiple<Cfg> * seissol::dr::misc::NumPaddedPoints<Cfg>];
  ctx.sharedMemory = &shm[threadIdx.z * seissol::dr::misc::NumPaddedPoints<Cfg>];
  // ctx.item = nullptr;

  ctx.ltsFace = blockIdx.x * PaddedMultiple<Cfg> + threadIdx.z;
  ctx.pointIndex = threadIdx.x + threadIdx.y * Cfg::NumSimulations;

  if (ctx.ltsFace < elements) {
    seissol::dr::friction_law::gpu::BaseFrictionSolver<Cfg, T>::evaluatePoint(ctx);
  }
}
} // namespace

template <typename Cfg, typename T>
void BaseFrictionSolver<Cfg, T>::evaluateKernel(seissol::parallel::runtime::StreamRuntime& runtime,
                                                double fullUpdateTime,
                                                const double* timeWeights,
                                                const FrictionSolver::FrictionTime& frictionTime) {
#ifdef __CUDACC__
  using StreamT = cudaStream_t;
#endif
#ifdef __HIP__
  using StreamT = hipStream_t;
#endif
  // A block holds whole faces, all points of all fused simulations, as the points of a face meet in
  // the shared memory of its block (resample). With many points (high order, many fused
  // simulations), a face would need more threads than a block can have.
  static_assert(PaddedMultiple<Cfg> * misc::NumPaddedPoints<Cfg> <= MaxBlockSize,
                "The points of a fault face, of all fused simulations, need more threads than a "
                "block can have; use fewer fused simulations or a lower order.");
  auto stream = reinterpret_cast<StreamT>(runtime.stream());
  dim3 block(Cfg::NumSimulations, misc::NumPaddedPointsSingleSim<Cfg>, PaddedMultiple<Cfg>);
  dim3 grid((this->currLayerSize_ + PaddedMultiple<Cfg> - 1) / PaddedMultiple<Cfg>);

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

  flkernelwrapper<Cfg, T><<<grid, block, 0, stream>>>(this->currLayerSize_, args);
}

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
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE
#undef SEISSOL_INSTANTIATE_SLIP_WEAKENING
#undef SEISSOL_INSTANTIATE_RATE_AND_STATE
#undef SEISSOL_INSTANTIATE_RATE_AND_STATE_LAWS

} // namespace seissol::dr::friction_law::gpu
