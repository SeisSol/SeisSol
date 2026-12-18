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
#include "CoupledTimeSolve.h"
#include "FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "ImposedSlipRates.h"
#include "LinearSlipWeakening.h"
#include "NoFault.h"
#include "SevereVelocityWeakeningLaw.h"
#include "SlipLaw.h"
#include "SourceTimeFunction.h"
#include "ThermalPressurization/NoTP.h"
#include "ThermalPressurization/ThermalPressurization.h"

#include <cstddef>

#ifdef __HIP__
#include "hip/hip_runtime.h"
#endif

namespace seissol::dr::friction_law::gpu {

namespace {

// as many faces as fit into `maxmult` threads, at least one: on NVIDIA GPUs, a block of at most
// eight warps leaves each of the four schedulers of a multiprocessor at most four warps of two
// blocks, i.e. 128 registers per thread (with nine warps, it would be five warps and 96 registers)
constexpr std::size_t safeblockMultiple(std::size_t block, std::size_t maxmult) {
  const auto fitting = maxmult / block;
  if (fitting == 0) {
    return 1;
  } else {
    return fitting;
  }
}

constexpr std::size_t BlockTargetsize = 256;
template <typename Cfg>
constexpr std::size_t PaddedMultiple =
    safeblockMultiple(seissol::dr::misc::NumPaddedPoints<Cfg>, BlockTargetsize);

// two blocks per multiprocessor where a block has at most BlockTargetsize threads (128 registers)
// and the values are single precision; otherwise (many fused simulations, double precision, which
// spills already at 128 registers) one
template <typename Cfg>
constexpr int MinBlocksPerMultiprocessor =
    (PaddedMultiple<Cfg> * seissol::dr::misc::NumPaddedPoints<Cfg> <= BlockTargetsize &&
     sizeof(Real<Cfg>) <= 4)
        ? 2
        : 1;

// the most threads a block of CUDA and HIP may have
constexpr std::size_t MaxBlockSize = 1024;

// __grid_constant__ needs sm_70 or higher
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 700
#define SEISSOL_GRID_CONSTANT __grid_constant__
#else
#define SEISSOL_GRID_CONSTANT
#endif

template <typename Cfg, typename T>
// MinBlocksPerMultiprocessor blocks per multiprocessor: with the pointers of the layer in the
// constant memory, nvcc keeps more values in registers (156 per thread for the fast velocity
// weakening law) and would leave room for a single block. HIP reads the second bound as a minimum
// of waves per execution unit, which at 2 does not limit the registers of the kernel in practice.
__launch_bounds__(PaddedMultiple<Cfg>* seissol::dr::misc::NumPaddedPoints<Cfg>,
                  MinBlocksPerMultiprocessor<Cfg>) __global__
    void flkernelwrapper(const std::size_t elements,
                         const SEISSOL_GRID_CONSTANT FrictionLawArgs<Cfg> args,
                         const SEISSOL_GRID_CONSTANT FrictionLawData<Cfg> data) {
  FrictionLawContext<Cfg> ctx{};

  // the pointers of the layer as an argument of the kernel, i.e. in its constant memory: read
  // through args.data, from global memory, every store of the law might change them for the
  // compiler, and each access to an array would load its pointer again, in a chain with the value
  // behind it
  ctx.data = &data;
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

template <typename Cfg>
constexpr std::uint32_t CoupledLanes = coupled::lanesFor(seissol::dr::misc::TimeSteps<Cfg>);

template <typename Cfg>
constexpr std::uint32_t CoupledThreads =
    coupled::facesOf<Cfg>() * CoupledLanes<Cfg> * coupled::pointsOf<Cfg>();

// the time points of a step at once (see CoupledTimeSolve.h): the lanes of a point in x, the points
// of a face in y, the faces of the block in z
template <typename Cfg, typename T>
__launch_bounds__(CoupledThreads<Cfg>) __global__
    void flkernelcoupled(const std::size_t elements,
                         const SEISSOL_GRID_CONSTANT FrictionLawArgs<Cfg> args,
                         const SEISSOL_GRID_CONSTANT FrictionLawData<Cfg> data) {
  __shared__ Real<Cfg> resampleBuffer[coupled::facesOf<Cfg>()]
                                     [seissol::dr::misc::NumPaddedPoints<Cfg>];
  const std::size_t ltsFace = blockIdx.x * coupled::facesOf<Cfg>() + threadIdx.z;
  const coupled::PointLanes<CoupledLanes<Cfg>> lanes{};
  coupled::evaluatePoint<Cfg, T>(data,
                                 args,
                                 ltsFace,
                                 elements,
                                 threadIdx.y,
                                 threadIdx.x,
                                 lanes,
                                 resampleBuffer[threadIdx.z],
                                 [] { __syncthreads(); });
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
      constexpr std::size_t Faces = coupled::facesOf<Cfg>();
      const dim3 coupledBlock(CoupledLanes<Cfg>, coupled::pointsOf<Cfg>(), Faces);
      const dim3 coupledGrid((this->currLayerSize_ + Faces - 1) / Faces);
      flkernelcoupled<Cfg, T>
          <<<coupledGrid, coupledBlock, 0, stream>>>(this->currLayerSize_, args, this->dataHost_);
      return;
    }
  }

  flkernelwrapper<Cfg, T><<<grid, block, 0, stream>>>(this->currLayerSize_, args, this->dataHost_);
}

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
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::friction_law::gpu
