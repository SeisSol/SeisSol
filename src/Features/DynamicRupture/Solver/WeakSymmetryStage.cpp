// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryStage.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryRecorder.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <Device/device.h>
#endif

namespace seissol::dr {

namespace {

#ifdef ACL_DEVICE
namespace inner_keys = recording::inner_keys;
#endif

template <typename Cfg>
class WeakSymmetryStage : public solver::DiscretizationStage<Cfg> {
  public:
  using real = Real<Cfg>;

  WeakSymmetryStage(monitoring::FlopCounter& flopCounter,
                    CompoundGlobalData<Cfg> globalData,
                    LTS::Layer& cells,
                    LTSWeakSymmetry::Layer& fields)
      : flopCounter_(flopCounter), metric_(flopCounter.addMetric("weak-symmetry", "WP")),
        cells_(cells), fields_(fields), slots_(cells.var<LTSWeakSymmetry::Slot>()),
        owners_(fields.var<LTSWeakSymmetry::Owner>()),
        amplitudes_(fields.var<LTSWeakSymmetry::Amplitudes>(Cfg())),
        misfits_(fields.var<LTSWeakSymmetry::Misfits>(Cfg())),
        saved_(fields.var<LTSWeakSymmetry::Saved>(Cfg())),
        matrices_(fields.var<LTSWeakSymmetry::Matrices>(Cfg())) {
    startPrediction_.bindGlobals(*globalData.onHost);
    endPrediction_.bindGlobals(*globalData.onHost);
    endVolume_.bindGlobals(*globalData.onHost);
    endCorrection_.bindGlobals(*globalData.onHost);
#ifdef ACL_DEVICE
    startPredictionDevice_.bindGlobals(*globalData.onDevice);
    endPredictionDevice_.bindGlobals(*globalData.onDevice);
    endVolumeDevice_.bindGlobals(*globalData.onDevice);
    endCorrectionDevice_.bindGlobals(*globalData.onDevice);
#endif
  }

  void beforePrediction(std::size_t cell, LTS::Ref<Cfg>& data) override {
    if (slots_[cell] == 0) {
      return;
    }
    const auto place = slots_[cell] - 1;
    auto krnl = startPrediction_;
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.saved = saved_[place];
    krnl.amplitude = amplitudes_[place];
    krnl.stressOfFields = matrices_[place].stressOfFields;
    krnl.execute(owners_[place].side);
  }

  void afterPrediction(std::size_t cell,
                       LTS::Ref<Cfg>& data,
                       double timeStepWidth,
                       real* integrals,
                       real* derivatives) override {
    if (slots_[cell] == 0) {
      return;
    }
    // the faces of the faults take the derivatives, so that the cells next to them keep them
    assert(derivatives != nullptr);
    const auto place = slots_[cell] - 1;
    auto krnl = endPrediction_;
    setPowers(krnl, timeStepWidth);
    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      krnl.dQ(i) = derivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
    krnl.I = integrals;
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.saved = saved_[place];
    krnl.amplitude = amplitudes_[place];
    krnl.misfit = misfits_[place];
    krnl.forFaces = LTSWeakSymmetry::amplitudesBehind<Cfg>(derivatives);
    krnl.stressOfFields = matrices_[place].stressOfFields;
    krnl.strainForFields = matrices_[place].strainForFields;
    krnl.velocityForFields = matrices_[place].velocityForFields;
    krnl.execute(owners_[place].side);
  }

  void afterLocalIntegral(std::size_t cell, LTS::Ref<Cfg>& data, double timeStepWidth) override {
    if (slots_[cell] == 0) {
      return;
    }
    const auto place = slots_[cell] - 1;
    auto krnl = endVolume_;
    krnl.timeStep = timeStepWidth;
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.saved = saved_[place];
    krnl.amplitude = amplitudes_[place];
    krnl.misfit = misfits_[place];
    krnl.strainForFields = matrices_[place].strainForFields;
    krnl.velocityOfForce = matrices_[place].velocityOfForce;
    krnl.execute(owners_[place].side);
  }

  void beforeNeighborIntegral(std::size_t cell, LTS::Ref<Cfg>& data) override {
    if (slots_[cell] == 0) {
      return;
    }
    weakSymmetry::kernel::startCorrection<Cfg> krnl;
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.saved = saved_[slots_[cell] - 1];
    krnl.execute();
  }

  std::size_t correctCell(std::size_t cell, LTS::Ref<Cfg>& data) override {
    if (slots_[cell] == 0) {
      return 0;
    }
    const auto place = slots_[cell] - 1;
    const auto& face = data.template get<LTS::DRMapping>()[owners_[place].side];
    auto krnl = endCorrection_;
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.saved = saved_[place];
    krnl.amplitude = amplitudes_[place];
    krnl.misfit = misfits_[place];
    krnl.imposed = face.godunov;
    krnl.strainForFields = matrices_[place].strainForFields;
    krnl.imposedForFields = matrices_[place].imposedForFields;
    krnl.solve = matrices_[place].solve;
    krnl.execute(face.side, face.faceRelation);
    return 1;
  }

  void
      beforePredictionDevice(SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) override {
#ifdef ACL_DEVICE
    forEachSide(runtime, startPredictionDevice_, [](auto& krnl, const auto& data) {
      krnl.Q = data(inner_keys::Wp::Id::Dofs);
      krnl.saved = data(WeakSymmetryBatches::Saved);
      krnl.amplitude = constant(data(WeakSymmetryBatches::Amplitudes));
      krnl.stressOfFields = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_stressOfFields = SEISSOL_OFFSET(CellMatrices, stressOfFields);
    });
#endif
  }

  void afterPredictionDevice(SEISSOL_GPU_PARAM double timeStepWidth,
                             SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) override {
#ifdef ACL_DEVICE
    forEachSide(runtime, endPredictionDevice_, [&](auto& krnl, const auto& data) {
      setPowers(krnl, timeStepWidth);
      for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
        krnl.dQ(i) = data(inner_keys::Wp::Id::Derivatives);
        krnl.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
      }
      krnl.I = data(inner_keys::Wp::Id::Idofs);
      krnl.Q = data(inner_keys::Wp::Id::Dofs);
      krnl.saved = constant(data(WeakSymmetryBatches::Saved));
      krnl.amplitude = constant(data(WeakSymmetryBatches::Amplitudes));
      krnl.misfit = data(WeakSymmetryBatches::Misfits);
      krnl.forFaces = data(inner_keys::Wp::Id::Derivatives);
      krnl.extraOffset_forFaces = kernels::SolverOf<Cfg>::DerivativesSize;
      krnl.stressOfFields = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_stressOfFields = SEISSOL_OFFSET(CellMatrices, stressOfFields);
      krnl.strainForFields = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_strainForFields = SEISSOL_OFFSET(CellMatrices, strainForFields);
      krnl.velocityForFields = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_velocityForFields = SEISSOL_OFFSET(CellMatrices, velocityForFields);
    });
#endif
  }

  void afterLocalIntegralDevice(
      SEISSOL_GPU_PARAM double timeStepWidth,
      SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) override {
#ifdef ACL_DEVICE
    forEachSide(runtime, endVolumeDevice_, [&](auto& krnl, const auto& data) {
      krnl.timeStep = timeStepWidth;
      krnl.Q = data(inner_keys::Wp::Id::Dofs);
      krnl.saved = data(WeakSymmetryBatches::Saved);
      krnl.amplitude = constant(data(WeakSymmetryBatches::Amplitudes));
      krnl.misfit = data(WeakSymmetryBatches::Misfits);
      krnl.strainForFields = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_strainForFields = SEISSOL_OFFSET(CellMatrices, strainForFields);
      krnl.velocityOfForce = constant(data(WeakSymmetryBatches::Matrices));
      krnl.extraOffset_velocityOfForce = SEISSOL_OFFSET(CellMatrices, velocityOfForce);
    });
#endif
  }

  void beforeNeighborIntegralDevice(
      SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) override {
#ifdef ACL_DEVICE
    forEachSide(runtime,
                weakSymmetry::kernel::gpu_startCorrection<Cfg>(),
                [](auto& krnl, const auto& data) {
                  krnl.Q = constant(data(inner_keys::Wp::Id::Dofs));
                  krnl.saved = data(WeakSymmetryBatches::Saved);
                });
#endif
  }

  void correctDevice(const solver::StepParams& /*params*/,
                     bool /*recurring*/,
                     SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) override {
#ifdef ACL_DEVICE
    // (the same for every time step)
    runtime.runGraph(
        initializer::GraphKey(ComputeGraphType::WeakSymmetry),
        cells_,
        [&](parallel::runtime::StreamRuntime& graphRuntime) {
          forEachBatch(
              graphRuntime,
              endCorrectionDevice_,
              Cell::NumFaces * misc::NumFaceRelations,
              [](std::size_t batch) {
                return recording::ConditionalKey(*WeakSymmetryBatches::Correction,
                                                 batch % Cell::NumFaces,
                                                 batch / Cell::NumFaces);
              },
              [&](auto& krnl, const auto& data) {
                krnl.Q = constant(data(inner_keys::Wp::Id::Dofs));
                krnl.saved = data(WeakSymmetryBatches::Saved);
                krnl.amplitude = data(WeakSymmetryBatches::Amplitudes);
                krnl.misfit = data(WeakSymmetryBatches::Misfits);
                krnl.imposed = constant(data(inner_keys::Wp::Id::Godunov));
                const auto matrices = constant(data(WeakSymmetryBatches::Matrices));
                krnl.strainForFields = matrices;
                krnl.extraOffset_strainForFields = SEISSOL_OFFSET(CellMatrices, strainForFields);
                krnl.imposedForFields = matrices;
                krnl.extraOffset_imposedForFields = SEISSOL_OFFSET(CellMatrices, imposedForFields);
                krnl.solve = matrices;
                krnl.extraOffset_solve = SEISSOL_OFFSET(CellMatrices, solve);
              },
              [](auto& krnl, std::size_t batch) {
                krnl.execute(batch % Cell::NumFaces, batch / Cell::NumFaces);
              });
        },
        true);
#endif
  }

  void countPrediction() override { flopCounter_.incrementMetric(metric_, estimates().prediction); }

  void countCorrection() override { flopCounter_.incrementMetric(metric_, estimates().correction); }

  private:
  using CellMatrices = LTSWeakSymmetry::CellMatrices<Cfg>;

  /// The work on all cells in a step.
  struct Estimates {
    PerformanceEstimate prediction;
    PerformanceEstimate correction;
  };

  /// (Counted in the first step, once the faces of the faults are set up.)
  const Estimates& estimates() {
    if (!estimates_.has_value()) {
      auto& all = estimates_.emplace();
      const auto* faces = cells_.var<LTS::DRMapping>(Cfg());
      for (std::size_t place = 0; place < fields_.size(); ++place) {
        const auto side = owners_[place].side;
        const auto& face = faces[owners_[place].cell][side];
        all.prediction +=
            SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::startPrediction<Cfg>,
                                    weakSymmetry::kernel::gpu_startPrediction<Cfg>)(side);
        all.prediction +=
            SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::endPrediction<Cfg>,
                                    weakSymmetry::kernel::gpu_endPrediction<Cfg>)(side);
        all.prediction += SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::endVolume<Cfg>,
                                                  weakSymmetry::kernel::gpu_endVolume<Cfg>)(side);
        all.correction += SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::startCorrection<Cfg>,
                                                  weakSymmetry::kernel::gpu_startCorrection<Cfg>)();
        all.correction += SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::endCorrection<Cfg>,
                                                  weakSymmetry::kernel::gpu_endCorrection<Cfg>)(
            face.side, face.faceRelation);
      }
    }
    return estimates_.value();
  }

  /// The factors of the derivatives in the time integral of the predictor over the time step, and
  /// in the change that it makes.
  template <typename KernelT>
  static void setPowers(KernelT& krnl, double timeStepWidth) {
    const auto timeBasis = kernels::timeBasis<Cfg>();
    const auto integral = timeBasis.integrate(0, timeStepWidth, timeStepWidth);
    const auto atEnd = timeBasis.point(timeStepWidth, timeStepWidth);
    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      krnl.integralPower(i) = integral[i];
      if (i > 0) {
        krnl.changePower(i) = atEnd[i];
      }
    }
  }

#ifdef ACL_DEVICE
  static const real** constant(real** pointers) { return const_cast<const real**>(pointers); }

  /// Runs the kernel `prototype` for the batches `keyOf(i)`, i below `count`, that have cells, all
  /// at once: `bind` gives it their data, `execute` picks its variant.
  template <typename KernelT, typename KeyT, typename BindT, typename ExecuteT>
  void forEachBatch(parallel::runtime::StreamRuntime& runtime,
                    const KernelT& prototype,
                    std::size_t count,
                    const KeyT& keyOf,
                    const BindT& bind,
                    const ExecuteT& execute) {
    auto& table = cells_.getConditionalTable();
    runtime.envMany(
        count,
        [&](void* stream, std::size_t batch) {
          auto& entry = table[keyOf(batch)];
          const auto data = [&](auto id) {
            return entry.template get<real*>(id)->getDeviceDataPtr();
          };
          auto krnl = prototype;
          krnl.numElements = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
          std::invoke(bind, krnl, data);
          auto* memory = device_.api().allocMemAsync(
              KernelT::TmpMaxMemRequiredInBytes * krnl.numElements, stream);
          krnl.linearAllocator.initialize(reinterpret_cast<real*>(memory));
          krnl.streamPtr = stream;
          std::invoke(execute, krnl, batch);
          device_.api().freeMemAsync(memory, stream);
        },
        [&](std::size_t batch) { return table.contains(keyOf(batch)); });
  }

  /// As forEachBatch(), for the cells by the side that has the fields.
  template <typename KernelT, typename BindT>
  void forEachSide(parallel::runtime::StreamRuntime& runtime,
                   const KernelT& prototype,
                   const BindT& bind) {
    forEachBatch(
        runtime,
        prototype,
        Cell::NumFaces,
        [](std::size_t side) {
          return recording::ConditionalKey(*WeakSymmetryBatches::Prediction, side);
        },
        bind,
        [](auto& krnl, std::size_t side) {
          if constexpr (requires { krnl.execute(side); }) {
            krnl.execute(side);
          } else {
            krnl.execute();
          }
        });
  }

  weakSymmetry::kernel::gpu_startPrediction<Cfg> startPredictionDevice_;
  weakSymmetry::kernel::gpu_endPrediction<Cfg> endPredictionDevice_;
  weakSymmetry::kernel::gpu_endVolume<Cfg> endVolumeDevice_;
  weakSymmetry::kernel::gpu_endCorrection<Cfg> endCorrectionDevice_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif

  monitoring::FlopCounter& flopCounter_;
  std::size_t metric_;
  std::optional<Estimates> estimates_;

  LTS::Layer& cells_;
  LTSWeakSymmetry::Layer& fields_;
  const std::uint32_t* slots_;
  // by the place that the slots give
  const LTSWeakSymmetry::CellSide* owners_;
  LTSWeakSymmetry::AmplitudeArray<Cfg>* amplitudes_;
  LTSWeakSymmetry::MisfitArray<Cfg>* misfits_;
  LTSWeakSymmetry::SavedArray<Cfg>* saved_;
  const CellMatrices* matrices_;

  weakSymmetry::kernel::startPrediction<Cfg> startPrediction_;
  weakSymmetry::kernel::endPrediction<Cfg> endPrediction_;
  weakSymmetry::kernel::endVolume<Cfg> endVolume_;
  weakSymmetry::kernel::endCorrection<Cfg> endCorrection_;
};

} // namespace

template <typename Cfg>
std::unique_ptr<solver::CellStageBase> makeWeakSymmetryStage(monitoring::FlopCounter& flopCounter,
                                                             CompoundGlobalData<Cfg> globalData,
                                                             LTS::Layer& cells,
                                                             LTSWeakSymmetry::Layer& fields) {
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    return std::make_unique<WeakSymmetryStage<Cfg>>(flopCounter, globalData, cells, fields);
  } else {
    return nullptr;
  }
}

template <typename Cfg>
void predictionShift(const CompoundGlobalData<Cfg>& globalData,
                     LTSWeakSymmetry::Layer& fields,
                     std::size_t place,
                     const Real<Cfg>* amplitudes,
                     Real<Cfg>* shift) {
  std::fill_n(shift, tensor::Q<Cfg>::size(), 0);
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    alignas(Alignment) LTSWeakSymmetry::SavedArray<Cfg> saved{};
    weakSymmetry::kernel::startPrediction<Cfg> krnl;
    krnl.bindGlobals(*globalData.onHost);
    krnl.Q = shift;
    krnl.saved = saved;
    krnl.amplitude = amplitudes;
    krnl.stressOfFields = fields.var<LTSWeakSymmetry::Matrices>(Cfg())[place].stressOfFields;
    krnl.execute(fields.var<LTSWeakSymmetry::Owner>()[place].side);
  }
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template std::unique_ptr<solver::CellStageBase> makeWeakSymmetryStage<Cfg>(                      \
      monitoring::FlopCounter&, CompoundGlobalData<Cfg>, LTS::Layer&, LTSWeakSymmetry::Layer&);    \
  template void predictionShift<Cfg>(const CompoundGlobalData<Cfg>&,                               \
                                     LTSWeakSymmetry::Layer&,                                      \
                                     std::size_t,                                                  \
                                     const Real<Cfg>*,                                             \
                                     Real<Cfg>*);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr
