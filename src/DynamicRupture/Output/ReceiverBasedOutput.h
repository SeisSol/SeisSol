// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_

#include "Common/Real.h"
#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Output/ParametersInitializer.h"
#include "DynamicRupture/Output/PickpointSampling.h"
#include "GeneratedCode/tensor.h"
#include "Geometry/MeshReader.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Backmap.h"
#include "Numerical/TimeBasis.h"
#include "Parallel/Runtime/Stream.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::output {
/**
  The output of the on-fault receivers, whatever the configurations of the fault faces.
 */
class ReceiverOutput {
  public:
  virtual ~ReceiverOutput() = default;

  void setLtsData(LTS::Storage& userWpStorage,
                  LTS::Backmap& userWpBackmap,
                  DynamicRupture::Storage& userDrStorage);

  void setMeshReader(seissol::geometry::MeshReader* userMeshReader) {
    meshReader_ = userMeshReader;
  }
  void setFaceToLtsMap(::seissol::initializer::StorageBackmap<1>* map) { faceToLtsMap_ = map; }
  void setDrParameters(const seissol::initializer::parameters::DRParameters* userDrParameters) {
    drParameters_ = userDrParameters;
  }
  /**
   * Evaluates the output points at `time`. The wave field comes from the cells at the fault: for
   * the elementwise output from their degrees of freedom, which belong to `time`; for the on-fault
   * receivers from the time derivatives of the time step that contains `time`. The friction state
   * is interpolated linearly between the start of that step (see keepStepStart()) and its end, as
   * the friction law left it; events of the friction state (e.g. the rupture) count only when they
   * happened by `time`. The stress sources are evaluated at `time`.
   *
   * @param time the time the output belongs to, and is recorded under
   * @param step the time step the time derivatives belong to
   * @param indt the time from the start of that step to `time`
   */
  virtual void
      calcFaultOutput(seissol::initializer::parameters::OutputType outputType,
                      seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                      const std::shared_ptr<ReceiverOutputData>& outputData,
                      parallel::runtime::StreamRuntime& runtime,
                      double time,
                      const numerical::TimeStep& step,
                      double indt) = 0;

  /**
   * Copies the data of the output points from the device to the host, in the order of the stream.
   */
  static void gatherFaultOutput(const std::shared_ptr<ReceiverOutputData>& outputData,
                                parallel::runtime::StreamRuntime& runtime);

  /**
   * Copies only the friction state of the faces from the device to the host, in the order of the
   * stream.
   */
  static void gatherFaultState(const std::shared_ptr<ReceiverOutputData>& outputData,
                               parallel::runtime::StreamRuntime& runtime);

  /**
   * For the host actor: gathers the derivatives (if asked for) and the variables of the faces, and
   * the start of the step from the device clock if given, into a buffer of their own (see
   * ReceiverOutputData::hostQueue) on the stream of the runtime.
   */
  static parallel::runtime::HostActor::Staging
      gatherForHost(const std::shared_ptr<ReceiverOutputData>& outputData,
                    parallel::runtime::StreamRuntime& runtime,
                    bool withDerivatives = true,
                    const double* deviceClock = nullptr);

  /**
   * Keeps the friction state the faces have now as the one at the start of the next time step, for
   * the samples within that step; from the data the output reads (gathered from the device before,
   * or in the storage on the host).
   */
  void keepStepStart(const std::shared_ptr<ReceiverOutputData>& outputData) const;

  /**
   * Evaluates the output points right away, on the host, from data gathered before; for work that
   * already runs in the order of the stream. The times are those of calcFaultOutput().
   */
  virtual void
      evaluateFaultOutput(seissol::initializer::parameters::OutputType outputType,
                          seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                          const std::shared_ptr<ReceiverOutputData>& outputData,
                          double time,
                          const numerical::TimeStep& step,
                          double indt) = 0;

  [[nodiscard]] virtual std::vector<std::size_t> getOutputVariables() const;

  protected:
  LTS::Storage* wpStorage_{nullptr};
  LTS::Backmap* wpBackmap_{nullptr};
  DynamicRupture::Storage* drStorage_{nullptr};
  seissol::geometry::MeshReader* meshReader_{nullptr};
  const seissol::initializer::parameters::DRParameters* drParameters_{nullptr};
  ::seissol::initializer::StorageBackmap<1>* faceToLtsMap_{nullptr};

  bool printRSFWarning_{false};
};

template <typename Derived>
class RateAndStateImpl;

/**
  The output of the on-fault receivers of a friction law `Derived` (CRTP). `Derived` provides
  `computeLocalStrength` and may provide its own versions of the other hooks below; each hook is a
  template of the configuration of the fault face it is evaluated for.
 */
template <typename Derived>
class ReceiverOutputImpl : public ReceiverOutput {
  public:
  void calcFaultOutput(seissol::initializer::parameters::OutputType outputType,
                       seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                       const std::shared_ptr<ReceiverOutputData>& outputData,
                       parallel::runtime::StreamRuntime& runtime,
                       double time,
                       const numerical::TimeStep& step,
                       double indt) override;

  void evaluateFaultOutput(seissol::initializer::parameters::OutputType outputType,
                           seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                           const std::shared_ptr<ReceiverOutputData>& outputData,
                           double time,
                           const numerical::TimeStep& step,
                           double indt) override;

  template <typename Cfg>
  struct LocalInfo {
    using real = Real<Cfg>;

    DynamicRupture::Layer* layer{};
    size_t ltsId{};
    int nearestGpIndex{};
    int nearestInternalGpIndex{};
    int gpIndex{};
    int internalGpIndexFused{};

    double time{};
    /// where the time of the output lies within its time step, from 0 at the start to 1 at the
    /// end; the friction state gets interpolated with it
    double positionInStep{1};
    bool* printWarning{nullptr};

    std::size_t index{};
    std::size_t faceId{};
    std::size_t fusedIndex{};

    real iniTraction1{};
    real iniTraction2{};

    real transientNormalTraction{};
    real iniNormalTraction{};
    /// the pore pressure of a porous medium on the fault, of the waves and of the stress sources
    real transientPorePressure{};
    real iniPorePressure{};
    /// the pore pressure of the shear zone with thermal pressurization, negative like a compression
    real fluidPressure{};

    /// The normal stress that the friction acts on, negative in compression: the total one, of
    /// which the pore pressure of the medium and that of the shear zone take a part (as in the
    /// friction laws).
    [[nodiscard]] real effectiveNormalStress() const {
      return transientNormalTraction + iniNormalTraction + transientPorePressure + iniPorePressure -
             fluidPressure;
    }

    real frictionCoefficient{};
    real stateVariable{};

    real faultNormalVelocity{};

    real faceAlignedStress22{};
    real faceAlignedStress33{};
    real faceAlignedStress12{};
    real faceAlignedStress13{};
    real faceAlignedStress23{};

    real updatedTraction1{};
    real updatedTraction2{};

    real slipRateStrike{};
    real slipRateDip{};
    /// slip rate in the fault-local frame, filled where the friction reconstruction resolves the
    /// slip direction itself instead of inheriting it from the trial traction
    real slipRateTangent1{};
    real slipRateTangent2{};

    real faceAlignedValuesPlus[tensor::QAtPoint<Cfg>::Shape[seissol::multisim::BasisDim<Cfg>]]{};
    real faceAlignedValuesMinus[tensor::QAtPoint<Cfg>::Shape[seissol::multisim::BasisDim<Cfg>]]{};

    model::IsotropicWaveSpeeds* waveSpeedsPlus{};
    model::IsotropicWaveSpeeds* waveSpeedsMinus{};

    ReceiverOutputData* state{};
  };

  /**
    Gets the cell data defined by the type StorageT.
    (we cannot just access the storage data structure in case we need to sparsely copy data for the
    onfault receiver output on GPUs)

    getOutputVariables() has to name every variable that is read here: only those come from the
    device, and only for those is there a state at the start of the step (see stateAt()).
   */
  template <typename StorageT, typename Cfg>
  [[nodiscard]] const std::remove_extent_t<seissol::initializer::StorageType<StorageT, Cfg>>*
      getCellData(const LocalInfo<Cfg>& local) const {
    using ValueT = std::remove_extent_t<seissol::initializer::StorageType<StorageT, Cfg>>;
    const auto devVar = local.state->deviceVariableSets.find(drStorage_->info<StorageT>().index);
    if (devVar != local.state->deviceVariableSets.end()) {
      return reinterpret_cast<const ValueT*>(
          local.state->gatheredVariable(devVar->second, local.faceId));
    } else {
      if (!local.state->deviceVariableSets.empty()) {
        // the host holds what the variable was at some time before
        logError() << "The fault output reads a variable that it does not get from the device:"
                   << drStorage_->info<StorageT>().index;
      }
      return local.layer->template var<StorageT>(Cfg())[local.ltsId];
    }
  }

  /**
   * The cell data of the type StorageT as it was at the start of the time step of the output, laid
   * out as getCellData() gives it at the end; null if none was kept (before the first time step,
   * and for the elementwise output).
   */
  template <typename StorageT, typename Cfg>
  [[nodiscard]] const std::remove_extent_t<seissol::initializer::StorageType<StorageT, Cfg>>*
      getStepStartData(const LocalInfo<Cfg>& local) const {
    using ValueT = std::remove_extent_t<seissol::initializer::StorageType<StorageT, Cfg>>;
    const auto kept = local.state->stepStart.find(drStorage_->info<StorageT>().index);
    if (kept == local.state->stepStart.end() || kept->second.faceBytes == 0) {
      return nullptr;
    }
    return reinterpret_cast<const ValueT*>(kept->second.data.data() +
                                           kept->second.faceBytes * local.faceId);
  }

  /**
   * A part of the friction state that changes continuously (e.g. the slip), at the point `index`
   * and the time of the output: linear between the start and the end of the time step, and exactly
   * the stored state at the end of the step.
   */
  template <typename StorageT, typename Cfg>
  [[nodiscard]] Real<Cfg> stateAt(const LocalInfo<Cfg>& local, std::size_t index) const {
    const Real<Cfg> end = getCellData<StorageT>(local)[index];
    const auto* start = getStepStartData<StorageT>(local);
    if (start == nullptr) {
      return end;
    }
    return stateInStep<Real<Cfg>>(start[index], end, local.positionInStep);
  }

  /**
   * The time of an event of the friction state (e.g. the rupture time) at the point `index`, if it
   * happened by the time of the output; zero, as before any event, otherwise.
   */
  template <typename StorageT, typename Cfg>
  [[nodiscard]] Real<Cfg> eventAt(const LocalInfo<Cfg>& local, std::size_t index) const {
    return eventBy<Real<Cfg>>(getCellData<StorageT>(local)[index], local.time);
  }

  /**
    d(strength) / d(-sigma_eff), the counterpart of the friction laws' strengthSlope. Only read for
    materials whose impedance couples shear slip to the fault-normal traction; zero means that the
    strength does not follow the normal stress.
   */
  template <typename Cfg>
  Real<Cfg> computeLocalStrengthSlope(LocalInfo<Cfg>& /*local*/) {
    return 0.0;
  }
  template <typename Cfg>
  Real<Cfg> computeFluidPressure(LocalInfo<Cfg>& /*local*/) {
    return 0.0;
  }
  template <typename Cfg>
  Real<Cfg> computeStateVariable(LocalInfo<Cfg>& /*local*/) {
    return 0.0;
  }
  template <typename Cfg>
  void computeSlipRate(LocalInfo<Cfg>& local,
                       const std::array<Real<Cfg>, 6>& /*rotatedUpdatedStress*/,
                       const std::array<Real<Cfg>, 6>& /*rotatedStress*/,
                       const std::array<double, 3>& /*tangent1*/,
                       const std::array<double, 3>& /*tangent2*/,
                       const std::array<double, 3>& /*strike*/,
                       const std::array<double, 3>& /*dip*/);
  template <typename Cfg>
  void outputSpecifics(const std::shared_ptr<ReceiverOutputData>& data,
                       const LocalInfo<Cfg>& local,
                       size_t outputSpecifics,
                       size_t receiverIdx) {}
  template <typename Cfg>
  void adjustRotatedUpdatedStress(std::array<Real<Cfg>, 6>& rotatedUpdatedStress,
                                  const std::array<Real<Cfg>, 6>& rotatedStress) {}
  template <typename Cfg>
  void handleNonConvergence(LocalInfo<Cfg>& local) {}

  protected:
  template <typename Cfg>
  void getDofs(const Real<Cfg>*(&derivatives), std::size_t meshId, std::size_t copy);
  template <typename Cfg>
  void getNeighborDofs(const Real<Cfg>*(&derivatives),
                       std::size_t meshId,
                       std::size_t copy,
                       std::size_t side);
  template <typename Cfg>
  void computeLocalStresses(LocalInfo<Cfg>& local);
  /// The tractions after the friction solve, from the strength and its slope by the normal
  /// traction; the friction laws that set the slip rate otherwise provide their own.
  template <typename Cfg>
  static void
      updateLocalTractions(LocalInfo<Cfg>& local, Real<Cfg> strength, Real<Cfg> strengthSlope);
  /// The tractions and the fault-normal velocity that the slip rate (slipRate1, slipRate2) along
  /// (tangent1, tangent2) leaves of the Godunov state.
  template <typename Cfg>
  static void applySlipRate(LocalInfo<Cfg>& local, Real<Cfg> slipRate1, Real<Cfg> slipRate2);
  template <typename Cfg>
  Real<Cfg> computeRuptureVelocity(const Eigen::Matrix<Real<Cfg>, 2, 2>& jacobiT2d,
                                   const LocalInfo<Cfg>& local);
  template <typename Cfg>
  static void computeSlipRate(LocalInfo<Cfg>& local,
                              const std::array<double, 3>& tangent1,
                              const std::array<double, 3>& tangent2,
                              const std::array<double, 3>& strike,
                              const std::array<double, 3>& dip);
  /// Writes a fault plane vector given in the (tangent1, tangent2) frame to the slip rate along
  /// strike and dip.
  template <typename Cfg>
  static void projectOntoStrikeAndDip(LocalInfo<Cfg>& local,
                                      Real<Cfg> alongTangent1,
                                      Real<Cfg> alongTangent2,
                                      const std::array<double, 3>& tangent1,
                                      const std::array<double, 3>& tangent2,
                                      const std::array<double, 3>& strike,
                                      const std::array<double, 3>& dip);

  private:
  // only the CRTP subclass `Derived` constructs this base, directly or through the output of the
  // rate-and-state friction laws in between
  ReceiverOutputImpl() = default;
  friend Derived;
  friend class RateAndStateImpl<Derived>;

  /**
   * The output of one point, for the faces in the configuration `Cfg`; the faces of other
   * configurations are left to the handlers of theirs.
   */
  template <typename Cfg>
  std::function<void(std::size_t)>
      faultOutputHandler(seissol::initializer::parameters::OutputType outputType,
                         seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                         const std::shared_ptr<ReceiverOutputData>& outputData,
                         std::size_t level,
                         double time,
                         const numerical::TimeStep& step,
                         double indt);

  Derived& derived() { return static_cast<Derived&>(*this); }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_
