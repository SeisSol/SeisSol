// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/ParametersInitializer.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "WavePropagation/Solver/Solver.h"

#include <vector>

namespace seissol::dr::output {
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
   * @param stateTime the time the stored friction state belongs to, which is the end of the dynamic
   *                  rupture time step that computed it; the stress sources are evaluated there,
   *                  where the friction law evaluated them last, so that the tractions rebuilt
   *                  here are consistent with the state they are rebuilt from
   * @param time the time the output is recorded under
   */
  void calcFaultOutput(seissol::initializer::parameters::OutputType outputType,
                       seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
                       const std::shared_ptr<ReceiverOutputData>& outputData,
                       parallel::runtime::StreamRuntime& runtime,
                       double stateTime,
                       double time = 0.0,
                       double dt = 1.0,
                       double indt = 0.0);

  [[nodiscard]] virtual std::vector<std::size_t> getOutputVariables() const;

  protected:
  LTS::Storage* wpStorage_{nullptr};
  LTS::Backmap* wpBackmap_{nullptr};
  DynamicRupture::Storage* drStorage_{nullptr};
  seissol::geometry::MeshReader* meshReader_{nullptr};
  const seissol::initializer::parameters::DRParameters* drParameters_{nullptr};
  ::seissol::initializer::StorageBackmap<1>* faceToLtsMap_{nullptr};
  real* deviceCopyMemory_{nullptr};

  kernels::Time timeKernel_;

  bool printRSFWarning_{false};

  struct LocalInfo {
    DynamicRupture::Layer* layer{};
    size_t ltsId{};
    int nearestGpIndex{};
    int nearestInternalGpIndex{};
    int gpIndex{};
    int internalGpIndexFused{};

    double time{};
    /// width of the last sub time step of the friction solve, which is the one the stored friction
    /// state belongs to
    double deltaT{};
    bool* printWarning{nullptr};

    std::size_t index{};
    std::size_t faceId{};
    std::size_t fusedIndex{};

    real iniTraction1{};
    real iniTraction2{};

    real transientNormalTraction{};
    real iniNormalTraction{};
    real fluidPressure{};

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

    real faceAlignedValuesPlus
        [tensor::QAtFacePoint::Shape[seissol::multisim::BasisFunctionDimension]]{};
    real faceAlignedValuesMinus
        [tensor::QAtFacePoint::Shape[seissol::multisim::BasisFunctionDimension]]{};

    model::IsotropicWaveSpeeds* waveSpeedsPlus{};
    model::IsotropicWaveSpeeds* waveSpeedsMinus{};

    ReceiverOutputData* state{};
  };

  /**
    Gets the cell data defined by the type StorageT.
    (we cannot just access the storage data structure in case we need to sparsely copy data for the
    onfault receiver output on GPUs)
   */
  template <typename StorageT>
  [[nodiscard]] const std::remove_extent_t<typename StorageT::Type>*
      getCellData(const LocalInfo& local) const {
    const auto devVar = local.state->deviceVariables.find(drStorage_->info<StorageT>().index);
    if (devVar != local.state->deviceVariables.end()) {
      return reinterpret_cast<const std::remove_extent_t<typename StorageT::Type>*>(
          devVar->second->get(local.faceId));
    } else {
      return local.layer->var<StorageT>()[local.ltsId];
    }
  }

  void getDofs(const real*(&derivatives), std::size_t meshId);
  void getNeighborDofs(const real*(&derivatives), std::size_t meshId, std::size_t side);
  /// What the solver needs of a cell's material. Kept for every cell, so
  /// this answers for the far side of a fault on another rank too.
  const typename model::MaterialT::Solver::LocalData& solverLocalData(std::size_t meshId);

  /// The impedance at a receiver's point, formed the way the friction solve
  /// forms it, so that the two cannot answer differently.
  static NodalImpedanceT nodalImpedanceAt(const LocalInfo& local);
  void computeLocalStresses(LocalInfo& local);
  virtual real computeLocalStrength(LocalInfo& local) = 0;
  /**
    d(strength) / d(-sigma_eff), the counterpart of the friction laws' strengthSlope. Only read for
    materials whose impedance couples shear slip to the fault-normal traction; zero means that the
    strength does not follow the normal stress.
   */
  virtual real computeLocalStrengthSlope(LocalInfo& /*local*/) { return 0.0; }
  virtual real computeFluidPressure(LocalInfo& /*local*/) { return 0.0; }
  virtual real computeStateVariable(LocalInfo& /*local*/) { return 0.0; }
  static void updateLocalTractions(LocalInfo& local, real strength, real strengthSlope);
  real computeRuptureVelocity(const Eigen::Matrix<real, 2, 2>& jacobiT2d, const LocalInfo& local);
  virtual void computeSlipRate(LocalInfo& local,
                               const std::array<real, 6>& /*rotatedUpdatedStress*/,
                               const std::array<real, 6>& /*rotatedStress*/,
                               const std::array<double, 3>& /*tangent1*/,
                               const std::array<double, 3>& /*tangent2*/,
                               const std::array<double, 3>& /*strike*/,
                               const std::array<double, 3>& /*dip*/);
  static void computeSlipRate(LocalInfo& local,
                              const std::array<double, 3>& tangent1,
                              const std::array<double, 3>& tangent2,
                              const std::array<double, 3>& strike,
                              const std::array<double, 3>& dip);
  /// Writes a fault plane vector given in the (tangent1, tangent2) frame to the slip rate along
  /// strike and dip.
  static void projectOntoStrikeAndDip(LocalInfo& local,
                                      real alongTangent1,
                                      real alongTangent2,
                                      const std::array<double, 3>& tangent1,
                                      const std::array<double, 3>& tangent2,
                                      const std::array<double, 3>& strike,
                                      const std::array<double, 3>& dip);
  virtual void outputSpecifics(const std::shared_ptr<ReceiverOutputData>& data,
                               const LocalInfo& local,
                               size_t outputSpecifics,
                               size_t receiverIdx) {}
  virtual void adjustRotatedUpdatedStress(std::array<real, 6>& rotatedUpdatedStress,
                                          const std::array<real, 6>& rotatedStress) {}
  virtual void handleNonConvergence(LocalInfo& local) {}
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RECEIVERBASEDOUTPUT_H_
