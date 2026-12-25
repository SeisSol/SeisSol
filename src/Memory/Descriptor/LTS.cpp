// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "LTS.h"

#include "Alignment.h"
#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "GeneratedCode/tensor.h"
#include "IO/Instance/Checkpoint/CheckpointManager.h"
#include "Kernels/Common.h"
#include "Memory/Tree/Layer.h"
#include "Solver/Settings.h"

namespace seissol {

void LTS::addTo(Storage& storage, const SimulationSettings& settings) {
  using namespace initializer;
  LayerMask plasticityMask;
  if (settings.plasticity) {
    plasticityMask = LayerMask(Ghost);
  } else {
    plasticityMask = LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior);
  }
  LayerMask integralMask;
  if (settings.integrate) {
    integralMask = LayerMask(Ghost);
  } else {
    integralMask = LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior);
  }

  storage.add<Dofs>(LayerMask(Ghost), PagesizeHeap, allocationModeWP(AllocationPreset::Dofs));
  storage.add<DofsHalo>(LayerMask(Copy) | LayerMask(Interior),
                        PagesizeHeap,
                        allocationModeWP(AllocationPreset::Dofs));

  // the anelastic unknowns, if any configuration has some
  bool anelastic = false;
  forEachConfig([&](auto cfg) { anelastic |= kernels::size<tensor::Qane<decltype(cfg)>>() > 0; });
  if (anelastic) {
    storage.add<DofsAne>(LayerMask(Ghost), PagesizeHeap, allocationModeWP(AllocationPreset::Dofs));
  } else {
    storage.add<DofsAne>(LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
                         PagesizeHeap,
                         allocationModeWP(AllocationPreset::Dofs));
  }

  storage.add<StepIntegrals>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<AccumulatedIntegrals>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<Derivatives>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<CellInformation>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<SecondaryInformation>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceNeighbors>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<LocalIntegration>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<NeighboringIntegration>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<Coupling>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<CouplingMatrices>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<MaterialData>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<Material>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<Plasticity>(
      plasticityMask, Alignment, allocationModeWP(AllocationPreset::Plasticity), true);
  storage.add<DRMapping>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<BoundaryMapping>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<PStrain>(
      plasticityMask, PagesizeHeap, allocationModeWP(AllocationPreset::PlasticityData));
  storage.add<FaceDisplacements>(LayerMask(Ghost), PagesizeHeap, AllocationMode::HostOnly, true);

  // TODO(David): remove/rename "constant" flag (the data is temporary; and copying it for IO is
  // handled differently)
  storage.add<Buffers>(LayerMask(Ghost) | LayerMask(Copy),
                       PagesizeHeap,
                       allocationModeWP(AllocationPreset::Timebucket),
                       true);
  storage.add<BuffersHalo>(
      LayerMask(Interior), PagesizeHeap, allocationModeWP(AllocationPreset::TimebucketHalo), true);

  storage.add<StepIntegralsDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<AccumulatedIntegralsDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<DerivativesDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceDisplacementsDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<CouplingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceNeighborsDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<DRMappingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<BoundaryMappingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);

  storage.add<EnergyData>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<Integrals>(integralMask, Alignment, allocationModeWP(AllocationPreset::Dofs));

  if constexpr (isDeviceOn()) {
    const auto mode = AllocationMode::DeviceOnly;

    storage.add<IDofsAneScratch>(LayerMask(), Alignment, mode);
    storage.add<DofsExtScratch>(LayerMask(), Alignment, mode);
    storage.add<IntegratedDofsScratch>(LayerMask(), Alignment, mode);
    storage.add<DerivativesScratch>(LayerMask(), Alignment, mode);
    storage.add<NodalAvgDisplacements>(LayerMask(), Alignment, mode);
    storage.add<AnalyticScratch>(LayerMask(), Alignment, AllocationMode::HostDevicePinned);

    storage.add<FlagScratch>(LayerMask(), Alignment, mode);
    storage.add<QStressNodalScratch>(LayerMask(), Alignment, mode);

    storage.add<ZinvExtra>(LayerMask(), Alignment, AllocationMode::HostDevicePinned);
    storage.add<ConfigBoundaryScratch>(LayerMask(), Alignment, mode);
  }
}

void LTS::registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                      Storage& storage,
                                      ConfigId config) {
  manager.registerData<Dofs>("dofs", storage);
  dispatchConfig(config, [&](auto cfg) {
    if constexpr (kernels::size<tensor::Qane<decltype(cfg)>>() > 0) {
      manager.registerData<DofsAne>("dofsAne", storage);
    }
  });
  // check plasticity usage over the layer mask (for now)
  if (storage.info<Plasticity>().mask == initializer::LayerMask(Ghost)) {
    manager.registerData<PStrain>("pstrain", storage);
  }
  // the time integrals of the unknowns, if the output integrates them
  if (storage.info<Integrals>().mask == initializer::LayerMask(Ghost)) {
    manager.registerData<Integrals>("integrals", storage);
  }
}

} // namespace seissol
