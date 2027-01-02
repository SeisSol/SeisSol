// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERDETAILS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERDETAILS_H_

#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/GpuImpl/FrictionSolverInterface.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/StrengthFit.h"
#include "GeneratedCode/init.h"

namespace seissol::dr::friction_law::gpu {

/// The memory of the device that a friction solver there needs: a copy of its FrictionLawData, the
/// matrices of the global data, and the tables of the thermal pressurization.
/// allocateAuxiliaryMemory() sets them up.
template <typename Cfg>
class FrictionSolverDetails : public FrictionSolverInterface<Cfg> {
  public:
  using real = Real<Cfg>;

  explicit FrictionSolverDetails(const FrictionLawParameters<Real<Cfg>>& drParameters)
      : FrictionSolverInterface<Cfg>(drParameters) {}

  ~FrictionSolverDetails() override = default;

  void allocateAuxiliaryMemory(GlobalData<Cfg>* globalData) override {
    // call the device module directly here
    {
#ifdef ACL_DEVICE
      data_ = reinterpret_cast<FrictionLawData<Cfg>*>(
          device::DeviceInstance::instance().api().allocGlobMem(sizeof(FrictionLawData<Cfg>)));
#endif
    }

    resampleMatrix_ = globalData->*init::resample<Cfg>::PoolMember;
    devSpaceWeights_ = globalData->*init::quadweights<Cfg>::PoolMember;
    devStrengthFit_ = strengthFit<Cfg>(*globalData,
                                       this->drParameters_.strengthNormalStress,
                                       this->drParameters_.strengthNormalStressWeightExponent);

#ifdef ACL_DEVICE
    // The thermal-pressurization tables are functions of the grid alone, and
    // only the device path reads them -- the CPU friction law holds its own
    // copies. So they are built and uploaded here, alongside this solver's
    // other device memory, rather than travelling through the global
    // matrices. Per solver rather than per process: they live and die with
    // the device allocation they sit next to, and are rebuilt whenever it is.
    // The grid has the tp_gridpoints the kernels loop over.
    const auto upload = [](const auto& source) {
      auto& api = device::DeviceInstance::instance().api();
      const std::size_t bytes = source.data().size() * sizeof(real);
      auto* target = reinterpret_cast<real*>(api.allocGlobMem(bytes));
      // What memory::memcopy does. It is not called here, because this file is part of the library
      // with the code for the device, which is linked without the one that memcopy is in.
      api.copyToAsync(target, source.data().data(), bytes, api.getDefaultStream());
      api.syncDefaultStreamWithHost();
      return target;
    };
    const std::size_t tpGridPoints = this->drParameters_.tpGridPoints;
    devTpGridPoints_ = upload(tp::GridPoints<real>(tpGridPoints));
    devTpInverseFourierCoefficients_ = upload(tp::InverseFourierCoefficients<real>(tpGridPoints));
    devHeatSource_ = upload(tp::GaussianHeatSource<real>(tpGridPoints));
#endif
  }

  protected:
  size_t currLayerSize_{};

  const real* resampleMatrix_{nullptr};
  const real* devSpaceWeights_{nullptr};
  StrengthFit<Cfg> devStrengthFit_{};
  real* devTpInverseFourierCoefficients_{nullptr};
  real* devTpGridPoints_{nullptr};
  real* devHeatSource_{nullptr};

  FrictionLawData<Cfg>* data_{nullptr};
};
} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_FRICTIONSOLVERDETAILS_H_
