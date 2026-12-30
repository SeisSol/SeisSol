// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_SLIPWEAKENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_SLIPWEAKENING_H_

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

namespace seissol::dr::factory {

/// What a friction law consists of without nonlinear radiation damping.
struct WithoutDamping {
  template <typename StorageT>
  using Storage = StorageT;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using Host = friction_law_cpu::Undamped<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::Undamped<Cfg>;
};

/// What the nonlinear radiation damping adds to the parts of a friction law.
struct WithDamping {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerms<StorageT, seissol::LTSNonlinearDamping>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerms<InitializerT, initializer::NonlinearDampingInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::NonlinearDamping<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::NonlinearDamping<Cfg>;
};

/**
 * A linear slip weakening law with the pore pressure `PorePressureT` and the damping `DampingT`:
 * the storage `StorageT` and the initializer `InitializerT` of the law itself, its specialization
 * `SpecializationT` on the host and `SpecializationDeviceT` on the device, and its output
 * `OutputT`.
 */
template <typename StorageT,
          typename InitializerT,
          template <typename> typename SpecializationT,
          template <typename> typename SpecializationDeviceT,
          typename OutputT,
          typename PorePressureT,
          typename DampingT>
using SlipWeakeningFactory = LawFactory<
    typename DampingT::template Storage<typename PorePressureT::template Storage<StorageT>>,
    typename DampingT::template Initializer<
        typename PorePressureT::template Initializer<InitializerT>>,
    Bound<friction_law_cpu::LinearSlipWeakeningLaw,
          SpecializationT,
          PorePressureT::template Host,
          DampingT::template Host>::template Type,
    Bound<friction_law_gpu::LinearSlipWeakeningLaw,
          SpecializationDeviceT,
          PorePressureT::template Device,
          DampingT::template Device>::template Type,
    OutputT>;

/// The factory `FactoryT` of a friction law, with nonlinear radiation damping if the parameters
/// turn it on.
template <template <typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeDampingFactory(const FactoryInput& input) {
  if (input.drParameters->isNonlinearDampingOn) {
    return std::make_unique<FactoryT<WithDamping>>(input);
  }
  return std::make_unique<FactoryT<WithoutDamping>>(input);
}

/// The factory `FactoryT` of a friction law, with thermal pressurization and with nonlinear
/// radiation damping if the parameters turn them on.
template <template <typename, typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeTPAndDampingFactory(const FactoryInput& input) {
  if (input.drParameters->isThermalPressureOn) {
    return makeDampingFactory<OpenTerm<FactoryT, WithTP>::template Type>(input);
  }
  return makeDampingFactory<OpenTerm<FactoryT, WithoutPorePressure>::template Type>(input);
}

} // namespace seissol::dr::factory

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_SLIPWEAKENING_H_
