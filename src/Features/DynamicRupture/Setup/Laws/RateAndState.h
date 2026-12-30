// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_RATEANDSTATE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_RATEANDSTATE_H_

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Output/Output.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ViscousFlow.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

namespace seissol::dr::factory {

/// What the dilatancy of the shear zone adds to the parts of a friction law, with a drainage.
struct WithDilatancy {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerms<StorageT, seissol::LTSDilatancy, seissol::LTSDrainage>;
  template <typename InitializerT>
  using Initializer = initializer::InitializerWithTerms<InitializerT,
                                                        initializer::DilatancyInitializer,
                                                        initializer::DrainageInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::DrainedDilatancy<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::DrainedDilatancy<Cfg>;
};

/// What the thermal pressurization and the dilatancy of the shear zone add together.
struct WithTPAndDilatancy {
  template <typename StorageT>
  using Storage =
      seissol::LTSWithTerms<StorageT, seissol::LTSThermalPressurization, seissol::LTSDilatancy>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerms<InitializerT,
                                        initializer::ThermalPressurizationInitializer,
                                        initializer::DilatancyInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::DilatantThermalPressurization<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::DilatantThermalPressurization<Cfg>;
};

/// What a law of rate and state consists of without the regularization after Prakash and Clifton.
struct WithoutRegularization {
  template <typename StorageT>
  using Storage = StorageT;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using Strength = friction_law::ImmediateNormalStress<Cfg>;
};

/// What the regularization after Prakash and Clifton adds to the parts of a law of rate and state.
/// (With slip weakening, it is a specialization of the law, see friction_law::PrakashClifton.)
struct WithRegularization {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerms<StorageT, seissol::LTSRegularizedNormalStress>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerms<InitializerT,
                                        initializer::RegularizedNormalStressInitializer>;
  template <typename Cfg>
  using Strength = friction_law::RegularizedNormalStress<Cfg>;
};

/// What the flow of the shear zone adds to the parts of a law of rate and state. The initializer of
/// the law knows it, as the state variable that the fault starts with depends on it.
struct WithViscousFlow {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerms<StorageT, seissol::LTSViscousFlow>;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using Strength = friction_law::ViscousFlow<Cfg>;
};

/**
 * A law of rate and state with the pore pressure `PorePressureT` and the strength `StrengthT` (see
 * friction_law::RateAndState): the storage `StorageT` and the initializer `InitializerT` of the law
 * itself, and its friction solvers `LawT` on the host and `LawDeviceT` on the device.
 */
template <typename StorageT,
          typename InitializerT,
          template <typename, typename...> typename LawT,
          template <typename, typename...> typename LawDeviceT,
          typename PorePressureT,
          typename StrengthT>
using RateAndStateFactory = LawFactory<
    typename StrengthT::template Storage<typename PorePressureT::template Storage<StorageT>>,
    typename StrengthT::template Initializer<
        typename PorePressureT::template Initializer<InitializerT>>,
    Bound<LawT, PorePressureT::template Host, StrengthT::template Strength>::template Type,
    Bound<LawDeviceT, PorePressureT::template Device, StrengthT::template Strength>::template Type,
    output::RateAndState>;

/// The factory `FactoryT` of a law of rate and state, with the regularization after Prakash and
/// Clifton or with the flow of the shear zone if the parameters turn it on, which they do for one
/// of the two at most.
template <template <typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeStrengthFactory(const FactoryInput& input) {
  if (input.drParameters->isViscousFlowOn) {
    return std::make_unique<FactoryT<WithViscousFlow>>(input);
  }
  if (input.drParameters->isPrakashCliftonOn) {
    return std::make_unique<FactoryT<WithRegularization>>(input);
  }
  return std::make_unique<FactoryT<WithoutRegularization>>(input);
}

/// The factory `FactoryT` of a law of rate and state, with thermal pressurization, with the
/// dilatancy of the shear zone and with what makeStrengthFactory() knows if the parameters turn
/// them on.
template <template <typename, typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makePressureAndStrengthFactory(const FactoryInput& input) {
  const bool isThermalPressureOn = input.drParameters->isThermalPressureOn;
  const bool isDilatancyOn = input.drParameters->isDilatancyOn;
  if (isThermalPressureOn && isDilatancyOn) {
    return makeStrengthFactory<OpenTerm<FactoryT, WithTPAndDilatancy>::template Type>(input);
  }
  if (isThermalPressureOn) {
    return makeStrengthFactory<OpenTerm<FactoryT, WithTP>::template Type>(input);
  }
  if (isDilatancyOn) {
    return makeStrengthFactory<OpenTerm<FactoryT, WithDilatancy>::template Type>(input);
  }
  return makeStrengthFactory<OpenTerm<FactoryT, WithoutPorePressure>::template Type>(input);
}

} // namespace seissol::dr::factory

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWS_RATEANDSTATE_H_
