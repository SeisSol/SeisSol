// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/Output.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>
#include <utils/logger.h>

namespace seissol::dr::factory {

namespace {

/**
 * A law of rate and state with the pore pressure `PorePressureT` and the regularization
 * `RegularizationT`: the storage `StorageT` and the initializer `InitializerT` of the law itself,
 * and its friction solvers `LawT` on the host and `LawDeviceT` on the device.
 */
template <typename StorageT,
          typename InitializerT,
          template <typename, typename...> typename LawT,
          template <typename, typename...> typename LawDeviceT,
          typename PorePressureT,
          typename RegularizationT>
using RateAndStateFactory = LawFactory<
    typename RegularizationT::template Storage<typename PorePressureT::template Storage<StorageT>>,
    typename RegularizationT::template Initializer<
        typename PorePressureT::template Initializer<InitializerT>>,
    Bound<LawT, PorePressureT::template Host, RegularizationT::template NormalStress>::
        template Type,
    Bound<LawDeviceT, PorePressureT::template Device, RegularizationT::template NormalStress>::
        template Type,
    output::RateAndState>;

template <typename PorePressureT, typename RegularizationT>
using RateAndStateAgingFactory = RateAndStateFactory<seissol::LTSRateAndState,
                                                     initializer::RateAndStateInitializer,
                                                     friction_law_cpu::AgingLaw,
                                                     friction_law_gpu::AgingLaw,
                                                     PorePressureT,
                                                     RegularizationT>;

template <typename PorePressureT, typename RegularizationT>
using RateAndStateSlipFactory = RateAndStateFactory<seissol::LTSRateAndState,
                                                    initializer::RateAndStateInitializer,
                                                    friction_law_cpu::SlipLaw,
                                                    friction_law_gpu::SlipLaw,
                                                    PorePressureT,
                                                    RegularizationT>;

template <typename PorePressureT, typename RegularizationT>
using RateAndStateFastVelocityWeakeningFactory =
    RateAndStateFactory<seissol::LTSRateAndStateFastVelocityWeakening,
                        initializer::RateAndStateFastVelocityInitializer,
                        friction_law_cpu::FastVelocityWeakeningLaw,
                        friction_law_gpu::FastVelocityWeakeningLaw,
                        PorePressureT,
                        RegularizationT>;

template <typename PorePressureT, typename RegularizationT>
using RateAndStateSevereVelocityWeakeningFactory =
    RateAndStateFactory<seissol::LTSRateAndState,
                        initializer::RateAndStateSevereVelocityInitializer,
                        friction_law_cpu::SevereVelocityWeakeningLaw,
                        friction_law_gpu::SevereVelocityWeakeningLaw,
                        PorePressureT,
                        RegularizationT>;

} // namespace

std::unique_ptr<AbstractFactory> makeRateAndStateFactory(const FactoryInput& input) {
  switch (input.drParameters->frictionLawType) {
  case misc::FrictionLawType::RateAndStateAgingLaw:
    return makePressureAndRegularizationFactory<RateAndStateAgingFactory>(input);
  case misc::FrictionLawType::RateAndStateSlipLaw:
    return makePressureAndRegularizationFactory<RateAndStateSlipFactory>(input);
  case misc::FrictionLawType::RateAndStateSevereVelocityWeakening:
    return makePressureAndRegularizationFactory<RateAndStateSevereVelocityWeakeningFactory>(input);
  case misc::FrictionLawType::RateAndStateFastVelocityWeakening:
    return makePressureAndRegularizationFactory<RateAndStateFastVelocityWeakeningFactory>(input);
  default:
    logError() << "not a law of rate and state";
    return nullptr;
  }
}

} // namespace seissol::dr::factory
