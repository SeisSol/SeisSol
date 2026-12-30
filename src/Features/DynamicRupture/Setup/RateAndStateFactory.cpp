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
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>
#include <utils/logger.h>

namespace seissol::dr::factory {

namespace {

template <typename TP>
using RateAndStateAgingFactory =
    LawFactory<typename TP::template Storage<seissol::LTSRateAndState>,
               typename TP::template Initializer<initializer::RateAndStateInitializer>,
               Bound<friction_law_cpu::AgingLaw, TP::template Host>::template Type,
               Bound<friction_law_gpu::AgingLaw, TP::template Device>::template Type,
               output::RateAndState>;

template <typename TP>
using RateAndStateSlipFactory =
    LawFactory<typename TP::template Storage<seissol::LTSRateAndState>,
               typename TP::template Initializer<initializer::RateAndStateInitializer>,
               Bound<friction_law_cpu::SlipLaw, TP::template Host>::template Type,
               Bound<friction_law_gpu::SlipLaw, TP::template Device>::template Type,
               output::RateAndState>;

template <typename TP>
using RateAndStateFastVelocityWeakeningFactory = LawFactory<
    typename TP::template Storage<seissol::LTSRateAndStateFastVelocityWeakening>,
    typename TP::template Initializer<initializer::RateAndStateFastVelocityInitializer>,
    Bound<friction_law_cpu::FastVelocityWeakeningLaw, TP::template Host>::template Type,
    Bound<friction_law_gpu::FastVelocityWeakeningLaw, TP::template Device>::template Type,
    output::RateAndState>;

template <typename TP>
using RateAndStateSevereVelocityWeakeningFactory = LawFactory<
    typename TP::template Storage<seissol::LTSRateAndState>,
    typename TP::template Initializer<initializer::RateAndStateSevereVelocityInitializer>,
    Bound<friction_law_cpu::SevereVelocityWeakeningLaw, TP::template Host>::template Type,
    Bound<friction_law_gpu::SevereVelocityWeakeningLaw, TP::template Device>::template Type,
    output::RateAndState>;

} // namespace

std::unique_ptr<AbstractFactory> makeRateAndStateFactory(const FactoryInput& input) {
  switch (input.drParameters->frictionLawType) {
  case misc::FrictionLawType::RateAndStateAgingLaw:
    return makeTPFactory<RateAndStateAgingFactory>(input);
  case misc::FrictionLawType::RateAndStateSlipLaw:
    return makeTPFactory<RateAndStateSlipFactory>(input);
  case misc::FrictionLawType::RateAndStateSevereVelocityWeakening:
    return makeTPFactory<RateAndStateSevereVelocityWeakeningFactory>(input);
  case misc::FrictionLawType::RateAndStateFastVelocityWeakening:
    return makeTPFactory<RateAndStateFastVelocityWeakeningFactory>(input);
  default:
    logError() << "not a law of rate and state";
    return nullptr;
  }
}

} // namespace seissol::dr::factory
