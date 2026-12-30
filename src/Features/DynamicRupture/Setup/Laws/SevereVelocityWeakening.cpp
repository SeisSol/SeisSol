// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Setup/Laws/RateAndState.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

namespace seissol::dr::factory {

namespace {

template <typename PorePressureT, typename RegularizationT>
using SevereVelocityWeakeningFactory =
    RateAndStateFactory<seissol::LTSRateAndState,
                        initializer::RateAndStateSevereVelocityInitializer,
                        friction_law_cpu::SevereVelocityWeakeningLaw,
                        friction_law_gpu::SevereVelocityWeakeningLaw,
                        PorePressureT,
                        RegularizationT>;

} // namespace

std::unique_ptr<AbstractFactory> makeSevereVelocityWeakening(const FactoryInput& input) {
  return makePressureAndRegularizationFactory<SevereVelocityWeakeningFactory>(input);
}

} // namespace seissol::dr::factory
