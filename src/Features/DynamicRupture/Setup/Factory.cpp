// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Factory.h"

#include "Core/Data/DataReader.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/Output.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>

namespace seissol::dr::factory {

namespace {

using NoFaultFactory = LawFactory<seissol::DynamicRupture,
                                  initializer::NoFaultInitializer,
                                  friction_law_cpu::NoFault,
                                  friction_law_gpu::NoFault,
                                  output::NoFault>;

using ImposedSlipRatesYoffeFactory =
    LawFactory<seissol::LTSImposedSlipRatesYoffe,
               initializer::ImposedSlipRatesYoffeInitializer,
               Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::YoffeSTF>::Type,
               Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::YoffeSTF>::Type,
               output::ImposedSlipRates>;

using ImposedSlipRatesGaussianFactory =
    LawFactory<seissol::LTSImposedSlipRatesGaussian,
               initializer::ImposedSlipRatesGaussianInitializer,
               Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::GaussianSTF>::Type,
               Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::GaussianSTF>::Type,
               output::ImposedSlipRates>;

using ImposedSlipRatesDeltaFactory =
    LawFactory<seissol::LTSImposedSlipRatesDelta,
               initializer::ImposedSlipRatesDeltaInitializer,
               Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::DeltaSTF>::Type,
               Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::DeltaSTF>::Type,
               output::ImposedSlipRates>;

/// the factory of the friction law of the parameters
std::unique_ptr<AbstractFactory> makeFactory(const FactoryInput& input) {
  switch (input.drParameters->frictionLawType) {
  case misc::FrictionLawType::NoFault:
    return std::make_unique<NoFaultFactory>(input);
  case misc::FrictionLawType::ImposedSlipRatesYoffe:
    return std::make_unique<ImposedSlipRatesYoffeFactory>(input);
  case misc::FrictionLawType::ImposedSlipRatesGaussian:
    return std::make_unique<ImposedSlipRatesGaussianFactory>(input);
  case misc::FrictionLawType::ImposedSlipRatesDelta:
    return std::make_unique<ImposedSlipRatesDeltaFactory>(input);
  case misc::FrictionLawType::LinearSlipWeakening:
    return makeLinearSlipWeakening(input);
  case misc::FrictionLawType::LinearSlipWeakeningTPApprox:
    return makeLinearSlipWeakeningTPApprox(input);
  case misc::FrictionLawType::RateAndStateAgingLaw:
    return makeAgingLaw(input);
  case misc::FrictionLawType::RateAndStateSlipLaw:
    return makeSlipLaw(input);
  case misc::FrictionLawType::RateAndStateSevereVelocityWeakening:
    return makeSevereVelocityWeakening(input);
  case misc::FrictionLawType::RateAndStateFastVelocityWeakening:
    return makeFastVelocityWeakening(input);
  case misc::FrictionLawType::RateAndStateAgingNucleation:
    logError() << "friction law 101 currently disabled";
    return nullptr;
  default:
    logError() << "unknown friction law";
    return nullptr;
  }
}

} // namespace

DynamicRuptureTuple AbstractFactory::produce() {
  auto parts = solver();
  return {.storage = std::move(parts.storage),
          .initializer = initializer(),
          .frictionLaw = std::move(parts.frictionLaw),
          .frictionLawDevice = std::move(parts.frictionLawDevice),
          .output = output()};
}

std::unique_ptr<AbstractFactory>
    getFactory(const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
               const initializer::FaultMesh& faultMesh,
               const data::ModelLoader& models) {
  return makeFactory({.drParameters = drParameters, .faultMesh = faultMesh, .models = models});
}

std::unique_ptr<AbstractFactory> getFactory(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters) {
  return makeFactory({.drParameters = drParameters, .faultMesh = std::nullopt, .models = {}});
}

} // namespace seissol::dr::factory
