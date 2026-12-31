// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Factory.h"

#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/FrictionSolver.h"
#include "DynamicRupture/FrictionLaws/SlipRateScript.h"
#include "DynamicRupture/Misc.h"
#include "Expr/Program.h"
#include "FrictionLaws/FrictionLaws.h"
#include "Initializer/Initializers.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Output/Output.h"
#include "Physics/ScriptDomain.h"
#include "SeisSol.h"

#include <memory>
#include <optional>
#include <utils/logger.h>
#include <vector>

namespace friction_law_cpu = seissol::dr::friction_law::cpu;

// for now, fake the friction laws to be on CPU instead, if we have no GPU
#ifdef ACL_DEVICE
namespace friction_law_gpu = seissol::dr::friction_law::gpu;
#else
namespace friction_law_gpu = seissol::dr::friction_law::cpu;
#endif

namespace seissol::dr::factory {

namespace {

/// The friction law `LawT` specialized by `TailT` (its thermal pressurization, its specialization
/// or its source time function), both for the configuration `Cfg`.
template <template <typename, typename> typename LawT, template <typename> typename TailT>
struct Bound {
  template <typename Cfg>
  using Type = LawT<Cfg, TailT<Cfg>>;
};

class NoFaultFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    return {.storage = std::make_unique<seissol::DynamicRupture>(drParameters_.get()),
            .initializer = std::make_unique<seissol::dr::initializer::NoFaultInitializer>(
                drParameters_, seissolInstance_),
            .frictionLaw =
                friction_law::makeFrictionSolverFactory<friction_law_cpu::NoFault>(*drParameters_),
            .frictionLawDevice =
                friction_law::makeFrictionSolverFactory<friction_law_gpu::NoFault>(*drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::NoFault>(), seissolInstance_)};
  }
};

class LinearSlipWeakeningFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    return {.storage = std::make_unique<seissol::LTSLinearSlipWeakening>(drParameters_.get()),
            .initializer =
                std::make_unique<seissol::dr::initializer::LinearSlipWeakeningInitializer>(
                    drParameters_, seissolInstance_),
            .frictionLaw = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_cpu::LinearSlipWeakeningLaw,
                      friction_law_cpu::NoSpecialization>::Type>(*drParameters_),
            .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_gpu::LinearSlipWeakeningLaw,
                      friction_law_gpu::NoSpecialization>::Type>(*drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::LinearSlipWeakening>(), seissolInstance_)};
  }
};

class RateAndStateAgingFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    if (drParameters_->isThermalPressureOn) {
      return {.storage = std::make_unique<seissol::LTSRateAndStateThermalPressurization>(
                  drParameters_.get()),
              .initializer = std::make_unique<
                  seissol::dr::initializer::RateAndStateThermalPressurizationInitializer>(
                  drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::AgingLaw, friction_law_cpu::ThermalPressurization>::Type>(
                  *drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::AgingLaw, friction_law_gpu::ThermalPressurization>::Type>(
                  *drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndStateThermalPressurization>(),
                  seissolInstance_)};
    } else {
      return {.storage = std::make_unique<seissol::LTSRateAndState>(drParameters_.get()),
              .initializer = std::make_unique<seissol::dr::initializer::RateAndStateInitializer>(
                  drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::AgingLaw, friction_law_cpu::NoTP>::Type>(*drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::AgingLaw, friction_law_gpu::NoTP>::Type>(*drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndState>(), seissolInstance_)};
    }
  }
};

class RateAndStateSlipFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    if (drParameters_->isThermalPressureOn) {
      return {.storage = std::make_unique<seissol::LTSRateAndStateThermalPressurization>(
                  drParameters_.get()),
              .initializer = std::make_unique<
                  seissol::dr::initializer::RateAndStateThermalPressurizationInitializer>(
                  drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::SlipLaw, friction_law_cpu::ThermalPressurization>::Type>(
                  *drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::SlipLaw, friction_law_gpu::ThermalPressurization>::Type>(
                  *drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndStateThermalPressurization>(),
                  seissolInstance_)};
    } else {
      return {.storage = std::make_unique<seissol::LTSRateAndState>(drParameters_.get()),
              .initializer = std::make_unique<seissol::dr::initializer::RateAndStateInitializer>(
                  drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::SlipLaw, friction_law_cpu::NoTP>::Type>(*drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::SlipLaw, friction_law_gpu::NoTP>::Type>(*drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndState>(), seissolInstance_)};
    }
  }
};

class LinearSlipWeakeningBimaterialFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    using FrictionLawType =
        Bound<friction_law_cpu::LinearSlipWeakeningLaw, friction_law_cpu::BiMaterialFault>;
    using FrictionLawTypeGpu =
        Bound<friction_law_gpu::LinearSlipWeakeningLaw, friction_law_gpu::BiMaterialFault>;

    return {
        .storage = std::make_unique<seissol::LTSLinearSlipWeakeningBimaterial>(drParameters_.get()),
        .initializer =
            std::make_unique<seissol::dr::initializer::LinearSlipWeakeningBimaterialInitializer>(
                drParameters_, seissolInstance_),
        .frictionLaw =
            friction_law::makeFrictionSolverFactory<FrictionLawType::Type>(*drParameters_),
        .frictionLawDevice =
            friction_law::makeFrictionSolverFactory<FrictionLawTypeGpu::Type>(*drParameters_),
        .output = std::make_unique<seissol::dr::output::OutputManager>(
            std::make_unique<seissol::dr::output::LinearSlipWeakeningBimaterial>(),
            seissolInstance_)};
  }
};

class LinearSlipWeakeningTPApproxFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    using FrictionLawType =
        Bound<friction_law_cpu::LinearSlipWeakeningLaw, friction_law_cpu::TPApprox>;
    using FrictionLawTypeGpu =
        Bound<friction_law_gpu::LinearSlipWeakeningLaw, friction_law_gpu::TPApprox>;

    return {.storage = std::make_unique<seissol::LTSLinearSlipWeakening>(drParameters_.get()),
            .initializer =
                std::make_unique<seissol::dr::initializer::LinearSlipWeakeningInitializer>(
                    drParameters_, seissolInstance_),
            .frictionLaw =
                friction_law::makeFrictionSolverFactory<FrictionLawType::Type>(*drParameters_),
            .frictionLawDevice =
                friction_law::makeFrictionSolverFactory<FrictionLawTypeGpu::Type>(*drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::LinearSlipWeakening>(), seissolInstance_)};
  }
};

class ImposedSlipRatesYoffeFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    return {.storage = std::make_unique<seissol::LTSImposedSlipRatesYoffe>(drParameters_.get()),
            .initializer =
                std::make_unique<seissol::dr::initializer::ImposedSlipRatesYoffeInitializer>(
                    drParameters_, seissolInstance_),
            .frictionLaw = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::YoffeSTF>::Type>(
                *drParameters_),
            .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::YoffeSTF>::Type>(
                *drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::ImposedSlipRates>(), seissolInstance_)};
  }
};

class ImposedSlipRatesGaussianFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    return {.storage = std::make_unique<seissol::LTSImposedSlipRatesGaussian>(drParameters_.get()),
            .initializer =
                std::make_unique<seissol::dr::initializer::ImposedSlipRatesGaussianInitializer>(
                    drParameters_, seissolInstance_),
            .frictionLaw = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::GaussianSTF>::Type>(
                *drParameters_),
            .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::GaussianSTF>::Type>(
                *drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::ImposedSlipRates>(), seissolInstance_)};
  }
};

/// The friction solvers of the imposed slip rates of a script, which all share its program.
template <template <typename> typename SolverT>
seissol::dr::friction_law::FrictionSolverFactory
    scriptedSolverFactory(const seissol::initializer::parameters::DRParameters& parameters,
                          std::shared_ptr<const seissol::dr::friction_law::SlipRateScript> script) {
  return [parameters, script](ConfigId config) {
    return dispatchConfig(
        config, [&](auto cfg) -> std::unique_ptr<seissol::dr::friction_law::FrictionSolver> {
          using Cfg = decltype(cfg);
          return std::make_unique<SolverT<Cfg>>(FrictionLawParameters<Real<Cfg>>(parameters),
                                                script);
        });
  };
}

class ImposedSlipRatesScriptFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    // without the checks that need no test: a script of the slip computes in binary64, one of its
    // rate as the configurations of the run do; its other inputs are those of the fault
    std::vector<expr::ComputeType> types{expr::ComputeType::F64};
    for (const auto config : seissolInstance_.parameters().model.configs()) {
      dispatchConfig(
          config, [&](auto cfg) { types.push_back(expr::stepComputeType<Real<decltype(cfg)>>()); });
    }
    const auto& path = drParameters_->slipRateScript;
    const auto script = std::make_shared<const seissol::dr::friction_law::SlipRateScript>(
        path, [&](const expr::Program& program) {
          return seissolInstance_.scriptDomain().withoutProven(program, path, types, std::nullopt);
        });
    return {.storage = std::make_unique<seissol::LTSImposedSlipRatesScript>(drParameters_.get(),
                                                                            script->rows()),
            .initializer =
                std::make_unique<seissol::dr::initializer::ImposedSlipRatesScriptInitializer>(
                    drParameters_, seissolInstance_, script),
            .frictionLaw =
                scriptedSolverFactory<friction_law_cpu::ScriptedSlipRates>(*drParameters_, script),
            .frictionLawDevice =
                scriptedSolverFactory<friction_law_gpu::ScriptedSlipRates>(*drParameters_, script),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::ImposedSlipRates>(), seissolInstance_)};
  }
};

class ImposedSlipRatesDeltaFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    return {.storage = std::make_unique<seissol::LTSImposedSlipRatesDelta>(drParameters_.get()),
            .initializer =
                std::make_unique<seissol::dr::initializer::ImposedSlipRatesDeltaInitializer>(
                    drParameters_, seissolInstance_),
            .frictionLaw = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_cpu::ImposedSlipRates, friction_law_cpu::DeltaSTF>::Type>(
                *drParameters_),
            .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                Bound<friction_law_gpu::ImposedSlipRates, friction_law_gpu::DeltaSTF>::Type>(
                *drParameters_),
            .output = std::make_unique<seissol::dr::output::OutputManager>(
                std::make_unique<seissol::dr::output::ImposedSlipRates>(), seissolInstance_)};
  }
};

class RateAndStateFastVelocityWeakeningFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    if (drParameters_->isThermalPressureOn) {
      return {
          .storage =
              std::make_unique<seissol::LTSRateAndStateThermalPressurizationFastVelocityWeakening>(
                  drParameters_.get()),
          .initializer = std::make_unique<
              seissol::dr::initializer::RateAndStateFastVelocityThermalPressurizationInitializer>(
              drParameters_, seissolInstance_),
          .frictionLaw = friction_law::makeFrictionSolverFactory<
              Bound<friction_law_cpu::FastVelocityWeakeningLaw,
                    friction_law_cpu::ThermalPressurization>::Type>(*drParameters_),
          .frictionLawDevice = friction_law::makeFrictionSolverFactory<
              Bound<friction_law_gpu::FastVelocityWeakeningLaw,
                    friction_law_gpu::ThermalPressurization>::Type>(*drParameters_),
          .output = std::make_unique<seissol::dr::output::OutputManager>(
              std::make_unique<seissol::dr::output::RateAndStateThermalPressurization>(),
              seissolInstance_)};
    } else {
      return {.storage = std::make_unique<seissol::LTSRateAndStateFastVelocityWeakening>(
                  drParameters_.get()),
              .initializer =
                  std::make_unique<seissol::dr::initializer::RateAndStateFastVelocityInitializer>(
                      drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::FastVelocityWeakeningLaw, friction_law_cpu::NoTP>::Type>(
                  *drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::FastVelocityWeakeningLaw, friction_law_gpu::NoTP>::Type>(
                  *drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndState>(), seissolInstance_)};
    }
  }
};

class RateAndStateSevereVelocityWeakeningFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;
  DynamicRuptureTuple produce() override {
    if (drParameters_->isThermalPressureOn) {
      return {.storage = std::make_unique<seissol::LTSRateAndStateThermalPressurization>(
                  drParameters_.get()),
              .initializer = std::make_unique<
                  seissol::dr::initializer::RateAndStateThermalPressurizationInitializer>(
                  drParameters_, seissolInstance_),
              .frictionLaw = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_cpu::SevereVelocityWeakeningLaw,
                        friction_law_cpu::ThermalPressurization>::Type>(*drParameters_),
              .frictionLawDevice = friction_law::makeFrictionSolverFactory<
                  Bound<friction_law_gpu::SevereVelocityWeakeningLaw,
                        friction_law_gpu::ThermalPressurization>::Type>(*drParameters_),
              .output = std::make_unique<seissol::dr::output::OutputManager>(
                  std::make_unique<seissol::dr::output::RateAndStateThermalPressurization>(),
                  seissolInstance_)};
    } else {
      return {
          .storage = std::make_unique<seissol::LTSRateAndState>(drParameters_.get()),
          .initializer = std::make_unique<seissol::dr::initializer::RateAndStateInitializer>(
              drParameters_, seissolInstance_),
          .frictionLaw = friction_law::makeFrictionSolverFactory<
              Bound<friction_law_cpu::SevereVelocityWeakeningLaw, friction_law_cpu::NoTP>::Type>(
              *drParameters_),
          .frictionLawDevice = friction_law::makeFrictionSolverFactory<
              Bound<friction_law_gpu::SevereVelocityWeakeningLaw, friction_law_gpu::NoTP>::Type>(
              *drParameters_),
          .output = std::make_unique<seissol::dr::output::OutputManager>(
              std::make_unique<seissol::dr::output::RateAndState>(), seissolInstance_)};
    }
  }
};
} // namespace

std::unique_ptr<AbstractFactory>
    getFactory(const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
               seissol::SeisSol& seissolInstance) {
  switch (drParameters->frictionLawType) {
  case seissol::dr::misc::FrictionLawType::NoFault:
    return std::make_unique<NoFaultFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesYoffe:
    return std::make_unique<ImposedSlipRatesYoffeFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesGaussian:
    return std::make_unique<ImposedSlipRatesGaussianFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesDelta:
    return std::make_unique<ImposedSlipRatesDeltaFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesScript:
    return std::make_unique<ImposedSlipRatesScriptFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakening:
    return std::make_unique<LinearSlipWeakeningFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakeningBimaterial:
    return std::make_unique<LinearSlipWeakeningBimaterialFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakeningTPApprox:
    return std::make_unique<LinearSlipWeakeningTPApproxFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::RateAndStateAgingLaw:
    return std::make_unique<RateAndStateAgingFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::RateAndStateSlipLaw:
    return std::make_unique<RateAndStateSlipFactory>(drParameters, seissolInstance);
  case seissol::dr::misc::FrictionLawType::RateAndStateSevereVelocityWeakening:
    return std::make_unique<RateAndStateSevereVelocityWeakeningFactory>(drParameters,
                                                                        seissolInstance);
  case seissol::dr::misc::FrictionLawType::RateAndStateAgingNucleation:
    logError() << "friction law 101 currently disabled";
    return {nullptr};
  case seissol::dr::misc::FrictionLawType::RateAndStateFastVelocityWeakening:
    return std::make_unique<RateAndStateFastVelocityWeakeningFactory>(drParameters,
                                                                      seissolInstance);
  default:
    logError() << "unknown friction law";
    return nullptr;
  }
}
} // namespace seissol::dr::factory
