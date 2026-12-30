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
#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Initializer/Initializers.h"

#include <memory>
#include <utility>
#include <utils/logger.h>

namespace friction_law_cpu = seissol::dr::friction_law::cpu;

// for now, fake the friction laws to be on CPU instead, if we have no GPU
#ifdef ACL_DEVICE
namespace friction_law_gpu = seissol::dr::friction_law::gpu;
#else
namespace friction_law_gpu = seissol::dr::friction_law::cpu;
#endif

namespace seissol::dr::factory {

namespace {

/// The friction law `LawT` specialized by `TailT` (its thermal pressurization, its specialization,
/// its damping or its source time function), all for the configuration `Cfg`.
template <template <typename, typename...> typename LawT, template <typename> typename... TailT>
struct Bound {
  template <typename Cfg>
  using Type = LawT<Cfg, TailT<Cfg>...>;
};

/**
 * The parts of a friction law: the storage `StorageT` of its faces, its initializer
 * `InitializerT`, its friction solvers `LawT` on the host and `LawDeviceT` on the device (both
 * templates of the configuration), and its output `OutputT`.
 */
template <typename StorageT,
          typename InitializerT,
          template <typename> typename LawT,
          template <typename> typename LawDeviceT,
          typename OutputT>
class LawFactory : public AbstractFactory {
  public:
  using AbstractFactory::AbstractFactory;

  FrictionLawSolver solver() override {
    return {.storage = std::make_unique<StorageT>(drParameters_.get()),
            .frictionLaw = friction_law::makeFrictionSolverFactory<LawT>(*drParameters_),
            .frictionLawDevice =
                friction_law::makeFrictionSolverFactory<LawDeviceT>(*drParameters_)};
  }

  std::unique_ptr<initializer::BaseDRInitializer> initializer() override {
    return makeInitializer<InitializerT>();
  }

  std::unique_ptr<output::ReceiverOutput> output() override { return std::make_unique<OutputT>(); }
};

using NoFaultFactory = LawFactory<seissol::DynamicRupture,
                                  initializer::NoFaultInitializer,
                                  friction_law_cpu::NoFault,
                                  friction_law_gpu::NoFault,
                                  output::NoFault>;

/// What a friction law consists of without thermal pressurization.
struct WithoutTP {
  template <typename StorageT>
  using Storage = StorageT;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using Host = friction_law_cpu::NoTP<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::NoTP<Cfg>;
};

/// What the thermal pressurization adds to the parts of a friction law.
struct WithTP {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerm<StorageT, seissol::LTSThermalPressurization>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerm<InitializerT, initializer::ThermalPressurizationInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::ThermalPressurization<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::ThermalPressurization<Cfg>;
};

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
  using Storage = seissol::LTSWithTerm<StorageT, seissol::LTSNonlinearDamping>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerm<InitializerT, initializer::NonlinearDampingInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::NonlinearDamping<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::NonlinearDamping<Cfg>;
};

/**
 * A linear slip weakening law with the thermal pressurization `TP` and the damping `DampingT`: the
 * storage `StorageT` and the initializer `InitializerT` of the law itself, its specialization
 * `SpecializationT` on the host and `SpecializationDeviceT` on the device, and its output
 * `OutputT`.
 */
template <typename StorageT,
          typename InitializerT,
          template <typename> typename SpecializationT,
          template <typename> typename SpecializationDeviceT,
          typename OutputT,
          typename TP,
          typename DampingT>
using SlipWeakeningFactory = LawFactory<
    typename DampingT::template Storage<typename TP::template Storage<StorageT>>,
    typename DampingT::template Initializer<typename TP::template Initializer<InitializerT>>,
    Bound<friction_law_cpu::LinearSlipWeakeningLaw,
          SpecializationT,
          TP::template Host,
          DampingT::template Host>::template Type,
    Bound<friction_law_gpu::LinearSlipWeakeningLaw,
          SpecializationDeviceT,
          TP::template Device,
          DampingT::template Device>::template Type,
    OutputT>;

template <typename TP, typename DampingT>
using LinearSlipWeakeningFactory = SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                                                        initializer::LinearSlipWeakeningInitializer,
                                                        friction_law_cpu::NoSpecialization,
                                                        friction_law_gpu::NoSpecialization,
                                                        output::LinearSlipWeakening,
                                                        TP,
                                                        DampingT>;

template <typename TP, typename DampingT>
using LinearSlipWeakeningBimaterialFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakeningBimaterial,
                         initializer::LinearSlipWeakeningBimaterialInitializer,
                         friction_law_cpu::BiMaterialFault,
                         friction_law_gpu::BiMaterialFault,
                         output::LinearSlipWeakeningBimaterial,
                         TP,
                         DampingT>;

/// The law approximates the thermal pressurization itself, hence it does not take that as a term.
template <typename DampingT>
using LinearSlipWeakeningTPApproxFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::TPApprox,
                         friction_law_gpu::TPApprox,
                         output::LinearSlipWeakening,
                         WithoutTP,
                         DampingT>;

/// The two laws that can take the slip rate as a polynomial in time
/// (FrictionTimeRule::Collocation), with that; there is none with thermal pressurization.
template <typename DampingT>
using LinearSlipWeakeningCollocationFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::CollocatedNoSpecialization,
                         friction_law_gpu::CollocatedNoSpecialization,
                         output::LinearSlipWeakening,
                         WithoutTP,
                         DampingT>;

template <typename DampingT>
using LinearSlipWeakeningTPApproxCollocationFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::CollocatedTPApprox,
                         friction_law_gpu::CollocatedTPApprox,
                         output::LinearSlipWeakening,
                         WithoutTP,
                         DampingT>;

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

/// The factory `FactoryT` of a friction law, with thermal pressurization if the parameters turn it
/// on.
template <template <typename> typename FactoryT, typename... Args>
std::unique_ptr<AbstractFactory> makeTPFactory(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
    const Args&... args) {
  if (drParameters->isThermalPressureOn) {
    return std::make_unique<FactoryT<WithTP>>(drParameters, args...);
  }
  return std::make_unique<FactoryT<WithoutTP>>(drParameters, args...);
}

/// The factory `FactoryT` of a friction law, with nonlinear radiation damping if the parameters
/// turn it on.
template <template <typename> typename FactoryT, typename... Args>
std::unique_ptr<AbstractFactory> makeDampingFactory(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
    const Args&... args) {
  if (drParameters->isNonlinearDampingOn) {
    return std::make_unique<FactoryT<WithDamping>>(drParameters, args...);
  }
  return std::make_unique<FactoryT<WithoutDamping>>(drParameters, args...);
}

/// The factory `FactoryT` of a friction law with the thermal pressurization `TP`, which leaves the
/// damping open.
template <template <typename, typename> typename FactoryT, typename TP>
struct OpenDamping {
  template <typename DampingT>
  using Type = FactoryT<TP, DampingT>;
};

/// The factory `FactoryT` of a friction law, with thermal pressurization and with nonlinear
/// radiation damping if the parameters turn them on.
template <template <typename, typename> typename FactoryT, typename... Args>
std::unique_ptr<AbstractFactory> makeTPAndDampingFactory(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
    const Args&... args) {
  if (drParameters->isThermalPressureOn) {
    return makeDampingFactory<OpenDamping<FactoryT, WithTP>::template Type>(drParameters, args...);
  }
  return makeDampingFactory<OpenDamping<FactoryT, WithoutTP>::template Type>(drParameters, args...);
}

/// The factory of the friction law of `drParameters`, made with `args` after the parameters.
template <typename... Args>
std::unique_ptr<AbstractFactory>
    makeFactory(const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
                const Args&... args) {
  // readDRParameters refuses it for all laws that do not have it
  const bool collocates = drParameters->frictionTimeRule ==
                          seissol::initializer::parameters::FrictionTimeRule::Collocation;
  switch (drParameters->frictionLawType) {
  case seissol::dr::misc::FrictionLawType::NoFault:
    return std::make_unique<NoFaultFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesYoffe:
    return std::make_unique<ImposedSlipRatesYoffeFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesGaussian:
    return std::make_unique<ImposedSlipRatesGaussianFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::ImposedSlipRatesDelta:
    return std::make_unique<ImposedSlipRatesDeltaFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakening:
    if (collocates) {
      return makeDampingFactory<LinearSlipWeakeningCollocationFactory>(drParameters, args...);
    }
    return makeTPAndDampingFactory<LinearSlipWeakeningFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakeningBimaterial:
    return makeTPAndDampingFactory<LinearSlipWeakeningBimaterialFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::LinearSlipWeakeningTPApprox:
    if (collocates) {
      return makeDampingFactory<LinearSlipWeakeningTPApproxCollocationFactory>(drParameters,
                                                                               args...);
    }
    return makeDampingFactory<LinearSlipWeakeningTPApproxFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::RateAndStateAgingLaw:
    return makeTPFactory<RateAndStateAgingFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::RateAndStateSlipLaw:
    return makeTPFactory<RateAndStateSlipFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::RateAndStateSevereVelocityWeakening:
    return makeTPFactory<RateAndStateSevereVelocityWeakeningFactory>(drParameters, args...);
  case seissol::dr::misc::FrictionLawType::RateAndStateAgingNucleation:
    logError() << "friction law 101 currently disabled";
    return {nullptr};
  case seissol::dr::misc::FrictionLawType::RateAndStateFastVelocityWeakening:
    return makeTPFactory<RateAndStateFastVelocityWeakeningFactory>(drParameters, args...);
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
  return makeFactory(drParameters, faultMesh, models);
}

std::unique_ptr<AbstractFactory> getFactory(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters) {
  return makeFactory(drParameters);
}

} // namespace seissol::dr::factory
