// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWFACTORY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWFACTORY_H_

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

/**
 * The building blocks of the factories of the friction laws. Each family of laws has a source file
 * of its own that instantiates its friction solvers for all configurations; that is what takes the
 * time and the memory of the compiler.
 */
namespace seissol::dr::factory {

namespace friction_law_cpu = seissol::dr::friction_law::cpu;

// for now, fake the friction laws to be on CPU instead, if we have no GPU
#ifdef ACL_DEVICE
namespace friction_law_gpu = seissol::dr::friction_law::gpu;
#else
namespace friction_law_gpu = seissol::dr::friction_law::cpu;
#endif

/// The friction law `LawT` specialized by `TailT` (its pore pressure, its specialization, its
/// damping, its normal stress or its source time function), all for the configuration `Cfg`.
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
    return {.storage = std::make_unique<StorageT>(input_.drParameters.get()),
            .frictionLaw = friction_law::makeFrictionSolverFactory<LawT>(*input_.drParameters),
            .frictionLawDevice =
                friction_law::makeFrictionSolverFactory<LawDeviceT>(*input_.drParameters)};
  }

  std::unique_ptr<initializer::BaseDRInitializer> initializer() override {
    return makeInitializer<InitializerT>();
  }

  std::unique_ptr<output::ReceiverOutput> output() override { return std::make_unique<OutputT>(); }
};

/// What a friction law consists of where nothing changes the pressure of the pore fluid.
struct WithoutPorePressure {
  template <typename StorageT>
  using Storage = StorageT;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using Host = friction_law_cpu::NoPorePressure<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::NoPorePressure<Cfg>;
};

/// What the thermal pressurization adds to the parts of a friction law.
struct WithTP {
  template <typename StorageT>
  using Storage = seissol::LTSWithTerms<StorageT, seissol::LTSThermalPressurization>;
  template <typename InitializerT>
  using Initializer =
      initializer::InitializerWithTerms<InitializerT,
                                        initializer::ThermalPressurizationInitializer>;
  template <typename Cfg>
  using Host = friction_law_cpu::ThermalPressurization<Cfg>;
  template <typename Cfg>
  using Device = friction_law_gpu::ThermalPressurization<Cfg>;
};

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

/// What a law of rate and state consists of without the regularization after Prakash and Clifton.
struct WithoutRegularization {
  template <typename StorageT>
  using Storage = StorageT;
  template <typename InitializerT>
  using Initializer = InitializerT;
  template <typename Cfg>
  using NormalStress = friction_law::ImmediateNormalStress<Cfg>;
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
  using NormalStress = friction_law::RegularizedNormalStress<Cfg>;
};

/// The factory `FactoryT` of a friction law, with nonlinear radiation damping if the parameters
/// turn it on.
template <template <typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeDampingFactory(const FactoryInput& input) {
  if (input.drParameters->isNonlinearDampingOn) {
    return std::make_unique<FactoryT<WithDamping>>(input);
  }
  return std::make_unique<FactoryT<WithoutDamping>>(input);
}

/// The factory `FactoryT` of a law of rate and state, with the regularization after Prakash and
/// Clifton if the parameters turn it on.
template <template <typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeRegularizationFactory(const FactoryInput& input) {
  if (input.drParameters->isPrakashCliftonOn) {
    return std::make_unique<FactoryT<WithRegularization>>(input);
  }
  return std::make_unique<FactoryT<WithoutRegularization>>(input);
}

/// The factory `FactoryT` of a friction law with the pore pressure `PorePressureT`, which leaves
/// its second term open.
template <template <typename, typename> typename FactoryT, typename PorePressureT>
struct OpenTerm {
  template <typename TermT>
  using Type = FactoryT<PorePressureT, TermT>;
};

/// The factory `FactoryT` of a friction law, with thermal pressurization and with nonlinear
/// radiation damping if the parameters turn them on.
template <template <typename, typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makeTPAndDampingFactory(const FactoryInput& input) {
  if (input.drParameters->isThermalPressureOn) {
    return makeDampingFactory<OpenTerm<FactoryT, WithTP>::template Type>(input);
  }
  return makeDampingFactory<OpenTerm<FactoryT, WithoutPorePressure>::template Type>(input);
}

/// The factory `FactoryT` of a law of rate and state, with thermal pressurization, with the
/// dilatancy of the shear zone and with the regularization after Prakash and Clifton if the
/// parameters turn them on.
template <template <typename, typename> typename FactoryT>
std::unique_ptr<AbstractFactory> makePressureAndRegularizationFactory(const FactoryInput& input) {
  const bool isThermalPressureOn = input.drParameters->isThermalPressureOn;
  const bool isDilatancyOn = input.drParameters->isDilatancyOn;
  if (isThermalPressureOn && isDilatancyOn) {
    return makeRegularizationFactory<OpenTerm<FactoryT, WithTPAndDilatancy>::template Type>(input);
  }
  if (isThermalPressureOn) {
    return makeRegularizationFactory<OpenTerm<FactoryT, WithTP>::template Type>(input);
  }
  if (isDilatancyOn) {
    return makeRegularizationFactory<OpenTerm<FactoryT, WithDilatancy>::template Type>(input);
  }
  return makeRegularizationFactory<OpenTerm<FactoryT, WithoutPorePressure>::template Type>(input);
}

/// the factory of a linear slip weakening law
std::unique_ptr<AbstractFactory> makeSlipWeakeningFactory(const FactoryInput& input);

/// the factory of a law of rate and state
std::unique_ptr<AbstractFactory> makeRateAndStateFactory(const FactoryInput& input);

} // namespace seissol::dr::factory

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWFACTORY_H_
