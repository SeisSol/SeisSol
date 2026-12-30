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
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

/**
 * The building blocks of the factories of the friction laws. Each law with a strength has a source
 * file of its own in Setup/Laws, which instantiates its friction solvers, with everything that the
 * parameters can add to it, for all configurations; that is what takes the time and the memory of
 * the compiler.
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

/// The factory `FactoryT` of a friction law with the pore pressure `PorePressureT`, which leaves
/// its second term open.
template <template <typename, typename> typename FactoryT, typename PorePressureT>
struct OpenTerm {
  template <typename TermT>
  using Type = FactoryT<PorePressureT, TermT>;
};

// the factories of the friction laws with a strength, see Setup/Laws
std::unique_ptr<AbstractFactory> makeLinearSlipWeakening(const FactoryInput& input);
std::unique_ptr<AbstractFactory> makeLinearSlipWeakeningTPApprox(const FactoryInput& input);
std::unique_ptr<AbstractFactory> makeAgingLaw(const FactoryInput& input);
std::unique_ptr<AbstractFactory> makeSlipLaw(const FactoryInput& input);
std::unique_ptr<AbstractFactory> makeSevereVelocityWeakening(const FactoryInput& input);
std::unique_ptr<AbstractFactory> makeFastVelocityWeakening(const FactoryInput& input);

} // namespace seissol::dr::factory

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_LAWFACTORY_H_
