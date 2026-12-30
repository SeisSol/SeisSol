// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/DynamicRupture/DRParameters.h"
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

template <typename PorePressureT, typename DampingT>
using LinearSlipWeakeningFactory = SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                                                        initializer::LinearSlipWeakeningInitializer,
                                                        friction_law_cpu::NoSpecialization,
                                                        friction_law_gpu::NoSpecialization,
                                                        output::LinearSlipWeakening,
                                                        PorePressureT,
                                                        DampingT>;

/// The law with the regularization after Prakash and Clifton.
template <typename PorePressureT, typename DampingT>
using LinearSlipWeakeningBimaterialFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakeningBimaterial,
                         initializer::LinearSlipWeakeningBimaterialInitializer,
                         friction_law_cpu::BiMaterialFault,
                         friction_law_gpu::BiMaterialFault,
                         output::LinearSlipWeakeningBimaterial,
                         PorePressureT,
                         DampingT>;

/// The law approximates the thermal pressurization itself, hence it does not take that as a term.
template <typename DampingT>
using LinearSlipWeakeningTPApproxFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::TPApprox,
                         friction_law_gpu::TPApprox,
                         output::LinearSlipWeakening,
                         WithoutPorePressure,
                         DampingT>;

/// The approximation with the regularization after Prakash and Clifton.
template <typename DampingT>
using LinearSlipWeakeningTPApproxBimaterialFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakeningBimaterial,
                         initializer::LinearSlipWeakeningBimaterialInitializer,
                         friction_law_cpu::RegularizedTPApprox,
                         friction_law_gpu::RegularizedTPApprox,
                         output::LinearSlipWeakeningBimaterial,
                         WithoutPorePressure,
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
                         WithoutPorePressure,
                         DampingT>;

template <typename DampingT>
using LinearSlipWeakeningTPApproxCollocationFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::CollocatedTPApprox,
                         friction_law_gpu::CollocatedTPApprox,
                         output::LinearSlipWeakening,
                         WithoutPorePressure,
                         DampingT>;

} // namespace

std::unique_ptr<AbstractFactory> makeSlipWeakeningFactory(const FactoryInput& input) {
  // readDRParameters refuses the polynomial in time for all laws that do not have it, and with the
  // regularization
  const bool collocates = input.drParameters->frictionTimeRule ==
                          seissol::initializer::parameters::FrictionTimeRule::Collocation;
  const bool isRegularized = input.drParameters->isPrakashCliftonOn;
  switch (input.drParameters->frictionLawType) {
  case misc::FrictionLawType::LinearSlipWeakening:
    if (collocates) {
      return makeDampingFactory<LinearSlipWeakeningCollocationFactory>(input);
    }
    if (isRegularized) {
      return makeTPAndDampingFactory<LinearSlipWeakeningBimaterialFactory>(input);
    }
    return makeTPAndDampingFactory<LinearSlipWeakeningFactory>(input);
  case misc::FrictionLawType::LinearSlipWeakeningTPApprox:
    if (collocates) {
      return makeDampingFactory<LinearSlipWeakeningTPApproxCollocationFactory>(input);
    }
    if (isRegularized) {
      return makeDampingFactory<LinearSlipWeakeningTPApproxBimaterialFactory>(input);
    }
    return makeDampingFactory<LinearSlipWeakeningTPApproxFactory>(input);
  default:
    logError() << "not a linear slip weakening law";
    return nullptr;
  }
}

} // namespace seissol::dr::factory
