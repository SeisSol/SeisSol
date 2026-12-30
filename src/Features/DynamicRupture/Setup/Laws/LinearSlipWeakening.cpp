// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Output/Output.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/Initializers.h"
#include "Features/DynamicRupture/Setup/LawFactory.h"
#include "Features/DynamicRupture/Setup/Laws/SlipWeakening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLaws.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <memory>

namespace seissol::dr::factory {

namespace {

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

/// The law that takes the slip rate as a polynomial in time (FrictionTimeRule::Collocation); there
/// is none with thermal pressurization.
template <typename DampingT>
using LinearSlipWeakeningCollocationFactory =
    SlipWeakeningFactory<seissol::LTSLinearSlipWeakening,
                         initializer::LinearSlipWeakeningInitializer,
                         friction_law_cpu::CollocatedNoSpecialization,
                         friction_law_gpu::CollocatedNoSpecialization,
                         output::LinearSlipWeakening,
                         WithoutPorePressure,
                         DampingT>;

} // namespace

std::unique_ptr<AbstractFactory> makeLinearSlipWeakening(const FactoryInput& input) {
  // readDRParameters refuses the polynomial in time for all laws that do not have it, and with the
  // regularization
  if (input.drParameters->frictionTimeRule ==
      seissol::initializer::parameters::FrictionTimeRule::Collocation) {
    return makeDampingFactory<LinearSlipWeakeningCollocationFactory>(input);
  }
  if (input.drParameters->isPrakashCliftonOn) {
    return makeTPAndDampingFactory<LinearSlipWeakeningBimaterialFactory>(input);
  }
  return makeTPAndDampingFactory<LinearSlipWeakeningFactory>(input);
}

} // namespace seissol::dr::factory
