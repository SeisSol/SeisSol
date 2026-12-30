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

/// The approximation that takes the slip rate as a polynomial in time
/// (FrictionTimeRule::Collocation).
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

std::unique_ptr<AbstractFactory> makeLinearSlipWeakeningTPApprox(const FactoryInput& input) {
  // readDRParameters refuses the polynomial in time for all laws that do not have it, and with the
  // regularization
  if (input.drParameters->frictionTimeRule ==
      seissol::initializer::parameters::FrictionTimeRule::Collocation) {
    return makeDampingFactory<LinearSlipWeakeningTPApproxCollocationFactory>(input);
  }
  if (input.drParameters->isPrakashCliftonOn) {
    return makeDampingFactory<LinearSlipWeakeningTPApproxBimaterialFactory>(input);
  }
  return makeDampingFactory<LinearSlipWeakeningTPApproxFactory>(input);
}

} // namespace seissol::dr::factory
