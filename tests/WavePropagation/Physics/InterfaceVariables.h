// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEVARIABLES_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEVARIABLES_H_

#include "CoupledMedia.h"
#include "WavePropagation/Physics/InterfaceFlux.h"

#include <Eigen/Dense>

namespace seissol::unit_test::interfacefluxtest {

/// The interface variables of a cell of the material `MaterialT` in the state `state` of the
/// quantities of its Riemann problem at a point with the scaled normal `normal`.
template <typename MaterialT>
model::InterfaceVariables<MaterialT>::Vector variablesOf(const Eigen::VectorXd& state,
                                                         const Eigen::Vector3d& normal) {
  using Variables = model::InterfaceVariables<MaterialT>;
  typename Variables::Vector variables;
  if constexpr (Variables::Fluid) {
    variables << state(0), state.segment<3>(1).dot(normal);
  } else {
    variables.template head<3>() = facecouplingtest::stressTensor(state.head<6>()) * normal;
    variables.template segment<3>(Variables::Pairs) = state.segment<3>(6);
    if constexpr (Variables::Porous) {
      variables(3) = -state(9);
      variables(7) = state.segment<3>(10).dot(normal);
    }
  }
  return variables;
}

} // namespace seissol::unit_test::interfacefluxtest

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEVARIABLES_H_
