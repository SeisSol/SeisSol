// SPDX-FileCopyrightText: 2015 SeisSol Group
// SPDX-FileCopyrightText: 2023 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_PHYSICS_POINTSOURCE_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_PHYSICS_POINTSOURCE_H_

#include "Core/Common/Real.h"
#include "Features/SourceTerm/Typedefs.h"
#include "WavePropagation/Physics/Datastructures.h"

namespace seissol::sourceterm {
/** The local moment tensor shall be transformed into the global coordinate system.
 *
 * The second order tensor (matrix) can be understood as a transform
 * on a vector, e.g. p_L = T_L * q_L. (Let L = Local moment tensor, M = Moment tensor.)
 * We are looking for the transformed tensor p_M = T_M * q_M, i.e.
 * the local moment tensor rotated by strike, dip, and rake.
 * Assume x_L = R * x_M, where R is an orthogonal matrix. Then
 * p_M = R^T * p_L = R^T * T_L * R * q_M and hence
 *   T_M = R^T * T_L * R.
 * Thus, the rotation matrix R is the transformation from the global (x,y,z)
 * coordinate system to local (fault plane) coordinate system and is obtained
 * by the successive rotations  strike (s) -> dip (d) -> rake (l).
 *
 *                   |  cos l  sin l    | | 1               |  |  cos s -sin s    |
 * R_l * R_d * R_s = | -sin l  cos l    | |    cos d -sin d |  |  sin s  cos s    |
 *                   |                1 | |    sin d  cos d |  |                1 |
 *
 **/
template <typename Cfg>
void transformMomentTensor(const double localMomentTensor[3][3],
                           const double localSolidVelocityComponent[3],
                           double localPressureComponent,
                           const double localFluidVelocityComponent[3],
                           double strike,
                           double dip,
                           double rake,
                           Real<Cfg>* forceComponents);

/**
 * Turns the rates at which a source raises the stress, as by its moment, into the rates of what the
 * cell keeps, in place: `rates` has one for every quantity of the configuration `Cfg`. That is the
 * stress for all materials but the damaged solid, which keeps its strain: there, a moment is the
 * strain that goes with it in the undamaged `material`, whatever its damage is by then.
 */
template <typename Cfg>
void stressToQuantities(const model::MaterialOf<Cfg>& material, Real<Cfg>* rates);
} // namespace seissol::sourceterm

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_PHYSICS_POINTSOURCE_H_
