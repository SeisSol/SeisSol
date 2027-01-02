// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_INITPROCEDURE_CUBEGENERATOR_H_
#define SEISSOL_SRC_SIMULATION_INITPROCEDURE_CUBEGENERATOR_H_

#include "Core/Geometry/BoxMesh.h"
#include "Simulation/Parameters/CubeGeneratorParameters.h"

namespace seissol::initializer::initprocedure {

/**
 * The box of the cube generator of a run (see geometry::readBoxMesh()): centered at (cubetx,
 * cubety, cubetz) with the extent (cubesx, cubesy, cubesz), and with the boundary tags cubeminx to
 * cubemaxz at the ends of its axes, where 6 at both ends of an axis makes it periodic. It has cubex
 * x cubey x cubez cubes of the same size; or, with cubeh, cubes of about that size along the fault
 * (without one, everywhere), which grow from there to the ends of the box. The run ends if the
 * parameters describe no such box.
 */
geometry::BoxMeshSpec cubeGeneratorBox(const parameters::CubeGeneratorParameters& cube);

} // namespace seissol::initializer::initprocedure

#endif // SEISSOL_SRC_SIMULATION_INITPROCEDURE_CUBEGENERATOR_H_
