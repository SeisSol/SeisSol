// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_PARAMETERS_CUBEGENERATORPARAMETERS_H_
#define SEISSOL_SRC_SIMULATION_PARAMETERS_CUBEGENERATORPARAMETERS_H_

#include "Core/Data/ParameterReader.h"

namespace seissol::initializer::parameters {

/**
 * The box that the cube generator meshes (meshgenerator = cubegenerator, see
 * geometry::readBoxMesh()): the boundary tags at the lower and the upper end of each axis (6 at
 * both ends makes an axis periodic), the cubes along each axis (each cut into six tetrahedra), the
 * extent of the box, and its center.
 */
struct CubeGeneratorParameters {
  unsigned int cubeMinX{6};
  unsigned int cubeMaxX{6};
  unsigned int cubeMinY{6};
  unsigned int cubeMaxY{6};
  unsigned int cubeMinZ{6};
  unsigned int cubeMaxZ{6};
  unsigned int cubeX{2};
  unsigned int cubeY{2};
  unsigned int cubeZ{2};
  double cubeSx{100};
  double cubeSy{100};
  double cubeSz{100};
  double cubeTx{0};
  double cubeTy{0};
  double cubeTz{0};
};

CubeGeneratorParameters readCubeGeneratorParameters(ParameterReader* baseReader);
void discardCubeGeneratorParameters(ParameterReader* baseReader);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_SIMULATION_PARAMETERS_CUBEGENERATORPARAMETERS_H_
