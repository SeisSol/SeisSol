// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CubeGeneratorParameters.h"

#include "Simulation/Parameters/ParameterReader.h"

namespace seissol::initializer::parameters {

CubeGeneratorParameters readCubeGeneratorParameters(ParameterReader* baseReader) {
  const CubeGeneratorParameters defaults{};
  auto* reader = baseReader->readSubNode("cubegenerator");
  // the extent along all axes at once, which those along an axis replace
  const double cubeS = reader->readWithDefault("cubes", defaults.cubeSx);
  return CubeGeneratorParameters{.cubeMinX = reader->readWithDefault("cubeminx", defaults.cubeMinX),
                                 .cubeMaxX = reader->readWithDefault("cubemaxx", defaults.cubeMaxX),
                                 .cubeMinY = reader->readWithDefault("cubeminy", defaults.cubeMinY),
                                 .cubeMaxY = reader->readWithDefault("cubemaxy", defaults.cubeMaxY),
                                 .cubeMinZ = reader->readWithDefault("cubeminz", defaults.cubeMinZ),
                                 .cubeMaxZ = reader->readWithDefault("cubemaxz", defaults.cubeMaxZ),
                                 .cubeX = reader->readWithDefault("cubex", defaults.cubeX),
                                 .cubeY = reader->readWithDefault("cubey", defaults.cubeY),
                                 .cubeZ = reader->readWithDefault("cubez", defaults.cubeZ),
                                 .cubeSx = reader->readWithDefault("cubesx", cubeS),
                                 .cubeSy = reader->readWithDefault("cubesy", cubeS),
                                 .cubeSz = reader->readWithDefault("cubesz", cubeS),
                                 .cubeTx = reader->readWithDefault("cubetx", defaults.cubeTx),
                                 .cubeTy = reader->readWithDefault("cubety", defaults.cubeTy),
                                 .cubeTz = reader->readWithDefault("cubetz", defaults.cubeTz)};
}

void discardCubeGeneratorParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("cubegenerator");
  reader->markUnused({"cubegenerator",
                      "cubeminx",
                      "cubemaxx",
                      "cubeminy",
                      "cubemaxy",
                      "cubeminz",
                      "cubemaxz",
                      "cubex",
                      "cubey",
                      "cubez",
                      "cubes",
                      "cubesx",
                      "cubesy",
                      "cubesz",
                      "cubetx",
                      "cubety",
                      "cubetz"});
}
} // namespace seissol::initializer::parameters
