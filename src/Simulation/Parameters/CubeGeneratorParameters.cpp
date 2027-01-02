// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CubeGeneratorParameters.h"

#include "Core/Common/Constants.h"
#include "Core/Data/ParameterReader.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::parameters {

CubeGeneratorParameters readCubeGeneratorParameters(ParameterReader* baseReader) {
  const CubeGeneratorParameters defaults{};
  auto* reader = baseReader->readSubNode("cubegenerator");
  // the extent along all axes at once, which those along an axis replace
  const double cubeS = reader->readWithDefault("cubes", defaults.cubeSx);

  // the cubes either by their size or by their number
  const double cubeH = reader->readWithDefault("cubeh", defaults.cubeH);
  if (cubeH < 0) {
    logError() << "The size of the cubes, cubeh, has to be above 0; got" << cubeH << ".";
  }
  if (cubeH > 0) {
    for (const auto* field : {"cubex", "cubey", "cubez"}) {
      if (reader->hasField(field)) {
        logError() << "The cube generator takes either the size of the cubes (cubeh) or their"
                   << "number (cubex, cubey, cubez); both cubeh and" << field << "are given.";
      }
    }
  } else {
    reader->markUnused({"cubegrowth"});
  }

  const std::array<std::string, Cell::Dim> faultFields{"cubefaultx", "cubefaulty", "cubefaultz"};
  auto cubeFault = defaults.cubeFault;
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    cubeFault[d] = reader->readList<double>(faultFields[d]);
  }
  const auto given =
      std::ranges::count_if(cubeFault, [](const auto& ends) { return !ends.empty(); });
  const bool hasFault = given > 0;
  if (hasFault) {
    // (a single coordinate along the normal of the fault)
    const auto normals =
        std::ranges::count_if(cubeFault, [](const auto& ends) { return ends.size() == 1; });
    const bool ascending = std::ranges::all_of(cubeFault, [](const auto& ends) {
      return ends.size() == 1 || (ends.size() == 2 && ends[0] < ends[1]);
    });
    if (normals != 1 || !ascending) {
      logError() << "The fault of the cube generator is a rectangle in a plane across one axis: of"
                 << "cubefaultx, cubefaulty and cubefaultz, two have to give its two ends along"
                 << "that axis, the smaller one first, and one its only coordinate.";
    }
  } else {
    reader->markUnused({"cubefaulttag"});
  }

  return CubeGeneratorParameters{
      .cubeMinX = reader->readWithDefault("cubeminx", defaults.cubeMinX),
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
      .cubeTz = reader->readWithDefault("cubetz", defaults.cubeTz),
      .cubeH = cubeH,
      .cubeGrowth = reader->readWithDefault("cubegrowth", defaults.cubeGrowth),
      .cubeFault = cubeFault,
      .cubeFaultTag = reader->readWithDefault("cubefaulttag", defaults.cubeFaultTag),
      .cubeMirror = reader->readWithDefault("cubemirror", hasFault)};
}

void discardCubeGeneratorParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("cubegenerator");
  reader->markUnused({"cubegenerator", "cubeminx",   "cubemaxx",     "cubeminy",   "cubemaxy",
                      "cubeminz",      "cubemaxz",   "cubex",        "cubey",      "cubez",
                      "cubes",         "cubesx",     "cubesy",       "cubesz",     "cubetx",
                      "cubety",        "cubetz",     "cubeh",        "cubegrowth", "cubefaultx",
                      "cubefaulty",    "cubefaultz", "cubefaulttag", "cubemirror"});
}
} // namespace seissol::initializer::parameters
