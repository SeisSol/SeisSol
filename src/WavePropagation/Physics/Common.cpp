// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "WavePropagation/Physics/Common.h"

#include "Core/Geometry/MeshDefinition.h"
#include "GeneratedCode/init.h"

#include <array>

namespace seissol::model {

void getBondMatrix(const CoordinateT& normal,
                   const CoordinateT& tangent1,
                   const CoordinateT& tangent2,
                   std::array<double, 36>& matN) {
  matN[0 * 6 + 0] = normal[0] * normal[0];
  matN[0 * 6 + 1] = normal[1] * normal[1];
  matN[0 * 6 + 2] = normal[2] * normal[2];
  matN[0 * 6 + 3] = 2 * normal[2] * normal[1];
  matN[0 * 6 + 4] = 2 * normal[2] * normal[0];
  matN[0 * 6 + 5] = 2 * normal[1] * normal[0];
  matN[1 * 6 + 0] = tangent1[0] * tangent1[0];
  matN[1 * 6 + 1] = tangent1[1] * tangent1[1];
  matN[1 * 6 + 2] = tangent1[2] * tangent1[2];
  matN[1 * 6 + 3] = 2 * tangent1[2] * tangent1[1];
  matN[1 * 6 + 4] = 2 * tangent1[2] * tangent1[0];
  matN[1 * 6 + 5] = 2 * tangent1[1] * tangent1[0];
  matN[2 * 6 + 0] = tangent2[0] * tangent2[0];
  matN[2 * 6 + 1] = tangent2[1] * tangent2[1];
  matN[2 * 6 + 2] = tangent2[2] * tangent2[2];
  matN[2 * 6 + 3] = 2 * tangent2[2] * tangent2[1];
  matN[2 * 6 + 4] = 2 * tangent2[2] * tangent2[0];
  matN[2 * 6 + 5] = 2 * tangent2[1] * tangent2[0];

  matN[3 * 6 + 0] = tangent1[0] * tangent2[0];
  matN[3 * 6 + 1] = tangent1[1] * tangent2[1];
  matN[3 * 6 + 2] = tangent1[2] * tangent2[2];
  matN[3 * 6 + 3] = tangent1[1] * tangent2[2] + tangent1[2] * tangent2[1];
  matN[3 * 6 + 4] = tangent1[0] * tangent2[2] + tangent1[2] * tangent2[0];
  matN[3 * 6 + 5] = tangent1[1] * tangent2[0] + tangent1[0] * tangent2[1];
  matN[4 * 6 + 0] = normal[0] * tangent2[0];
  matN[4 * 6 + 1] = normal[1] * tangent2[1];
  matN[4 * 6 + 2] = normal[2] * tangent2[2];
  matN[4 * 6 + 3] = normal[1] * tangent2[2] + normal[2] * tangent2[1];
  matN[4 * 6 + 4] = normal[0] * tangent2[2] + normal[2] * tangent2[0];
  matN[4 * 6 + 5] = normal[1] * tangent2[0] + normal[0] * tangent2[1];
  matN[5 * 6 + 0] = normal[0] * tangent1[0];
  matN[5 * 6 + 1] = normal[1] * tangent1[1];
  matN[5 * 6 + 2] = normal[2] * tangent1[2];
  matN[5 * 6 + 3] = normal[1] * tangent1[2] + normal[2] * tangent1[1];
  matN[5 * 6 + 4] = normal[0] * tangent1[2] + normal[2] * tangent1[0];
  matN[5 * 6 + 5] = normal[1] * tangent1[0] + normal[0] * tangent1[1];
}

} // namespace seissol::model
