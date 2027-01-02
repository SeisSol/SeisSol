// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CubeGenerator.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxGrid.h"
#include "Core/Geometry/BoxMesh.h"
#include "Simulation/Parameters/CubeGeneratorParameters.h"

#include <array>
#include <cstddef>
#include <utils/logger.h>

namespace seissol::initializer::initprocedure {

namespace {

/// The boundary tag of the cube generator for a periodic axis, on both of its ends.
constexpr unsigned int PeriodicCubeTag = 6;

} // namespace

geometry::BoxMeshSpec cubeGeneratorBox(const parameters::CubeGeneratorParameters& cube) {
  const std::array<std::array<unsigned int, 2>, Cell::Dim> tags{{{cube.cubeMinX, cube.cubeMaxX},
                                                                 {cube.cubeMinY, cube.cubeMaxY},
                                                                 {cube.cubeMinZ, cube.cubeMaxZ}}};
  const std::array<double, Cell::Dim> extent{cube.cubeSx, cube.cubeSy, cube.cubeSz};
  const std::array<double, Cell::Dim> center{cube.cubeTx, cube.cubeTy, cube.cubeTz};

  geometry::BoxMeshSpec spec;
  spec.cubes = {cube.cubeX, cube.cubeY, cube.cubeZ};
  spec.mirrored = cube.cubeMirror;
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    const bool lower = tags[d][0] == PeriodicCubeTag;
    const bool upper = tags[d][1] == PeriodicCubeTag;
    if (lower != upper) {
      logError() << "The cube generator makes an axis periodic with the boundary tag 6 at both of"
                 << "its ends; axis" << d << "has it at one end only.";
    }
    spec.periodic[d] = lower;
    spec.boundaryTags[d] = {tags[d][0], tags[d][1]};
    spec.extent[d] = extent[d];
    spec.origin[d] = center[d] - extent[d] / 2;
    if (cube.cubeH > 0) {
      spec.planes[d] = geometry::gridPlanes({.lower = spec.origin[d],
                                             .upper = spec.origin[d] + extent[d],
                                             .marks = cube.cubeFault[d],
                                             .size = cube.cubeH,
                                             .growth = cube.cubeGrowth});
      spec.cubes[d] = spec.planes[d].size() - 1;
    }
  }

  if (!cube.cubeFault[0].empty()) {
    geometry::BoxFault fault;
    fault.tag = cube.cubeFaultTag;
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      // the grid planes at the ends of the fault, which only cubes of a given number can miss
      const auto& ends = cube.cubeFault[d];
      const auto planes = geometry::boxPlanes(spec, d);
      const std::array<double, 2> bounds{ends.front(), ends.back()};
      for (std::size_t end = 0; end < bounds.size(); ++end) {
        const auto plane = geometry::planeAt(planes, bounds[end]);
        if (!plane.has_value()) {
          logError() << "The fault of the cube generator has to end at grid planes of the box, and"
                     << bounds[end] << "along axis" << d << "is none of them:" << planes
                     << "; with cubeh, they lie where the fault needs them.";
        }
        fault.planes[d][end] = plane.value_or(0);
      }
    }
    spec.faults.push_back(fault);
  }
  return spec;
}

} // namespace seissol::initializer::initprocedure
