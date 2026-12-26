// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_INITIALIZER_PREFLIGHTSCRIPTS_H_
#define SEISSOL_SRC_INITIALIZER_PREFLIGHTSCRIPTS_H_

#include "Common/Json.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::geometry {
struct MeshFileSample;
} // namespace seissol::geometry

namespace seissol::initializer::parameters {
struct SeisSolParameters;
} // namespace seissol::initializer::parameters

namespace seissol::initializer {

/// What the check of a run finds out about its scripts.
struct ScriptFindings {
  /// Per script, with the parameter that names it: what is known of each of its checks, and of the
  /// conditions of the run on its materials.
  json::Value scripts{json::Value::array()};
  /// What keeps the run from starting.
  std::vector<std::string> problems;
};

/// How many cells of a mesh the materials are evaluated in at most: all of a small mesh.
inline constexpr std::size_t MostCellsEvaluated = 100000;

/// Looks for the checks of the scripts of a run that do not hold on its mesh, and for the materials
/// it cannot compute with, before it starts. `mesh` is what is known of its mesh, if anything, with
/// the cells to evaluate the materials in; `restarted` if it continues from a checkpoint.
///
/// A check holds if that follows (expr::prove()) from the box and the groups of the mesh, from the
/// simulated time and from what the data grids hold; for a material, also if it holds at all points
/// at which the run evaluates it, in every cell of the mesh. It fails if it holds nowhere; for a
/// material, also if it does not hold at one of these points. If neither is known, it is open: the
/// run tests it.
///
/// On one process, without MPI and without a device.
ScriptFindings checkScripts(const parameters::SeisSolParameters& parameters,
                            const std::optional<geometry::MeshFileSample>& mesh,
                            bool restarted);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_PREFLIGHTSCRIPTS_H_
