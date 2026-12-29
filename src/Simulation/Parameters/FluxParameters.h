// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_PARAMETERS_FLUXPARAMETERS_H_
#define SEISSOL_SRC_SIMULATION_PARAMETERS_FLUXPARAMETERS_H_

#include "Core/Data/ParameterReader.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <optional>
#include <string>
#include <vector>

namespace YAML {
class Node;
} // namespace YAML

namespace seissol::initializer::parameters {

/// The flux that numflux<suffix> names in `reader`, with its parts fluxgpart<suffix>,
/// fluxrpart<suffix> and fluxdamping<suffix>; the parameter file and the entries of the face map
/// give them alike (suffix "" or "nearfault").
FluxSetting readFluxSetting(ParameterReader* reader, const std::string& suffix);

/// The rules for the flux of regular faces in the face map `node`: its entries of regular faces
/// that are maps, select faces by their "tags", their mesh "groups", or both, and give the flux
/// keys of the parameter file (numflux, numfluxnearfault, fluxgpart, ...), in their order.
std::vector<FaceFluxRule> parseFaceFluxRules(const YAML::Node& node);

/// The rules of the face map in the YAML file `path`, none without a file.
std::vector<FaceFluxRule> readFaceFluxRules(const std::optional<std::string>& path);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_SIMULATION_PARAMETERS_FLUXPARAMETERS_H_
