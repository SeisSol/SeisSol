// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_GEOMETRY_FACEMAP_H_
#define SEISSOL_SRC_CORE_GEOMETRY_FACEMAP_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/SegmentMap.h"
#include "Core/Geometry/AbsorbingLayer.h"

#include <cstdint>
#include <string>

namespace YAML {
class Node;
} // namespace YAML

namespace seissol {

/// From the tags of the faces in a mesh file to the types of the faces.
using FaceMap = SegmentMap<std::uint32_t, FaceType>;

/// The YAML file `path` with a face map (see docs/puml-mesh-format.rst). The run ends if there is
/// no such file.
YAML::Node loadFaceMap(const std::string& path);

/// The types of the faces that the face map `node` gives.
FaceMap parseFaceMap(const YAML::Node& node);

/// The layers that the face map `node` puts in front of the absorbing faces with some tags, by
/// these tags. What it does not say about one of them is as in `general`.
SegmentMap<std::uint32_t, initializer::parameters::AbsorbingLayer>
    parseAbsorbingLayers(const YAML::Node& node,
                         const initializer::parameters::AbsorbingLayer& general);

/// The face map of a run that gives none.
FaceMap defaultFaceMap();

} // namespace seissol
#endif // SEISSOL_SRC_CORE_GEOMETRY_FACEMAP_H_
