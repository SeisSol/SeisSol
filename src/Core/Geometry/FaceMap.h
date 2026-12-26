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

#include <string>

namespace YAML {
class Node;
} // namespace YAML

namespace seissol {

/// From the tags of the faces in a mesh file to the types of the faces.
using FaceMap = SegmentMap<uint32_t, FaceType>;

FaceMap parseFaceMap(const YAML::Node& node);

//! @brief The face map in the YAML file @p path , as parseFaceMap() reads it.
FaceMap readFaceMap(const std::string& path);

FaceMap defaultFaceMap();

} // namespace seissol
#endif // SEISSOL_SRC_CORE_GEOMETRY_FACEMAP_H_
