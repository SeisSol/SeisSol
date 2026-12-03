# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-geometry OBJECT
    CellGeometry.cpp
    CellTransform.cpp
    FaceMap.cpp
    FaceTransform.cpp
    GmshNodes.cpp
    IsoparametricTransform.cpp
    MeshReader.cpp
    MeshTools.cpp
    PUMLReader.cpp
    PartitioningLib.cpp
    PointMapper.cpp
)

target_link_libraries(seissol-geometry PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-geometry)
