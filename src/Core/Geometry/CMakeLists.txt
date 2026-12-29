# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-geometry OBJECT
    AbsorbingLayer.cpp
    BoxMesh.cpp
    CellGeometry.cpp
    CellToVertexArray.cpp
    CellTransform.cpp
    Extrusion.cpp
    FaceMap.cpp
    FaceTransform.cpp
    GmshNodes.cpp
    IsoparametricTransform.cpp
    LayerDecay.cpp
    MeshReader.cpp
    MeshTools.cpp
    PUMLReader.cpp
    PartitioningLib.cpp
    PointGenerators.cpp
    PointMapper.cpp
    QueryGenerator.cpp
    TriangleTree.cpp
)

target_link_libraries(seissol-geometry PUBLIC seissol-common-properties)
# the meshes of PUML in HDF5, and the face maps in YAML
target_link_libraries(seissol-geometry PUBLIC seissol-dep-puml seissol-dep-hdf5 seissol-dep-yaml-cpp)
target_link_libraries(seissol-lib PUBLIC seissol-geometry)
