# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-simulation OBJECT
    Bench/ClusterBench.cpp
    Bench/EngineBench.cpp
    Bench/KernelBench.cpp
    Bench/LoopBench.cpp
    Bench/Proxy.cpp
    Bench/SyntheticData.cpp
    BuiltConfigs.cpp
    EnergyOutput.cpp
    Estimator.cpp
    InitProcedure/Init.cpp
    InitProcedure/InitIO.cpp
    InitProcedure/InitLayout.cpp
    InitProcedure/InitMesh.cpp
    InitProcedure/InitModel.cpp
    InitProcedure/InitSideConditions.cpp
    InitProcedure/Internal/Boundary.cpp
    InitProcedure/Internal/ConfigBoundaryCheck.cpp
    InitProcedure/Internal/FaceTypeCheck.cpp
    InitProcedure/Internal/Recording.cpp
    InitProcedure/Internal/Scratchpads.cpp
    MemoryManager.cpp
    Parameters/CubeGeneratorParameters.cpp
    Parameters/DRParameters.cpp
    Parameters/InitializationParameters.cpp
    Parameters/LtsParameters.cpp
    Parameters/MeshParameters.cpp
    Parameters/ModelParameters.cpp
    Parameters/OutputParameters.cpp
    Parameters/ParameterOverrides.cpp
    Parameters/ParameterReader.cpp
    Parameters/SeisSolParameters.cpp
    Parameters/SourceParameters.cpp
    Preflight.cpp
    PreflightMesh.cpp
    Simulator.cpp
)

target_link_libraries(seissol-simulation PUBLIC seissol-common-properties)
# the composition includes all of SeisSol, and the libraries those take along
get_property(SEISSOL_CORE_TARGETS GLOBAL PROPERTY SEISSOL_CORE_TARGETS)
target_link_libraries(seissol-simulation PUBLIC
    ${SEISSOL_CORE_TARGETS} seissol-wavepropagation seissol-dynamicrupture
    seissol-initialconditions seissol-plasticity seissol-sourceterm seissol-timemirror)
# the models of easi (preflight), the meshes in HDF5, and the parameter files in YAML
target_link_libraries(seissol-simulation PUBLIC seissol-dep-easi seissol-dep-hdf5 seissol-dep-yaml-cpp)
target_link_libraries(seissol-lib PUBLIC seissol-simulation)
