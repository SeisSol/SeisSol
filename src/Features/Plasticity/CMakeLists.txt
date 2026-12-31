# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-plasticity OBJECT
    Output/PlasticMoment.cpp
    Setup/PlasticityFeature.cpp
    Setup/PlasticityModel.cpp
    Setup/PlasticityPointGenerator.cpp
    Setup/ReadParameters.cpp
    Solver/Plasticity.cpp
    Solver/PlasticityRecorder.cpp
    Solver/PlasticityStage.cpp
    Solver/Storage.cpp
)

target_link_libraries(seissol-plasticity PUBLIC seissol-common-properties)
# a feature uses the wave propagation, and the core below it
target_link_libraries(seissol-plasticity PUBLIC seissol-wavepropagation)
target_link_libraries(seissol-lib PUBLIC seissol-plasticity)

# The loops over the nodes of a cell take square roots, and select by whether a node yields: GCC and
# Clang vectorize them only if a square root need not set errno, and GCC only if it may evaluate both
# sides of a selection (which could raise a floating-point exception that the source does not).
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(Solver/Plasticity.cpp PROPERTIES
        COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
endif()
