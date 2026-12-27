# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-sponge OBJECT
    Setup/ReadParameters.cpp
    Setup/SpongeFeature.cpp
    Solver/SpongeRecorder.cpp
    Solver/SpongeStage.cpp
)

target_link_libraries(seissol-sponge PUBLIC seissol-common-properties)
# a feature uses the wave propagation, and the core below it
target_link_libraries(seissol-sponge PUBLIC seissol-wavepropagation)
target_link_libraries(seissol-lib PUBLIC seissol-sponge)
