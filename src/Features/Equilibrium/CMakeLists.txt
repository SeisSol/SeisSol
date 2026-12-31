# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-equilibrium OBJECT
    Output/RestMonitor.cpp
    Setup/EquilibriumFeature.cpp
    Setup/ReadParameters.cpp
    Setup/StartState.cpp
    Setup/StressModel.cpp
    Solver/Damping.cpp
    Solver/EquilibriumRecorder.cpp
    Solver/EquilibriumStage.cpp
)

target_link_libraries(seissol-equilibrium PUBLIC seissol-common-properties)
# a feature uses the wave propagation, and the core below it
target_link_libraries(seissol-equilibrium PUBLIC seissol-wavepropagation)
target_link_libraries(seissol-lib PUBLIC seissol-equilibrium)
