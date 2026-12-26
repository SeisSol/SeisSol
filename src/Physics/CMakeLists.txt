# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-physics OBJECT
    InstantaneousTimeMirrorManager.cpp
    Scenario/PlaneWave.cpp
    Scenario/Registry.cpp
    Scenario/Scenarios.cpp
    Scenario/ScriptedScenario.cpp
    ScriptDomain.cpp
    ScriptField.cpp
    ScriptScope.cpp
    GhostState.cpp
    NonlinearDirichlet.cpp
)

target_link_libraries(seissol-physics PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-physics)
