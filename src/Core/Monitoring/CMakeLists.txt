# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-monitoring OBJECT
    FlopCounter.cpp
    LoopStatistics.cpp
    MiniSeisSolWriter.cpp
    Stopwatch.cpp
    ThreadsPinningWriter.cpp
)

target_link_libraries(seissol-monitoring PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-monitoring)
