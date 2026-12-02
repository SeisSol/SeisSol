# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-monitoring OBJECT
    DeviceTimeline.cpp
    DeviceTimer.cpp
    EpochSynchronization.cpp
    FailureReport.cpp
    FlopCounter.cpp
    LoopStatistics.cpp
    Memory.cpp
    MiniSeisSolWriter.cpp
    RunSummary.cpp
    Stopwatch.cpp
    ThreadsPinningWriter.cpp
    Watchdog.cpp
)

target_link_libraries(seissol-monitoring PUBLIC seissol-common-properties)
# the NUMA domains of the pinning
target_link_libraries(seissol-monitoring PUBLIC seissol-dep-numa)
target_link_libraries(seissol-lib PUBLIC seissol-monitoring)
