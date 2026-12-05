# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-memory OBJECT
    DataCollector.cpp
    Descriptor/Faces.cpp
    GlobalData.cpp
    HostData.cpp
    HostSnapshot.cpp
    MemoryAllocator.cpp
)

target_link_libraries(seissol-memory PUBLIC seissol-common-properties)
# the high-bandwidth memory
target_link_libraries(seissol-memory PUBLIC seissol-dep-memkind)
target_link_libraries(seissol-lib PUBLIC seissol-memory)
