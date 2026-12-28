# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-memory OBJECT
    Descriptor/Boundary.cpp
    Descriptor/DynamicRupture.cpp
    Descriptor/LTS.cpp
    Descriptor/Surface.cpp
    GlobalData.cpp
    HostData.cpp
    HostSnapshot.cpp
    MemoryAllocator.cpp
)

target_link_libraries(seissol-memory PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-memory)
