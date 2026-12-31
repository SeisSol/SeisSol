# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-common OBJECT
    ConfigRegistry.cpp
    ConfigValue.cpp
    Filesystem.cpp
    FromChars.cpp
    IntegerMaskParser.cpp
    Json.cpp
    NumberText.cpp
    RunId.cpp
)

target_link_libraries(seissol-common PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-common)
