# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-data OBJECT
    ParameterReader.cpp
    RangeList.cpp
)

target_link_libraries(seissol-data PUBLIC seissol-common-properties)
# the parameter files in YAML
target_link_libraries(seissol-data PUBLIC seissol-dep-yaml-cpp)
target_link_libraries(seissol-lib PUBLIC seissol-data)
