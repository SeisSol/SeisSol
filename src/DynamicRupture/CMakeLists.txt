# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-dynamicrupture OBJECT
    FaultGeometry.cpp
)

target_link_libraries(seissol-dynamicrupture PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-dynamicrupture)
