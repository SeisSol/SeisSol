# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-modules OBJECT
    Module.cpp
    Modules.cpp
    OutputWorker.cpp
)

# A run that starts later has the synchronization points of one from the start: sums of the interval,
# each rounded, which -ffast-math would make a product of (Module::syncPointAfter()).
set_source_files_properties(Module.cpp PROPERTIES COMPILE_OPTIONS "${IEEE_MATH_OPTIONS}")

target_link_libraries(seissol-modules PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PUBLIC seissol-modules)
