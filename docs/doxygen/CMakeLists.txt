# SPDX-FileCopyrightText: 2025 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

find_package(Doxygen REQUIRED)

# (the script completes the settings of the Doxyfile, as for the check of the comments)
add_custom_target(seissol-doxygen ALL
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/scripts/ci/doxygen.py"
        --doxygen "${DOXYGEN_EXECUTABLE}" --html "${CMAKE_CURRENT_BINARY_DIR}"
    COMMENT "Writing the pages of the code to ${CMAKE_CURRENT_BINARY_DIR}/html"
    VERBATIM)
