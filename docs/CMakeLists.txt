# SPDX-FileCopyrightText: 2025 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

find_package(Sphinx REQUIRED)

# writes the pages with the given builder of Sphinx, which reads conf.py, and the logo that it names,
# from a directory in the build tree
function(seissol_add_docs TARGET BUILDER)
  sphinx_add_docs(${TARGET} BUILDER ${BUILDER} SOURCE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/figures/logo-sans-darkred-border.svg
       DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}.cache/figures)
endfunction()

if (BUILD_DOCS)
  seissol_add_docs(seissol-docs html)
endif()

# (conf.py lists them)
if (BUILD_MAN)
  seissol_add_docs(seissol-man man)
  include(GNUInstallDirs)
  install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/seissol-man/ DESTINATION ${CMAKE_INSTALL_MANDIR}
          FILES_MATCHING REGEX "/man[0-9]/[^/]*[.][0-9]$")
endif()
