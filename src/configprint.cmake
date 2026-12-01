# SPDX-FileCopyrightText: 2025 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

function(capitalize INARG OUTARG)
  string(REPLACE "_" ";" PARTS ${INARG})
  set(PREOUTARG "")
  foreach(PART IN LISTS PARTS)
    string(SUBSTRING ${PART} 0 1 FIRST)
    string(TOUPPER ${FIRST} FIRSTU)
    string(LENGTH ${PART} LEN)
    string(SUBSTRING ${PART} 1 ${LEN} NEXT)
    string(PREPEND NEXT ${FIRSTU})
    string(APPEND PREOUTARG ${NEXT})
  endforeach()
  set(${OUTARG} ${PREOUTARG} PARENT_SCOPE)
endfunction()

set (BUILDTYPE_STR "Cpu")
set (DEVICE_BACKEND_STR "None")
if (WITH_GPU)
  set (BUILDTYPE_STR "Gpu")
  if (DEVICE_BACKEND STREQUAL "cuda")
    set (DEVICE_BACKEND_STR "Cuda")
  endif()
  if (DEVICE_BACKEND STREQUAL "hip")
    set (DEVICE_BACKEND_STR "Hip")
  endif()
  if (DEVICE_BACKEND STREQUAL "hipsycl" OR DEVICE_BACKEND STREQUAL "acpp" OR DEVICE_BACKEND STREQUAL "oneapi")
    set (DEVICE_BACKEND_STR "Sycl")
  endif()
endif()

configure_file("Alignment.h.in"
               "${CMAKE_CURRENT_BINARY_DIR}/Alignment.h")

# the configurations built into the executable (cmake/configs.cmake): a type each, and the lists of
# them for Config.h
set(SEISSOL_CONFIG_STRUCTS "")
set(SEISSOL_CONFIG_LIST "")
set(SEISSOL_CONFIG_TYPE_NAMES "")
# the configurations each solver advances, for the instantiation of its kernels
set(SEISSOL_CONFIGS_LINEARCK "")
set(SEISSOL_CONFIGS_LINEARCKANELASTIC "")
set(SEISSOL_CONFIGS_STP "")
# the first configuration of each material, for what is instantiated per material
set(SEISSOL_CONFIGS_PER_MATERIAL "")
set(_seen_materials "")
foreach(IDX RANGE ${SEISSOL_CONFIG_LAST})
  foreach(FIELD TYPES MATERIALS SOLVERS MECHANISMS ORDERS PRECISIONS SIMULATIONS)
    list(GET SEISSOL_CONFIG_${FIELD} ${IDX} CONFIG_${FIELD})
  endforeach()

  capitalize(${CONFIG_MATERIALS} PARAMETER_MATERIAL)
  if (CONFIG_SOLVERS STREQUAL "linearck")
    set(PARAMETER_SOLVER "LinearCK")
  elseif (CONFIG_SOLVERS STREQUAL "linearckanelastic")
    set(PARAMETER_SOLVER "LinearCKAnelastic")
  elseif (CONFIG_SOLVERS STREQUAL "stp")
    set(PARAMETER_SOLVER "STP")
  else()
    message(FATAL_ERROR "Invalid solver: ${CONFIG_SOLVERS}")
  endif()
  if (CONFIG_PRECISIONS STREQUAL "single")
    set(PARAMETER_REALTYPE "F32")
  else()
    set(PARAMETER_REALTYPE "F64")
  endif()

  string(APPEND SEISSOL_CONFIG_STRUCTS
    "struct ${CONFIG_TYPES}\n"
    "    : ConfigOf<${CONFIG_ORDERS},\n"
    "               ${CONFIG_MECHANISMS},\n"
    "               model::MaterialType::${PARAMETER_MATERIAL},\n"
    "               RealType::${PARAMETER_REALTYPE},\n"
    "               ${CONFIG_SIMULATIONS},\n"
    "               SolverType::${PARAMETER_SOLVER}> {};\n")
  string(APPEND SEISSOL_CONFIG_LIST " X(::seissol::${CONFIG_TYPES})")
  list(APPEND SEISSOL_CONFIG_TYPE_NAMES "::seissol::${CONFIG_TYPES}")
  string(TOUPPER ${PARAMETER_SOLVER} PARAMETER_SOLVER_UPPER)
  string(APPEND SEISSOL_CONFIGS_${PARAMETER_SOLVER_UPPER} " X(::seissol::${CONFIG_TYPES})")
  # the material type of a configuration is given by its material and its relaxation mechanisms
  if (NOT "${CONFIG_MATERIALS}-${CONFIG_MECHANISMS}" IN_LIST _seen_materials)
    list(APPEND _seen_materials "${CONFIG_MATERIALS}-${CONFIG_MECHANISMS}")
    string(APPEND SEISSOL_CONFIGS_PER_MATERIAL " X(::seissol::${CONFIG_TYPES})")
  endif()
endforeach()
string(JOIN ", " SEISSOL_CONFIG_TYPE_LIST ${SEISSOL_CONFIG_TYPE_NAMES})

# the materials of SeisSol (SEISSOL_MATERIALS, cmake/confignames.cmake): their kinds with their names
# (model::MaterialType), and the headers of every material (WavePropagation/Physics/<material>/),
# which the wave propagation gathers in WavePropagation/Physics/Datastructures.h, Energy.h and
# WavePropagation/Solver/Setup.h; a new material only needs its folder and its name in the list
set(SEISSOL_MATERIAL_ENUMERATORS "")
set(SEISSOL_MATERIAL_NAMES "")
list(LENGTH SEISSOL_MATERIALS SEISSOL_MATERIAL_COUNT)
math(EXPR SEISSOL_MATERIAL_COUNT "${SEISSOL_MATERIAL_COUNT} + 1")
foreach(_aspect Datastructures Energy Setup)
  set(_includes_${_aspect} "")
endforeach()
foreach(_material IN LISTS SEISSOL_MATERIALS)
  capitalize(${_material} _enumerator)
  string(APPEND SEISSOL_MATERIAL_ENUMERATORS "  ${_enumerator},\n")
  string(APPEND SEISSOL_MATERIAL_NAMES
    "        {MaterialType::${_enumerator}, \"${_material}\"},\n")
endforeach()
# (the includes in order, as the checks of the includes want them)
set(_sorted_materials ${SEISSOL_MATERIALS})
list(SORT _sorted_materials)
foreach(_material IN LISTS _sorted_materials)
  foreach(_aspect Datastructures Energy Setup)
    string(APPEND _includes_${_aspect}
      "#include \"WavePropagation/Physics/${_material}/${_aspect}.h\"\n")
  endforeach()
endforeach()
configure_file("MaterialTypes.h.in"
               "${CMAKE_CURRENT_BINARY_DIR}/MaterialTypes.h")
foreach(_aspect Datastructures Energy Setup)
  string(TOUPPER ${_aspect} _guard)
  file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/Material${_aspect}.h" CONTENT
"// This file is automatically generated by the build process (src/configprint.cmake): the
// ${_aspect}.h of every material of SeisSol (SEISSOL_MATERIALS in cmake/confignames.cmake)
// DO NOT EDIT!

#ifndef SEISSOL_MATERIAL${_guard}_H_
#define SEISSOL_MATERIAL${_guard}_H_

// IWYU pragma: begin_exports
${_includes_${_aspect}}// IWYU pragma: end_exports

#endif // SEISSOL_MATERIAL${_guard}_H_
" @ONLY)
endforeach()

# the quadrature rule of the dynamic rupture faces, the same for all configurations
capitalize(${DR_QUAD_RULE} SEISSOL_DR_QUAD_RULE)

configure_file("Config.h.in"
               "${CMAKE_CURRENT_BINARY_DIR}/Config.h")

# Generate BuildInfo.cpp
include(GetGitRevisionDescription)

# get GIT info
git_describe(PACKAGE_GIT_VERSION --tags --always --dirty=\ \(dirty\) --broken=\ \(broken\))
if (${PACKAGE_GIT_VERSION} MATCHES "NOTFOUND")
  set(PACKAGE_GIT_VERSION "(unknown)")
  set(PACKAGE_GIT_HASH "(unknown)")
  set(PACKAGE_GIT_TIMESTAMP "9999-12-31T00:00:00+00:00")
else()
  get_git_commit_info(PACKAGE_GIT_HASH PACKAGE_GIT_TIMESTAMP)
endif()
string(SUBSTRING ${PACKAGE_GIT_TIMESTAMP} 0 4 PACKAGE_GIT_YEAR)

# write file and print info
configure_file("BuildInfo.cpp.in"
               "${CMAKE_CURRENT_BINARY_DIR}/BuildInfo.cpp")
message(STATUS "Version: " ${PACKAGE_GIT_VERSION})
message(STATUS "Last commit: ${PACKAGE_GIT_HASH} at ${PACKAGE_GIT_TIMESTAMP}")

add_library(seissol-config OBJECT
${CMAKE_CURRENT_BINARY_DIR}/BuildInfo.cpp
)

target_link_libraries(seissol-config PUBLIC seissol-common-properties)
