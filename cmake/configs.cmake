# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# The configurations built into the executable, in the order of their ids. The first one is the one
# that EQUATIONS, NUMBER_OF_MECHANISMS, ORDER, PRECISION and NUMBER_OF_FUSED_SIMULATIONS describe;
# EXTRA_CONFIGS adds further ones by their name or by a named set of them (see
# cmake/confignames.cmake), e.g. elastic-o4-f32. With CONFIGS, its first configuration sets these
# variables (see cmake/process_users_input.cmake), and its others are the further ones.
#
# Sets, as lists with one entry per configuration:
#   SEISSOL_CONFIG_TYPES (the C++ type, named after the configuration, e.g. ConfigElasticO6F64),
#   SEISSOL_CONFIG_MATERIALS,
#   SEISSOL_CONFIG_SOLVERS (the solver of the material in this build, see SOLVER),
#   SEISSOL_CONFIG_MECHANISMS, SEISSOL_CONFIG_ORDERS, SEISSOL_CONFIG_PRECISIONS (single or double),
#   SEISSOL_CONFIG_SIMULATIONS, SEISSOL_CONFIG_NAMES (e.g. elastic-o6-f64);
# and SEISSOL_SOLVERS_USED, the solvers of all configurations, each once.

set(EXTRA_CONFIGS "" CACHE STRING
  "Further configurations to build into the executable, by name (e.g. elastic-o4-f32)")

seissol_expand_configs(_further_configs "${EXTRA_CONFIGS}")
set(_further_context "EXTRA_CONFIGS")
if (NOT "${CONFIGS}" STREQUAL "")
  if (NOT "${EXTRA_CONFIGS}" STREQUAL "")
    message(FATAL_ERROR "Give the configurations either as CONFIGS or as EXTRA_CONFIGS (with "
      "EQUATIONS, ORDER, ...), not both.")
  endif()
  set(_further_configs ${SEISSOL_CONFIGS_FURTHER})
  set(_further_context "CONFIGS")
endif()

set(SEISSOL_CONFIG_MATERIALS ${EQUATIONS})
set(SEISSOL_CONFIG_MECHANISMS ${NUMBER_OF_MECHANISMS})
set(SEISSOL_CONFIG_ORDERS ${ORDER})
set(SEISSOL_CONFIG_PRECISIONS ${PRECISION})
set(SEISSOL_CONFIG_SIMULATIONS ${NUMBER_OF_FUSED_SIMULATIONS})
seissol_config_name(_config_names ${EQUATIONS} ${NUMBER_OF_MECHANISMS} ${ORDER} ${PRECISION}
  ${NUMBER_OF_FUSED_SIMULATIONS})

foreach(_name IN LISTS _further_configs)
  seissol_parse_config_name(_config ${_name} ${_further_context})
  if (_name IN_LIST _config_names)
    message(FATAL_ERROR "${_further_context}: ${_name} is built already.")
  endif()
  list(APPEND _config_names ${_name})

  list(APPEND SEISSOL_CONFIG_MATERIALS ${_config_MATERIAL})
  list(APPEND SEISSOL_CONFIG_MECHANISMS ${_config_MECHANISMS})
  list(APPEND SEISSOL_CONFIG_ORDERS ${_config_ORDER})
  list(APPEND SEISSOL_CONFIG_PRECISIONS ${_config_PRECISION})
  list(APPEND SEISSOL_CONFIG_SIMULATIONS ${_config_SIMULATIONS})
endforeach()

set(SEISSOL_CONFIG_TYPES)
foreach(_name IN LISTS _config_names)
  seissol_config_type(_type ${_name})
  list(APPEND SEISSOL_CONFIG_TYPES ${_type})
endforeach()

list(LENGTH SEISSOL_CONFIG_TYPES SEISSOL_CONFIG_COUNT)
math(EXPR SEISSOL_CONFIG_LAST "${SEISSOL_CONFIG_COUNT} - 1")

# Whether each configuration factors its star (FACTORED_STAR): auto where the configuration needs it,
# which a material that varies inside a cell (and so a curved cell) does; SEISSOL_CONFIG_FACTORED_STARS
# holds TRUE or FALSE per configuration. A solver that does not declare the decomposition keeps its
# matrices whatever this says (see WavePropagation/Physics/OperatorLayout.h).
set(SEISSOL_CONFIG_FACTORED_STARS)
foreach(_name IN LISTS _config_names)
  if (SEISSOL_FACTORED_STAR STREQUAL "on")
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS TRUE)
  elseif (SEISSOL_FACTORED_STAR STREQUAL "off")
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS FALSE)
  elseif (MATERIAL_NODAL OR CURVILINEAR)
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS TRUE)
  else()
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS FALSE)
  endif()
endforeach()

# A material that varies inside a cell and curved cells assume one configuration in their setup;
# for now they need a build of exactly one configuration.
set(_single_configuration_options "")
foreach(_option MATERIAL_NODAL CURVILINEAR)
  if (${_option})
    list(APPEND _single_configuration_options "${_option}=ON")
  endif()
endforeach()
if (_single_configuration_options AND SEISSOL_CONFIG_COUNT GREATER 1)
  list(JOIN _single_configuration_options ", " _single_configuration_options)
  message(FATAL_ERROR
    "${_single_configuration_options} need a build of exactly one configuration for now; "
    "CONFIGS gives ${SEISSOL_CONFIG_COUNT}.")
endif()

# the solver of each configuration follows from its material, as SOLVER chooses it for the build
set(SEISSOL_CONFIG_SOLVERS)
foreach(_material IN LISTS SEISSOL_CONFIG_MATERIALS)
  seissol_solver_of(_solver ${_material})
  list(APPEND SEISSOL_CONFIG_SOLVERS ${_solver})
endforeach()

set(SEISSOL_SOLVERS_USED ${SEISSOL_CONFIG_SOLVERS})
list(REMOVE_DUPLICATES SEISSOL_SOLVERS_USED)

# (here, where the materials of the configurations are known)
if (CURVILINEAR AND "${SEISSOL_CONFIG_MATERIALS}" MATCHES "visco|poro")
  message(FATAL_ERROR
    "CURVILINEAR=ON is not available for ${SEISSOL_CONFIG_MATERIALS} yet: a curved cell takes "
    "the rate of the momentum in the weak form, and its volume term together with a source "
    "term has not been done.")
endif()

# (here, where the solvers of the configurations are known: SOLVER=auto gives a poroelastic one the
# space-time predictor)
if (WITH_GPU AND MATERIAL_NODAL AND "stp" IN_LIST SEISSOL_SOLVERS_USED)
  message(FATAL_ERROR
    "MATERIAL_NODAL=ON is not available for the space-time predictor (stp) on a GPU: the "
    "predictor at the samples keeps the whole space-time field of a cell at the sample points, "
    "and tensorforge asks for more shared memory for it than a block has (144 KiB against "
    "99 KiB on sm_120, order 6, double precision).")
endif()

if ((NOT SOLVER STREQUAL "auto") AND (NOT SOLVER IN_LIST SEISSOL_SOLVERS_USED))
  set(_materials ${SEISSOL_CONFIG_MATERIALS})
  list(REMOVE_DUPLICATES _materials)
  if (SOLVER STREQUAL "stp" AND "${_materials}" MATCHES "visco")
    message(FATAL_ERROR
      "SOLVER=stp cannot be combined with ${_materials} yet: the space-time predictor substitutes "
      "one entry per stiff source row, and relaxation needs several per row.")
  endif()
  message(FATAL_ERROR "SOLVER=${SOLVER}: no material of the build (${_materials}) can be advanced "
    "with it.")
endif()

set(SEISSOL_CONFIG_NAMES ${_config_names})

message(STATUS "Configurations: ${_config_names}")
set(_material_solvers)
foreach(_material _solver IN ZIP_LISTS SEISSOL_CONFIG_MATERIALS SEISSOL_CONFIG_SOLVERS)
  list(APPEND _material_solvers "${_material}: ${_solver}")
endforeach()
list(REMOVE_DUPLICATES _material_solvers)
string(REPLACE ";" ", " _material_solvers "${_material_solvers}")
message(STATUS "Solvers: ${_material_solvers}")
message(STATUS "Dynamic rupture quadrature rule: ${DR_QUAD_RULE}")
