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

# The variants of the configurations: where the build lets the material vary inside a cell
# (MATERIAL_NODAL) or lets a cell be curved (CURVILINEAR), a configuration whose material allows it
# gets a companion that does, named after it: <name>-nodal, <name>-curved. A run names the
# configurations of the list (the bases); a cell computes in the base of its mesh group, or in a
# companion of it where it needs one (see OperatorVariant and initializer::closeVariants).
# SEISSOL_CONFIG_VARIANTS holds standard, nodal or curved per configuration, SEISSOL_CONFIG_BASES
# the index of its base.
set(SEISSOL_CONFIG_VARIANTS)
set(SEISSOL_CONFIG_BASES)
list(LENGTH _config_names _base_count)
math(EXPR _base_last "${_base_count} - 1")
foreach(_base RANGE ${_base_last})
  list(APPEND SEISSOL_CONFIG_VARIANTS standard)
  list(APPEND SEISSOL_CONFIG_BASES ${_base})
endforeach()
set(_curved_skipped)
set(_nodal_skipped)
set(_nodal_unsupported)
foreach(_base RANGE ${_base_last})
  foreach(FIELD MATERIALS MECHANISMS ORDERS PRECISIONS SIMULATIONS)
    list(GET SEISSOL_CONFIG_${FIELD} ${_base} _base_${FIELD})
  endforeach()
  list(GET _config_names ${_base} _base_name)
  seissol_solver_of(_base_solver ${_base_MATERIALS})
  set(_variants)
  if (MATERIAL_NODAL)
    if (WITH_GPU AND _base_solver STREQUAL "stp")
      # the predictor at the samples keeps the whole space-time field of a cell at the sample
      # points, and tensorforge asks for more shared memory for it than a block has (144 KiB
      # against 99 KiB on sm_120, order 6, double precision)
      list(APPEND _nodal_skipped ${_base_name})
    elseif (_base_solver STREQUAL "nonlinearck")
      # the operator of a damaged material follows its state, at the points its step samples, from
      # the material of the cell; a material that varies inside the cell is not done for it
      list(APPEND _nodal_unsupported ${_base_name})
    else()
      list(APPEND _variants nodal)
    endif()
  endif()
  if (CURVILINEAR)
    if (NOT _base_MATERIALS MATCHES "^(elastic|acoustic)$")
      # a curved face applies its flux at its nodes, as scalars of the face per point, which only
      # the isotropic media without memory variables have; and a curved cell takes the rate of the
      # momentum in the weak form, whose volume term together with a source term has not been done
      list(APPEND _curved_skipped ${_base_name})
    else()
      list(APPEND _variants curved)
    endif()
  endif()
  foreach(_variant IN LISTS _variants)
    list(APPEND _config_names "${_base_name}-${_variant}")
    foreach(FIELD MATERIALS MECHANISMS ORDERS PRECISIONS SIMULATIONS)
      list(APPEND SEISSOL_CONFIG_${FIELD} ${_base_${FIELD}})
    endforeach()
    list(APPEND SEISSOL_CONFIG_VARIANTS ${_variant})
    list(APPEND SEISSOL_CONFIG_BASES ${_base})
  endforeach()
endforeach()
# a build of damaged configurations alone does not compile yet: the code every configuration runs
# names kernels of the linear solvers that the nonlinear one has none of
set(_linear_bases 0)
foreach(_base RANGE ${_base_last})
  list(GET SEISSOL_CONFIG_MATERIALS ${_base} _material)
  seissol_solver_of(_solver ${_material})
  if (NOT _solver STREQUAL "nonlinearck")
    math(EXPR _linear_bases "${_linear_bases} + 1")
  elseif (WITH_GPU)
    # the nonlinear solver has no device paths yet
    message(FATAL_ERROR "The damaged configurations run on the host only for now; leave them out "
      "of a build for a GPU (see docs/damage.rst).")
  endif()
endforeach()
if (_linear_bases EQUAL 0)
  message(FATAL_ERROR "A build with damaged configurations needs a configuration of a linear "
    "solver besides them for now, e.g. CONFIGS=elastic-o4-f64;damage-o4-f64 (see docs/damage.rst).")
endif()

if (_nodal_skipped)
  message(WARNING "MATERIAL_NODAL=ON: no variant with a material that varies inside a cell for "
    "${_nodal_skipped}: the space-time predictor at the samples does not fit into a block of a GPU.")
endif()
if (_nodal_unsupported)
  message(WARNING "MATERIAL_NODAL=ON: no variant with a material that varies inside a cell for "
    "${_nodal_unsupported}: the operator of a damaged material follows its state, from the "
    "material of the cell.")
endif()
if (_curved_skipped)
  list(LENGTH _curved_skipped _curved_skipped_count)
  if (_curved_skipped_count EQUAL _base_count)
    message(FATAL_ERROR "CURVILINEAR=ON is not available for ${_curved_skipped} yet: curved cells "
      "are done for the elastic and the acoustic medium (a curved face applies its flux as scalars "
      "of the face per point, and a curved cell takes the rate of the momentum in the weak form, "
      "whose volume term together with a source term has not been done).")
  endif()
  message(WARNING "CURVILINEAR=ON: no companion with curved cells for ${_curved_skipped}: curved "
    "cells are done for the elastic and the acoustic medium. A mesh with a curved cell of them is "
    "refused.")
endif()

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
# and the shape a configuration applies the operator at its samples in (MATERIAL_OPERATOR): a
# curved one assembles it, since its metric is folded into the operator at every point once per
# kernel, where the factored form would fold it at every application
set(SEISSOL_CONFIG_MATERIAL_OPERATORS)
foreach(_variant IN LISTS SEISSOL_CONFIG_VARIANTS)
  if (NOT _variant STREQUAL "standard" OR SEISSOL_FACTORED_STAR STREQUAL "on")
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS TRUE)
  else()
    list(APPEND SEISSOL_CONFIG_FACTORED_STARS FALSE)
  endif()
  if (_variant STREQUAL "curved")
    list(APPEND SEISSOL_CONFIG_MATERIAL_OPERATORS assembled)
  else()
    list(APPEND SEISSOL_CONFIG_MATERIAL_OPERATORS ${MATERIAL_OPERATOR})
  endif()
endforeach()

# the solver of each configuration follows from its material, as SOLVER chooses it for the build
set(SEISSOL_CONFIG_SOLVERS)
foreach(_material IN LISTS SEISSOL_CONFIG_MATERIALS)
  seissol_solver_of(_solver ${_material})
  list(APPEND SEISSOL_CONFIG_SOLVERS ${_solver})
endforeach()

set(SEISSOL_SOLVERS_USED ${SEISSOL_CONFIG_SOLVERS})
list(REMOVE_DUPLICATES SEISSOL_SOLVERS_USED)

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
