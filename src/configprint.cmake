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
foreach(_solver IN LISTS SEISSOL_SOLVERS)
  string(TOUPPER ${_solver} _upper)
  set(SEISSOL_CONFIGS_${_upper} "")
endforeach()
# the first configuration of each material, for what is instantiated per material
set(SEISSOL_CONFIGS_PER_MATERIAL "")
# every configuration with the kind of its solver
set(SEISSOL_CONFIGS_WITH_SOLVERS "")
set(_seen_materials "")
foreach(IDX RANGE ${SEISSOL_CONFIG_LAST})
  foreach(FIELD TYPES MATERIALS SOLVERS MECHANISMS ORDERS PRECISIONS SIMULATIONS FACTORED_STARS
          VARIANTS)
    list(GET SEISSOL_CONFIG_${FIELD} ${IDX} CONFIG_${FIELD})
  endforeach()
  # a companion of a configuration (cmake/configs.cmake) says which
  set(CONFIG_VARIANT_ARGUMENT "")
  if (CONFIG_VARIANTS STREQUAL "nodal")
    set(CONFIG_VARIANT_ARGUMENT ",\n               OperatorVariant::Nodal")
  elseif (CONFIG_VARIANTS STREQUAL "curved")
    set(CONFIG_VARIANT_ARGUMENT ",\n               OperatorVariant::Curved")
  endif()

  capitalize(${CONFIG_MATERIALS} PARAMETER_MATERIAL)
  # what a configuration decides for itself (cmake/configs.cmake), where it differs from ConfigOf
  set(CONFIG_OWN "")
  if (CONFIG_FACTORED_STARS)
    string(APPEND CONFIG_OWN "  static constexpr bool FactoredStar = true;\n")
  endif()
  if (NOT CONFIG_SOLVERS IN_LIST SEISSOL_SOLVERS)
    message(FATAL_ERROR "Invalid solver: ${CONFIG_SOLVERS}")
  endif()
  set(PARAMETER_SOLVER ${SEISSOL_SOLVER_TYPE_${CONFIG_SOLVERS}})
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
    "               SolverType::${PARAMETER_SOLVER}${CONFIG_VARIANT_ARGUMENT}> {\n"
    "${CONFIG_OWN}"
    "};\n")
  string(APPEND SEISSOL_CONFIG_LIST " X(::seissol::${CONFIG_TYPES})")
  list(APPEND SEISSOL_CONFIG_TYPE_NAMES "::seissol::${CONFIG_TYPES}")
  string(TOUPPER ${CONFIG_SOLVERS} PARAMETER_SOLVER_UPPER)
  string(APPEND SEISSOL_CONFIGS_${PARAMETER_SOLVER_UPPER} " X(::seissol::${CONFIG_TYPES})")
  string(APPEND SEISSOL_CONFIGS_WITH_SOLVERS " X(::seissol::${CONFIG_TYPES}, ${PARAMETER_SOLVER})")
  # the material type of a configuration is given by its material and its relaxation mechanisms
  if (NOT "${CONFIG_MATERIALS}-${CONFIG_MECHANISMS}" IN_LIST _seen_materials)
    list(APPEND _seen_materials "${CONFIG_MATERIALS}-${CONFIG_MECHANISMS}")
    string(APPEND SEISSOL_CONFIGS_PER_MATERIAL " X(::seissol::${CONFIG_TYPES})")
  endif()
endforeach()
string(JOIN ", " SEISSOL_CONFIG_TYPE_LIST ${SEISSOL_CONFIG_TYPE_NAMES})

# the basis and the shape of the operators of the build (Config.h)
if (BASIS STREQUAL "dubiner")
  set(PARAMETER_BASIS "Dubiner")
elseif (BASIS STREQUAL "dubiner-normalized")
  set(PARAMETER_BASIS "DubinerNormalized")
elseif (BASIS STREQUAL "bernstein")
  set(PARAMETER_BASIS "Bernstein")
else()
  message(FATAL_ERROR "Invalid BASIS: ${BASIS}")
endif()

# whether some configuration factors its star
if (TRUE IN_LIST SEISSOL_CONFIG_FACTORED_STARS)
  set(PARAMETER_FACTORED_STAR "true")
else()
  set(PARAMETER_FACTORED_STAR "false")
endif()

if (MATERIAL_NODAL)
  set(PARAMETER_MATERIAL_NODAL "true")
else()
  set(PARAMETER_MATERIAL_NODAL "false")
endif()

if (CURVILINEAR)
  set(PARAMETER_CURVILINEAR "true")
else()
  set(PARAMETER_CURVILINEAR "false")
endif()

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

# the solvers of SeisSol (SEISSOL_SOLVERS, cmake/confignames.cmake): their kinds with their names
# (SolverType), the lists of the configurations of each (Config.h), and the headers of each
# (WavePropagation/Solver/<kind of solver>/): its Solver.h, which the selection of the solver of a
# configuration takes (WavePropagation/Solver/SolverSelector.h), the Setup.h of the solvers of the
# build (WavePropagation/Solver/Setup.h), and the Storage.h of those that keep variables of their
# own (WavePropagation/Solver/Storage.h); a new solver only needs its folder and its name in the
# lists
set(SEISSOL_SOLVER_ENUMERATORS "")
set(SEISSOL_SOLVER_NAMES "")
set(SEISSOL_CONFIG_SOLVER_LISTS "")
set(_solver_includes "")
set(_solver_selections "")
set(_solver_setups "")
set(_solver_storage_includes "")
set(_solver_storages "")
set(_solver_scratchpads "")
set(_solver_recordings "")
list(LENGTH SEISSOL_SOLVERS SEISSOL_SOLVER_COUNT)
set(_solver_types "")
foreach(_solver IN LISTS SEISSOL_SOLVERS)
  set(_type ${SEISSOL_SOLVER_TYPE_${_solver}})
  list(APPEND _solver_types ${_type})
  string(TOUPPER ${_solver} _upper)
  string(APPEND SEISSOL_SOLVER_ENUMERATORS "  ${_type},\n")
  string(APPEND SEISSOL_SOLVER_NAMES "        {SolverType::${_type}, \"${_solver}\"},\n")
  string(APPEND SEISSOL_CONFIG_SOLVER_LISTS
    "#define SEISSOL_FOR_EACH_CONFIG_${_upper}(X)${SEISSOL_CONFIGS_${_upper}}\n")
  string(APPEND _solver_selections
    "template <typename Cfg>\n"
    "struct SolverSelector<SolverType::${_type}, Cfg> {\n"
    "  using Type = solver::${_solver}::Solver<Cfg>;\n"
    "};\n\n")
  set(_solver_of_${_type} ${_solver})
  if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/WavePropagation/Solver/${_type}/Storage.h")
    string(APPEND _solver_storages "  kernels::solver::${_solver}::addStorage(storage, settings);\n")
    string(APPEND _solver_scratchpads
      "  if constexpr (Cfg::Solver == SolverType::${_type}) {\n"
      "    kernels::solver::${_solver}::setScratchpadSizes<Cfg>(layer);\n"
      "  }\n")
  endif()
endforeach()
# (the includes in order, as the checks of the includes want them)
list(SORT _solver_types)
foreach(_type IN LISTS _solver_types)
  string(APPEND _solver_includes "#include \"WavePropagation/Solver/${_type}/Solver.h\"\n")
  if (_solver_of_${_type} IN_LIST SEISSOL_SOLVERS_USED)
    string(APPEND _solver_setups "#include \"WavePropagation/Solver/${_type}/Setup.h\"\n")
  endif()
  if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/WavePropagation/Solver/${_type}/Storage.h")
    string(APPEND _solver_storage_includes
      "#include \"WavePropagation/Solver/${_type}/Storage.h\"\n")
  endif()
  if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/WavePropagation/Solver/${_type}/Recording.h")
    string(APPEND _solver_recordings
      "#include \"WavePropagation/Solver/${_type}/Recording.h\"\n")
  endif()
endforeach()
configure_file("SolverTypes.h.in"
               "${CMAKE_CURRENT_BINARY_DIR}/SolverTypes.h")
file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/SolverSelection.h" CONTENT
"// This file is automatically generated by the build process (src/configprint.cmake): the solvers
// of SeisSol (SEISSOL_SOLVERS in cmake/confignames.cmake), as the kinds of solver select them
// DO NOT EDIT!

#ifndef SEISSOL_SOLVERSELECTION_H_
#define SEISSOL_SOLVERSELECTION_H_

#include \"Core/Common/Typedefs.h\"
// IWYU pragma: begin_exports
${_solver_includes}// IWYU pragma: end_exports

namespace seissol::kernels {

/// Maps the solver of a configuration onto its implementation. Which solvers a material may be
/// built with is checked when the build is configured; nothing here restricts the choice.
template <SolverType Solver, typename Cfg>
struct SolverSelector;

${_solver_selections}} // namespace seissol::kernels

#endif // SEISSOL_SOLVERSELECTION_H_
" @ONLY)
file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/SolverSetup.h" CONTENT
"// This file is automatically generated by the build process (src/configprint.cmake): the setup of
// the solvers of the build (SEISSOL_SOLVERS_USED)
// DO NOT EDIT!

#ifndef SEISSOL_SOLVERSETUP_H_
#define SEISSOL_SOLVERSETUP_H_

// IWYU pragma: begin_exports
${_solver_setups}// IWYU pragma: end_exports

#endif // SEISSOL_SOLVERSETUP_H_
" @ONLY)
file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/SolverStorage.h" CONTENT
"// This file is automatically generated by the build process (src/configprint.cmake): the variables
// that the solvers of SeisSol (SEISSOL_SOLVERS in cmake/confignames.cmake) keep for themselves in
// the storage of the cells, those with a Storage.h
// DO NOT EDIT!

#ifndef SEISSOL_SOLVERSTORAGE_H_
#define SEISSOL_SOLVERSTORAGE_H_

#include \"Core/Common/Typedefs.h\"
#include \"Core/Memory/Descriptor/LTS.h\"
#include \"Core/Memory/SimulationSettings.h\"
#include \"Core/Memory/Tree/Layer.h\"
// IWYU pragma: begin_exports
${_solver_storage_includes}// IWYU pragma: end_exports

namespace seissol::LTS {

/// Adds the variables that the solvers keep for themselves to the storage of the cells `storage`,
/// as a run with the settings `settings` needs them.
inline void addSolverStorage([[maybe_unused]] Storage& storage,
                             [[maybe_unused]] const SimulationSettings& settings) {
${_solver_storages}}

/// Sets the sizes of the scratchpads that the solver of the configuration `Cfg` keeps for itself,
/// in the layer `layer` of its cells.
template <typename Cfg>
void setSolverScratchpadSizes([[maybe_unused]] Layer& layer) {
${_solver_scratchpads}}

} // namespace seissol::LTS

#endif // SEISSOL_SOLVERSTORAGE_H_
" @ONLY)

file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/SolverRecording.h" CONTENT
"// This file is automatically generated by the build process (src/configprint.cmake): what the
// batches of the solvers of SeisSol (SEISSOL_SOLVERS in cmake/confignames.cmake) take beyond what
// every solver takes (recording::SolverBatches), from the Recording.h of those that take more
// DO NOT EDIT!

#ifndef SEISSOL_SOLVERRECORDING_H_
#define SEISSOL_SOLVERRECORDING_H_

// IWYU pragma: begin_exports
${_solver_recordings}#include \"WavePropagation/Solver/SolverBatches.h\"
// IWYU pragma: end_exports

#endif // SEISSOL_SOLVERRECORDING_H_
" @ONLY)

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
