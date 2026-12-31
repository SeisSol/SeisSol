# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# ---------------------------------------------------------------------------
# Verification tests on generated mini meshes.
#
# The case list of Cases.cmake is the declared matrix. Every build registers
# all of it, for each of its configurations (or those SEISSOL_VERIFICATION_CONFIGS
# names), and skips what a configuration cannot run, so that a gap shows up as
# a skip instead of disappearing. The coverage test of a configuration turns
# those skips into a statement about what has been covered overall.
# ---------------------------------------------------------------------------

find_package(Python3 REQUIRED COMPONENTS Interpreter)

# The mini meshes are written with numpy and h5py. Without them every mesh fails to generate, and
# every case on it is reported as not run, which says nothing about why; so it is said here.
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, h5py"
                RESULT_VARIABLE SEISSOL_MINIMESH_MODULES
                OUTPUT_QUIET ERROR_QUIET)
if (NOT SEISSOL_MINIMESH_MODULES EQUAL 0)
  message(WARNING "The verification tests need numpy and h5py for ${Python3_EXECUTABLE}. "
                  "Without them, no mini mesh can be generated and none of the cases runs. "
                  "tests/requirements.txt lists the packages of the tests; CODEGEN_PYTHON_ENV=venv "
                  "installs them into a virtual environment of the build.")
endif()

# The spectral method that the cases on fault2d-periodic are held against needs scipy as well.
# Without it, there is nothing to compare those runs with, which take minutes each; they are skipped
# then, as their comparisons are, by the capability scipy of capabilities.json.
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import scipy"
                RESULT_VARIABLE SEISSOL_SCIPY_MODULE
                OUTPUT_QUIET ERROR_QUIET)
if (SEISSOL_SCIPY_MODULE EQUAL 0)
  set(SEISSOL_CAP_SCIPY "true")
else()
  set(SEISSOL_CAP_SCIPY "false")
endif()

# The exact waves of seissol_add_fault_modes start from functions in an easi file, for which easi
# needs Lua. Its package does not tell whether it has it; so parse such a function with it. Where that
# is not possible, the cases are skipped, by the capability easi-lua.
set(SEISSOL_CAP_EASI_LUA "false")
if (EASI_FROM_SUBMODULE)
  # (it is not built yet, and has Lua if this build says so)
  if (EASI_LUA)
    set(SEISSOL_CAP_EASI_LUA "true")
  endif()
elseif (CMAKE_CROSSCOMPILING AND NOT CMAKE_CROSSCOMPILING_EMULATOR)
  message(STATUS "Verification: cannot tell if easi has Lua when cross-compiling")
else()
  # (an easi that is replaced is asked anew)
  set(candidate "${easi_VERSION} ${easi_DIR}")
  if (NOT SEISSOL_EASI_LUA_CHECKED STREQUAL candidate)
    unset(SEISSOL_EASI_LUA_RUNS CACHE)
    unset(SEISSOL_EASI_LUA_COMPILES CACHE)
  endif()
  set(source "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/easi_lua.cpp")
  file(WRITE "${source}" [=[
#include <easi/Component.h>
#include <easi/YAMLParser.h>

#include <exception>
#include <iostream>
#include <memory>

int main() {
  try {
    easi::YAMLParser parser(3);
    const std::unique_ptr<easi::Component> model(parser.parse(
        YAML::Load("!LuaMap\nreturns: [a]\nfunction: |\n  function f(x) return {a = x['x']} end\n"),
        {"x", "y", "z"}));
    return 0;
  } catch (const std::exception& error) {
    std::cout << error.what() << std::endl;
    return 1;
  }
}
]=])
  try_run(SEISSOL_EASI_LUA_RUNS SEISSOL_EASI_LUA_COMPILES
          "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/easi_lua" "${source}"
          LINK_LIBRARIES easi::easi
          COMPILE_OUTPUT_VARIABLE compile_output)
  if (NOT SEISSOL_EASI_LUA_COMPILES)
    message(WARNING "Could not build the check for the Lua of easi:\n${compile_output}")
  elseif (SEISSOL_EASI_LUA_RUNS STREQUAL "0")
    set(SEISSOL_CAP_EASI_LUA "true")
  endif()
  set(SEISSOL_EASI_LUA_CHECKED "${candidate}" CACHE INTERNAL "The easi asked for its Lua")
endif()
message(STATUS "Verification: easi with Lua: ${SEISSOL_CAP_EASI_LUA}")

# Whether the material can come from a grid; and whether the points of that grid may have different
# distances, which ASAGI tells in its header since it knows the coordinates.
set(SEISSOL_CAP_ASAGI "false")
set(SEISSOL_CAP_ASAGI_COORDINATES "false")
if (ASAGI)
  set(SEISSOL_CAP_ASAGI "true")
  if (ASAGI_FROM_SUBMODULE)
    set(asagi_directories ${PROJECT_SOURCE_DIR}/submodules/ASAGI/include)
  else()
    get_target_property(asagi_directories asagi::asagi INTERFACE_INCLUDE_DIRECTORIES)
  endif()
  unset(SEISSOL_ASAGI_HEADER CACHE)
  find_file(SEISSOL_ASAGI_HEADER asagi.h PATHS ${asagi_directories} NO_DEFAULT_PATH)
  find_file(SEISSOL_ASAGI_HEADER asagi.h)
  mark_as_advanced(SEISSOL_ASAGI_HEADER)
  if (SEISSOL_ASAGI_HEADER)
    file(STRINGS ${SEISSOL_ASAGI_HEADER} asagi_coordinates REGEX "define ASAGI_HAS_COORDINATES")
    if (asagi_coordinates)
      set(SEISSOL_CAP_ASAGI_COORDINATES "true")
    endif()
  endif()
endif()

set(SEISSOL_MINITEST_TIMEOUT 300 CACHE STRING
    "Timeout in seconds for a single verification case")
set(SEISSOL_MINITEST_MPIEXEC_FLAGS "" CACHE STRING
    "Extra launcher flags for the verification cases, e.g. --oversubscribe on a \
machine with fewer cores than the rank counts the cases ask for")
# A case runs in a configuration of the executable, which the runner chooses with
# SEISSOL_CONFIGURATION; all of them take long in an unoptimized build (e.g. for the coverage).
set(SEISSOL_VERIFICATION_CONFIGS "all" CACHE STRING
    "Configurations to register the verification cases for: all of the build, first, or a list \
of their names")
set(SEISSOL_SNAPSHOT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/references" CACHE PATH
    "Where the snapshot references live; may point to a separate repository")
# References are kept for few configurations, so that a deliberate change of
# the numerics can be accepted from a single build. Elastic carries by far the
# most cases, since rupture and plasticity need it. A build outside this list
# reports its snapshots as skipped, which the coverage test lists, so the gap
# stays visible; a case marked SNAPSHOT_EVERYWHERE is kept in every build.
set(SEISSOL_SNAPSHOT_CONFIGURATIONS "elastic-o6-f64" CACHE STRING
    "Build configurations that keep snapshot references")
# The tolerances are a property of the environment a build runs in, relative
# to the one the references were computed in, not of the cases: identical
# environments reproduce the references bit for bit. Zero is therefore the
# default, and another environment sets its own tolerance from the deviation
# the failing comparison reports.
set(SEISSOL_SNAPSHOT_TOLERANCE_DOUBLE 0 CACHE STRING
    "Largest relative deviation from the snapshot references, double precision")
set(SEISSOL_SNAPSHOT_TOLERANCE_SINGLE 0 CACHE STRING
    "Largest relative deviation from the snapshot references, single precision")

# 2^-14 s. It lies below the CFL limit of every mini mesh up to order 8 for
# the materials in cases/, with a margin of at least 1.26, so the cap in
# FixTimeStep is what sets the step. Being a power of two, it also keeps
# N * dt and the accumulated time exact; the runner insists on both.
set(SEISSOL_MINITEST_TIMESTEP 6.103515625e-05)

# The band of frequencies over which an anelastic build fits the quality
# factors of its mechanisms (FreqCentral, FreqRatio): 5 to 500 Hz, about the
# waves of the cases, whose wavelengths of tens of metres in a medium of some
# kilometres per second make for tens of Hz. The stability bound of
# docs/attenuation.rst on the step, a quarter of 1 / (FreqCentral
# sqrt(FreqRatio)) = 0.5 ms, lies far above the step.
set(SEISSOL_ANELASTIC_CENTRAL 50.0)
set(SEISSOL_ANELASTIC_RATIO 100.0)

# ---------------------------------------------------------------------------
# What this build can do.
#
# Only these axes are fixed at compile time. Plasticity, the friction law, the
# boundary conditions, the flux and the time stepping are all runtime
# parameters, so one build covers most of the matrix.
# ---------------------------------------------------------------------------

foreach (flag MPI OPENMP)
  if (${flag})
    set(SEISSOL_CAP_${flag} "true")
  else()
    set(SEISSOL_CAP_${flag} "false")
  endif()
endforeach()
if (DEVICE_BACKEND)
  set(SEISSOL_CAP_DEVICE "${DEVICE_BACKEND}")
else()
  set(SEISSOL_CAP_DEVICE "none")
endif()

# not what the build can do, but where it runs; recorded with every snapshot
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Environment.json.in
    ${CMAKE_CURRENT_BINARY_DIR}/environment.json
    @ONLY
)

define_property(GLOBAL PROPERTY SEISSOL_DECLARED_CASES
                BRIEF_DOCS "declared verification cases"
                FULL_DOCS "declared verification cases")
define_property(GLOBAL PROPERTY SEISSOL_MINIMESHES
                BRIEF_DOCS "generated mini meshes"
                FULL_DOCS "generated mini meshes")

set(SEISSOL_MINIMESH_DIR ${CMAKE_CURRENT_BINARY_DIR}/meshes)

# ---------------------------------------------------------------------------
# seissol_add_minimesh(NAME <name> PRESET <preset> [ARGS <generator args>...])
#
# The generator's presets are topologies; which boundary condition sits on
# which plane is chosen here, per test, so the boundary condition matrix does
# not need a preset for every combination.
# ---------------------------------------------------------------------------

function(seissol_add_minimesh)
  cmake_parse_arguments(MM "" "NAME;PRESET" "ARGS" ${ARGN})
  add_test(NAME verification.mesh.${MM_NAME}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py generate ${MM_PRESET}
                   -o ${SEISSOL_MINIMESH_DIR}/${MM_NAME}.puml.h5
                   --manifest ${SEISSOL_MINIMESH_DIR}/${MM_NAME}.json
                   ${MM_ARGS})
  set_tests_properties(verification.mesh.${MM_NAME} PROPERTIES
                       FIXTURES_SETUP minimesh.${MM_NAME}
                       LABELS "verification;mesh")
  set_property(GLOBAL APPEND PROPERTY SEISSOL_MINIMESHES ${MM_NAME})
endfunction()

foreach (preset box6 box48 skew48 fault48 faultskew48 fault1d fault1d-bimaterial fault2d
                fault2d-periodic mat48 periodicx72 periodic162 open96
                box48-relabel fault48-relabel fault1d-relabel fault2d-periodic-relabel box48-lts
                fault1d-dip60 fault1d-dip30 fault1d-flat fault1d-lts fault2d-surface
                fault1d-long fault1d-long-bimaterial fault1d-across fault2d-cross
                fault3d-strip)
  seissol_add_minimesh(NAME ${preset} PRESET ${preset})
endforeach()
# those of the waves with an exact solution (seissol_add_wave, seissol_add_wave_order,
# seissol_add_fault_modes), with receivers of their own
set(SEISSOL_PERIODIC_WAVE_MESHES periodicskew288 periodicskew1152
                                 periodicskew288-lts periodicskew1152-lts)
set(SEISSOL_WAVE_MESHES ocean96 ocean120-lts scholte108 snell48 lts120 lts120-near
                        ${SEISSOL_PERIODIC_WAVE_MESHES})
set(SEISSOL_FAULT_MODES_MESHES faultskew288 faultskew1152 faultskew288-lts faultskew1152-lts)
foreach (preset ${SEISSOL_WAVE_MESHES} ${SEISSOL_FAULT_MODES_MESHES})
  seissol_add_minimesh(NAME ${preset} PRESET ${preset})
endforeach()

# Analytical has a mesh of its own (skew48-analytical, below), for a scenario
# with an exact solution. Free surface with gravity is meant for
# acoustic media only. fsg2 is there for cells with two such faces,
# a case still to be looked at in the implementation. A Kuhn tetrahedron
# touches exactly one lower and one upper cube plane, on different axes, so
# two upper planes never share a cell; zmax with xmin gives one such cell.
seissol_add_minimesh(NAME box6-outflow PRESET box6 ARGS --bc all=outflow)
seissol_add_minimesh(NAME box6-mixed PRESET box6
                     ARGS --bc xmin=free-surface,xmax=outflow,ymin=outflow,ymax=free-surface,zmin=free-surface,zmax=outflow)
seissol_add_minimesh(NAME box6-fsg PRESET box6 ARGS --bc zmax=free-surface-gravity)
seissol_add_minimesh(NAME box6-fsg2 PRESET box6
                     ARGS --bc zmax=free-surface-gravity,xmin=free-surface-gravity)
# the cases give the Dirichlet faces their ghost state in an easi file
seissol_add_minimesh(NAME box48-dirichlet PRESET box48 ARGS --bc xmin=dirichlet)
# the exact solution of the scenario behind every outer face
seissol_add_minimesh(NAME skew48-analytical PRESET skew48 ARGS --bc all=analytical)

# meshes elsewhere and in other units, which the run moves back by &MeshNml: by a matrix that turns,
# shears and stretches; by one that swaps x and y, which mirrors the cells; and by one that
# stretches the axes by powers of two, which is exact
set(SEISSOL_PLACED_MESHES skew48-placed skew48-mirrored lts120-placed)
seissol_add_minimesh(NAME skew48-placed PRESET skew48
                     ARGS --displacement=12.5,-40,7.3
                          --scaling=1.5,-0.4,0.3,0.6,0.8,-0.2,-0.1,0.5,1.2)
seissol_add_minimesh(NAME skew48-mirrored PRESET skew48 ARGS --scaling=0,2,0,0.5,0,0,0,0,1)
seissol_add_minimesh(NAME lts120-placed PRESET lts120 ARGS --scaling=0.25,0,0,0,1,0,0,0,2)

# two parallel faults, a hundred metres apart: each lies over and under the other one
seissol_add_minimesh(NAME fault96-parallel PRESET fault48
                     ARGS --cells 4,2,2 --size 200,100,100 --fault x=1,x=3)

# the formats of a mesh file: tags of more than 8 and of more than 16 bits, and by a face map of
# their own; the period by the cells instead of by the vertices; and files that do not say which
# format they have, or state a period that the boundary conditions do not know of
seissol_add_minimesh(NAME fault48-i64 PRESET fault48
                     ARGS --boundary-format i64 --numbers dynamic-rupture=300)
seissol_add_minimesh(NAME fault48-i32x4 PRESET fault48
                     ARGS --boundary-format i32x4 --numbers dynamic-rupture=70000)
seissol_add_minimesh(NAME fault48-facemap PRESET fault48
                     ARGS --numbers free-surface=3,dynamic-rupture=7)
seissol_add_minimesh(NAME box48-i64-plain PRESET box48
                     ARGS --boundary-format i64 --no-format-attributes)
seissol_add_minimesh(NAME periodicx72-cells PRESET periodicx72 ARGS --topology-format identify-face)
seissol_add_minimesh(NAME periodicx72-plain PRESET periodicx72 ARGS --no-format-attributes)
seissol_add_minimesh(NAME periodicx72-cells-plain PRESET periodicx72
                     ARGS --topology-format identify-face --no-format-attributes)
seissol_add_minimesh(NAME box72 PRESET box48 ARGS --cells 3,2,2)
seissol_add_minimesh(NAME box72-identify PRESET box48 ARGS --cells 3,2,2 --identify x --no-check)
# no boundary condition on one side, and one that no version of SeisSol knows
seissol_add_minimesh(NAME box48-open PRESET box48 ARGS --bc xmin=regular --no-check)
seissol_add_minimesh(NAME box48-unknown PRESET box48 ARGS --bc xmin=42 --no-check)

add_test(NAME verification.minimesh.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py self-test)
set_tests_properties(verification.minimesh.self-test PROPERTIES
                     LABELS "verification;smoke")

# the exact waves of a box with a fault, against the equations they solve
add_test(NAME verification.faultmodes.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/faultmodes.py self-test)
set_tests_properties(verification.faultmodes.self-test PROPERTIES
                     LABELS "verification;smoke;dr")

# the exact solution of the fault1d cases, against what is known in closed form
add_test(NAME verification.fault1d.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/fault1d.py self-test)
set_tests_properties(verification.fault1d.self-test PROPERTIES
                     LABELS "verification;smoke;dr")
# the spectral boundary integral method of the antiplane and the in-plane
# ruptures, against closed forms, finite differences and fault1d.py; it skips
# without scipy
add_test(NAME verification.antiplane.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/antiplane.py self-test)
set_tests_properties(verification.antiplane.self-test PROPERTIES
                     SKIP_RETURN_CODE 77
                     LABELS "verification;smoke;dr")

# every receiver strictly inside a cell of every mesh, but of fault2d-surface, whose cases take
# receivers of their own (below), as it is the half y > 0 of fault2d-periodic, of box48-lts,
# whose case puts them at points of its outputs, of the meshes of the waves (below), and of the
# ones that the run moves to where another one is; see minimesh.py locate
get_property(meshes GLOBAL PROPERTY SEISSOL_MINIMESHES)
list(REMOVE_ITEM meshes fault2d-surface box48-lts ${SEISSOL_WAVE_MESHES}
     ${SEISSOL_FAULT_MODES_MESHES} ${SEISSOL_PLACED_MESHES})
set(mesh_files "")
set(mesh_fixtures "")
foreach (mesh ${meshes})
  list(APPEND mesh_files ${SEISSOL_MINIMESH_DIR}/${mesh}.puml.h5)
  list(APPEND mesh_fixtures minimesh.${mesh})
endforeach()
add_test(NAME verification.receivers
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver.dat ${mesh_files})
set_tests_properties(verification.receivers PROPERTIES
                     FIXTURES_REQUIRED "${mesh_fixtures}"
                     LABELS "verification;smoke")

add_test(NAME verification.faultreceivers
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver.dat
                 ${SEISSOL_MINIMESH_DIR}/fault48.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/faultskew48.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-bimaterial.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-long.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-long-bimaterial.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-across.puml.h5)
set_tests_properties(verification.faultreceivers PROPERTIES
                     FIXTURES_REQUIRED
                     "minimesh.fault48;minimesh.faultskew48;minimesh.fault1d;minimesh.fault1d-bimaterial;minimesh.fault1d-long;minimesh.fault1d-long-bimaterial;minimesh.fault1d-across"
                     LABELS "verification;smoke;dr")

# the receivers of the rupture front along y, spread out along it
add_test(NAME verification.receivers2d
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver2d.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d.puml.h5)
set_tests_properties(verification.receivers2d PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d
                     LABELS "verification;smoke;dr")
add_test(NAME verification.faultreceivers2d
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver2d.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d.puml.h5)
set_tests_properties(verification.faultreceivers2d PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d
                     LABELS "verification;smoke;dr")
# the receivers of the spontaneous rupture, on Gauss points of the fault,
# through which the points of the spectral method run, and anywhere in the
# volume
add_test(NAME verification.receivers2d-periodic
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver2d-periodic.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-periodic.puml.h5)
set_tests_properties(verification.receivers2d-periodic PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-periodic
                     LABELS "verification;smoke;dr")
add_test(NAME verification.faultreceivers2d-periodic
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver2d-periodic.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-periodic.puml.h5)
set_tests_properties(verification.faultreceivers2d-periodic PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-periodic
                     LABELS "verification;smoke;dr")
# those of fault2d-periodic at y > 0, and the volume receivers at y < 0 mirrored, one of them
# moved off a face of its cell
add_test(NAME verification.receivers2d-surface
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver2d-surface.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-surface.puml.h5)
set_tests_properties(verification.receivers2d-surface PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-surface
                     LABELS "verification;smoke;dr")
add_test(NAME verification.faultreceivers2d-surface
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver2d-surface.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-surface.puml.h5)
set_tests_properties(verification.faultreceivers2d-surface PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-surface
                     LABELS "verification;smoke;dr")
# those of the two faults that cross
add_test(NAME verification.receivers2d-cross
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver2d-cross.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-cross.puml.h5)
set_tests_properties(verification.receivers2d-cross PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-cross
                     LABELS "verification;smoke;dr")
add_test(NAME verification.faultreceivers2d-cross
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver2d-cross.dat
                 ${SEISSOL_MINIMESH_DIR}/fault2d-cross.puml.h5)
set_tests_properties(verification.faultreceivers2d-cross PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault2d-cross
                     LABELS "verification;smoke;dr")
# those along the middle of a strip of a fault, and across it
add_test(NAME verification.faultreceivers3d-strip
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate --fault
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/faultreceiver3d-strip.dat
                 ${SEISSOL_MINIMESH_DIR}/fault3d-strip.puml.h5)
set_tests_properties(verification.faultreceivers3d-strip PROPERTIES
                     FIXTURES_REQUIRED minimesh.fault3d-strip
                     LABELS "verification;smoke;dr")

# the receivers of the waves on meshes of their own, which lie in the box of each of them
foreach (pair "ocean:ocean96;ocean120-lts" "interface:scholte108;snell48" "lts:lts120;lts120-near"
              "periodicskew:${SEISSOL_PERIODIC_WAVE_MESHES}"
              "faultmodes:${SEISSOL_FAULT_MODES_MESHES}")
  string(REGEX MATCH "^[a-z]+" receivers "${pair}")
  string(REGEX REPLACE "^[a-z]+:" "" meshes "${pair}")
  set(mesh_files "")
  set(mesh_fixtures "")
  foreach (mesh ${meshes})
    list(APPEND mesh_files ${SEISSOL_MINIMESH_DIR}/${mesh}.puml.h5)
    list(APPEND mesh_fixtures minimesh.${mesh})
  endforeach()
  add_test(NAME verification.receivers-${receivers}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                   ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver-${receivers}.dat ${mesh_files})
  set_tests_properties(verification.receivers-${receivers} PROPERTIES
                       FIXTURES_REQUIRED "${mesh_fixtures}"
                       LABELS "verification;smoke;waves")
endforeach()

# Finite sources in the NRF format, and the same ones as the point sources of FSRM files, for as many
# fused simulations as the sources in cases/ (sources.py).
set(SEISSOL_FINITE_SOURCES ${CMAKE_CURRENT_BINARY_DIR}/sources)
add_test(NAME verification.sources
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/sources.py
                 --finite ${SEISSOL_FINITE_SOURCES} 1 8 32)
set_tests_properties(verification.sources PROPERTIES
                     FIXTURES_SETUP finite-sources
                     LABELS "verification;source;nrf")

# Materials on a grid, for the cases that read them with ASAGI (grids.py).
set(SEISSOL_GRIDS ${CMAKE_CURRENT_BINARY_DIR}/grids)
add_test(NAME verification.grids
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/grids.py ${SEISSOL_GRIDS})
set_tests_properties(verification.grids PROPERTIES
                     FIXTURES_SETUP grids
                     LABELS "verification;asagi")

# ---------------------------------------------------------------------------
# seissol_add_minitest(NAME <name> MESH <mesh> PARAMETERS <file>
#                      [MATERIAL file] [RANKS n] [THREADS n] [STEPS n]
#                      [TIMESTEP dt] [THRESHOLDS file [THRESHOLDS_BY case|mesh]]
#                      [EXPECT_ZERO]
#                      [EXPECT_FAILURE regex] [NO_SNAPSHOT] [SNAPSHOT_KEY key]
#                      [SNAPSHOT_EVERYWHERE] [LTS [SPEEDUP s]]
#                      [REQUIRE key=value ...] [SET Section.Key=Value ...]
#                      [ENV NAME=VALUE ...] [FILES name ...]
#                      [ACTIVITY column:threshold ...]
#                      [EXPECT_SUMMARY path=value ...] [EXPECT_LOG regex ...]
#                      [RESTART step [RESTART_SET Section.Key=Value ...]]
#                      [OUTPUT_POINTS degree] [LABELS label ...])
#
# EXPECT_SUMMARY requires values of the run summary, the path through its keys
# separated by dots: e.g. simulation.cellUpdates, which counts the time steps.
# EXPECT_LOG requires a match in the log, for what the run summary does not know.
#
# REQUIRE is matched against capabilities.json by the runner, not here: a case
# that this build cannot run has to remain a visible skip. File names and
# overrides may contain {equations}, {order} or {precision}; MATERIAL defaults
# to material-{equations}.yaml, and a build whose equation system has no such
# file yet skips the case, which keeps that gap visible as well.
#
# Every case that computes something gets a snapshot test holding it against
# a stored reference, one per numerical configuration as SNAPSHOT_KEY names
# it. Cases on several ranks or threads get none: their bit identity with the
# serial case is tested directly, and the serial case carries the snapshot.
#
# A case with RESTART runs up to that step first, writing a checkpoint at its
# end, and then restarts from it for the rest of its steps, with RESTART_SET
# on top of SET; EXPECT_FAILURE then concerns the restart. Its identity with
# the case run without a restart is tested directly, so it gets no snapshot.
#
# A case with LTS steps locally, at the rate 2, as its cells' CFL limits let
# them: TIMESTEP then samples the volume receivers and, with STEPS, sets the
# end time, and the run has to put the cells in more than one cluster. SPEEDUP
# is how many times the cell updates of the clusters global time stepping would
# take, as SeisSol reports it: a number for how the cells were put in clusters.
#
# THRESHOLDS judges the analytical error that SeisSol reports at the end of a
# run, by the key of the configuration in the file it names. Where the cases of a
# file differ in their waves, THRESHOLDS_BY puts the name of the case in front of
# the key, or that of the mesh, if all cases on it are to have the same error.
#
# A case with OUTPUT_POINTS takes volume receivers at points of the outputs of
# the wave field and of the free surface instead of those of receiver.dat (see
# seissol_add_output_check, which sets up such cases).
# ---------------------------------------------------------------------------

function(seissol_add_minitest)
  cmake_parse_arguments(MT
      "EXPECT_ZERO;NO_SNAPSHOT;SNAPSHOT_EVERYWHERE;LTS"
      "NAME;MESH;PARAMETERS;MATERIAL;RANKS;THREADS;STEPS;TIMESTEP;THRESHOLDS;THRESHOLDS_BY;EXPECT_FAILURE;SNAPSHOT_KEY;RESTART;OUTPUT_POINTS;SPEEDUP"
      "REQUIRE;SET;ENV;FILES;ACTIVITY;EXPECT_SUMMARY;EXPECT_LOG;RESTART_SET;LABELS"
      ${ARGN})
  if (NOT MT_NAME OR NOT MT_MESH OR NOT MT_PARAMETERS)
    message(FATAL_ERROR "seissol_add_minitest needs NAME, MESH and PARAMETERS")
  endif()
  get_property(meshes GLOBAL PROPERTY SEISSOL_MINIMESHES)
  if (NOT MT_MESH IN_LIST meshes)
    message(FATAL_ERROR "unknown mini mesh '${MT_MESH}' in case '${MT_NAME}'")
  endif()
  if (NOT MT_RANKS)
    set(MT_RANKS 1)
  endif()
  if (NOT MT_THREADS)
    set(MT_THREADS 1)
  endif()
  if (NOT MT_TIMESTEP)
    set(MT_TIMESTEP ${SEISSOL_MINITEST_TIMESTEP})
  endif()
  if (NOT MT_MATERIAL)
    set(MT_MATERIAL "material-{equations}.yaml")
  endif()
  list(APPEND MT_FILES ${MT_MATERIAL} receiver.dat)
  list(APPEND MT_SET "equations.MaterialFileName='${MT_MATERIAL}'")

  # a case that asks for several ranks or threads requires a build that has
  # them; deriving it here keeps the declaration from having to repeat itself,
  # and makes such a case a skip rather than a launcher error
  if (MT_RANKS GREATER 1)
    list(APPEND MT_REQUIRE "mpi=true")
  endif()
  if (MT_THREADS GREATER 1)
    list(APPEND MT_REQUIRE "openmp=true")
  endif()
  list(REMOVE_DUPLICATES MT_REQUIRE)
  list(REMOVE_DUPLICATES MT_FILES)

  set(arguments
      run
      --name ${MT_NAME}
      --binary $<TARGET_FILE:seissol-bin>
      --seissol-configuration ${SEISSOL_VERIFICATION_CONFIG}
      --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
      --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/cases
      --work-dir ${SEISSOL_VERIFICATION_DIR}/work/${MT_NAME}
      --result ${SEISSOL_VERIFICATION_DIR}/results/${MT_NAME}.json
      --mesh ${SEISSOL_MINIMESH_DIR}/${MT_MESH}.puml.h5
      --mesh-manifest ${SEISSOL_MINIMESH_DIR}/${MT_MESH}.json
      --parameters ${MT_PARAMETERS}
      --ranks ${MT_RANKS}
      --threads ${MT_THREADS}
      --timestep ${MT_TIMESTEP})
  if (MT_STEPS)
    list(APPEND arguments --steps ${MT_STEPS})
  endif()
  if (MT_THRESHOLDS)
    list(APPEND arguments --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/${MT_THRESHOLDS})
  endif()
  if (MT_THRESHOLDS_BY)
    list(APPEND arguments --thresholds-by ${MT_THRESHOLDS_BY})
  endif()
  if (MT_EXPECT_ZERO)
    list(APPEND arguments --expect-zero)
  endif()
  if (MT_LTS)
    list(APPEND arguments --lts)
  endif()
  if (MT_SPEEDUP)
    list(APPEND arguments --lts-speedup ${MT_SPEEDUP})
  endif()
  if (MT_OUTPUT_POINTS)
    list(APPEND arguments --output-points ${MT_OUTPUT_POINTS})
  endif()
  # the band of frequencies an anelastic build fits its mechanisms to
  list(APPEND arguments --set-anelastic "equations.FreqCentral=${SEISSOL_ANELASTIC_CENTRAL}"
                        --set-anelastic "equations.FreqRatio=${SEISSOL_ANELASTIC_RATIO}")
  if (MT_EXPECT_FAILURE)
    list(APPEND arguments "--expect-failure=${MT_EXPECT_FAILURE}")
  endif()
  foreach (entry ${MT_SET})
    list(APPEND arguments --set ${entry})
  endforeach()
  foreach (entry ${MT_ENV})
    list(APPEND arguments --env ${entry})
  endforeach()
  foreach (entry ${MT_FILES})
    list(APPEND arguments --file ${entry})
  endforeach()
  foreach (entry ${MT_ACTIVITY})
    list(APPEND arguments --activity ${entry})
  endforeach()
  foreach (entry ${MT_EXPECT_SUMMARY})
    list(APPEND arguments --expect-summary ${entry})
  endforeach()
  foreach (entry ${MT_EXPECT_LOG})
    list(APPEND arguments "--expect-log=${entry}")
  endforeach()
  foreach (entry ${MT_REQUIRE})
    list(APPEND arguments --require ${entry})
  endforeach()
  if (MT_RESTART)
    list(APPEND arguments --restart ${MT_RESTART})
    foreach (entry ${MT_RESTART_SET})
      list(APPEND arguments --restart-set ${entry})
    endforeach()
  endif()

  if (MT_RANKS GREATER 1 AND MPIEXEC_EXECUTABLE)
    # the equals form is required: these values start with a dash and would
    # otherwise be taken for the next option
    list(APPEND arguments
         "--mpiexec=${MPIEXEC_EXECUTABLE}"
         "--numproc-flag=${MPIEXEC_NUMPROC_FLAG}")
    foreach (flag ${MPIEXEC_PREFLAGS} ${SEISSOL_MINITEST_MPIEXEC_FLAGS})
      list(APPEND arguments "--mpiexec-flag=${flag}")
    endforeach()
  elseif (TESTING_COMMAND)
    # a single rank runs under TESTING_COMMAND, as the unit and smoke tests do: a runtime that
    # needs a launcher even then, like the one of NVHPC, is given one there
    separate_arguments(launcher NATIVE_COMMAND "${TESTING_COMMAND}")
    foreach (token ${launcher})
      list(APPEND arguments "--launcher=${token}")
    endforeach()
  endif()

  add_test(NAME verification.${MT_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py ${arguments})

  math(EXPR slots "${MT_RANKS} * ${MT_THREADS}")
  set_tests_properties(verification.${MT_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      # the runner reports a configuration this build lacks as skipped, so that
      # it is neither a failure nor silently absent
      SKIP_RETURN_CODE 77
      FIXTURES_SETUP case.${SEISSOL_VERIFICATION_CONFIG}.${MT_NAME}
      FIXTURES_REQUIRED "minimesh.${MT_MESH};verification"
      PROCESSORS ${slots}
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;${MT_LABELS}")

  string(REPLACE ";" "\", \"" requires_json "${MT_REQUIRE}")
  if (requires_json)
    set(requires_json "\"${requires_json}\"")
  endif()
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"${MT_NAME}\", \"mesh\": \"${MT_MESH}\", \"requires\": [${requires_json}]},\n")

  if (NOT MT_SNAPSHOT_KEY)
    set(MT_SNAPSHOT_KEY "{configuration}")
  endif()
  set(snapshot_scope "")
  if (NOT MT_SNAPSHOT_EVERYWHERE)
    set(snapshot_scope --only-configurations ${SEISSOL_SNAPSHOT_CONFIGURATIONS})
  endif()
  if (NOT MT_NO_SNAPSHOT AND NOT MT_EXPECT_ZERO AND NOT MT_EXPECT_FAILURE AND NOT MT_RESTART
      AND MT_RANKS EQUAL 1 AND MT_THREADS EQUAL 1)
    add_test(NAME verification.snapshot.${MT_NAME}${SEISSOL_VERIFICATION_SUFFIX}
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py snapshot
                     --name ${MT_NAME}
                     --case-result ${SEISSOL_VERIFICATION_DIR}/results/${MT_NAME}.json
                     --work ${SEISSOL_VERIFICATION_DIR}/work/${MT_NAME}
                     --reference-dir ${SEISSOL_SNAPSHOT_DIR}
                     --key ${MT_SNAPSHOT_KEY}
                     --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
                     --environment ${CMAKE_CURRENT_BINARY_DIR}/environment.json
                     --source-dir ${PROJECT_SOURCE_DIR}
                     --configuration ${SEISSOL_BUILD_CONFIGURATION}
                     ${snapshot_scope}
                     --tolerance-double ${SEISSOL_SNAPSHOT_TOLERANCE_DOUBLE}
                     --tolerance-single ${SEISSOL_SNAPSHOT_TOLERANCE_SINGLE}
                     --result ${SEISSOL_VERIFICATION_DIR}/results/snapshot-${MT_NAME}.json)
    # with the labels of its case as well, so that a selection by label takes or leaves both
    set(snapshot_labels verification snapshot ${MT_LABELS})
    set_tests_properties(verification.snapshot.${MT_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
        SKIP_RETURN_CODE 77
        FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${MT_NAME};verification"
        TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
        LABELS "${snapshot_labels}")
    set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
        "    {\"name\": \"snapshot-${MT_NAME}\", \"mesh\": \"${MT_MESH}\", \"requires\": []},\n")
  endif()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_comparison(NAME <name> REFERENCE <case> CANDIDATE <case>
#                        [TOLERANCE r] [SINGLE_TOLERANCE r] [PREFIX p]
#                        [SIMULATIONS r:c ...]
#                        [RECEIVERS all|volume|fault] [NEGATE column ...]
#                        [SCALE value|column|vector] [ENERGIES tolerance]
#                        [UNTIL time] [RESTARTED tolerance] [LABELS label ...])
#
# Holds two runs against each other. A tolerance of zero demands identical
# output; SINGLE_TOLERANCE, if given, is the one of a build in single
# precision. With SIMULATIONS, only the simulations given as pairs are compared:
# r:c holds the simulation c of the candidate against the simulation r of the
# reference, counted from zero, so that runs of different numbers of
# simulations can be compared. RECEIVERS restricts the comparison to the
# volume or the on-fault receivers. The columns NEGATE names are compared with
# the opposite sign of the candidate, for a candidate that states them in a
# frame of the other orientation. SCALE column relates a difference to the
# largest value of its column rather than to the two values, for runs that
# differ by rounding, which a value that passes through zero would magnify, and
# SCALE vector to the largest value of all components of the vector or tensor
# the column belongs to, whose rounding even its smallest component takes.
# ENERGIES compares the energy output as well, each quantity to this
# tolerance relative to its largest value. The runner propagates a skip: if
# either input was skipped because this build lacks the configuration, so is
# the comparison. With UNTIL, the candidate ends at this time, and its receivers
# are held against those of the reference up to then. RESTARTED is for a candidate
# that went on from a checkpoint: the files of its on-fault receivers start there,
# and get compared from there on. The first sample comes from the unknowns of the
# checkpoint rather than from the prediction of a step; it is held to this
# tolerance, relative to the largest value of the quantity at that time (one would
# be the error of a sample without the wave field).
# ---------------------------------------------------------------------------

function(seissol_add_comparison)
  cmake_parse_arguments(CMP
      ""
      "NAME;REFERENCE;CANDIDATE;TOLERANCE;SINGLE_TOLERANCE;PREFIX;RECEIVERS;SCALE;ENERGIES;UNTIL;RESTARTED"
      "SIMULATIONS;NEGATE;LABELS"
      ${ARGN})
  if (NOT CMP_TOLERANCE)
    set(CMP_TOLERANCE 0)
  endif()
  if (NOT CMP_SINGLE_TOLERANCE)
    set(CMP_SINGLE_TOLERANCE ${CMP_TOLERANCE})
  endif()
  if (NOT CMP_PREFIX)
    set(CMP_PREFIX output/mini)
  endif()
  if (NOT CMP_RECEIVERS)
    set(CMP_RECEIVERS all)
  endif()
  if (NOT CMP_SCALE)
    set(CMP_SCALE value)
  endif()

  set(simulations "")
  foreach (pair ${CMP_SIMULATIONS})
    list(APPEND simulations --simulations ${pair})
  endforeach()
  foreach (column ${CMP_NEGATE})
    list(APPEND simulations --negate ${column})
  endforeach()
  if (DEFINED CMP_ENERGIES)
    list(APPEND simulations --energies ${CMP_ENERGIES})
  endif()
  if (DEFINED CMP_UNTIL)
    list(APPEND simulations --until ${CMP_UNTIL})
  endif()
  if (DEFINED CMP_RESTARTED)
    list(APPEND simulations --restarted ${CMP_RESTARTED})
  endif()

  set(directory ${SEISSOL_VERIFICATION_DIR})
  add_test(NAME verification.${CMP_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py compare
                   --name ${CMP_NAME}
                   --reference ${directory}/work/${CMP_REFERENCE}
                   --candidate ${directory}/work/${CMP_CANDIDATE}
                   --reference-result ${directory}/results/${CMP_REFERENCE}.json
                   --candidate-result ${directory}/results/${CMP_CANDIDATE}.json
                   --result ${directory}/results/${CMP_NAME}.json
                   --prefix ${CMP_PREFIX}
                   --tolerance ${CMP_TOLERANCE}
                   --tolerance-single ${CMP_SINGLE_TOLERANCE}
                   --receivers ${CMP_RECEIVERS}
                   --scale ${CMP_SCALE}
                   ${simulations})
  set(fixtures
      case.${SEISSOL_VERIFICATION_CONFIG}.${CMP_REFERENCE}
      case.${SEISSOL_VERIFICATION_CONFIG}.${CMP_CANDIDATE}
      verification)
  set_tests_properties(verification.${CMP_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "${fixtures}"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;${CMP_LABELS}")

  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"${CMP_NAME}\", \"mesh\": \"-\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_output_check(NAME <name> MESH <mesh> [RANKS n] [THREADS n] [LTS]
#                          [RESTART step] TOLERANCE r SINGLE_TOLERANCE r
#                          [REQUIRE key=value ...] [SET ...] [ENV ...]
#                          [EXPECT_LOG regex ...] [LABELS ...])
#
# A wave whose outputs of the wave field and of the free surface are held
# against volume receivers at points of both, with every field they know: the
# unknowns, their time integrals, the rotation, the integrated strain rate and
# the displacements. It runs twice, as a run writes one output of each: with
# values per cell, evaluated at the centers of four subcells, and, as
# NAME-vtkhdf, with nodal values of the degree 8, projected onto the output
# points in L2, which is exact for an order of convergence up to 9. The
# receivers sample every time step eight times, from which run_case.py outputs
# integrates exactly what the outputs integrate, for time steps that are the
# same everywhere. With LTS, the time integrals only agree to the first order
# in the time step of a cell, in which the outputs add them up. The case then
# runs longer, sampled once per TIMESTEP, with time steps a quarter of what
# they would be, and the tolerances have to leave room for the rest.
# ---------------------------------------------------------------------------

function(seissol_add_output_check)
  cmake_parse_arguments(OC "LTS" "NAME;MESH;RANKS;THREADS;RESTART;TOLERANCE;SINGLE_TOLERANCE"
                        "REQUIRE;SET;ENV;EXPECT_LOG;LABELS" ${ARGN})
  set(options "")
  foreach (option RANKS THREADS RESTART ENV EXPECT_LOG)
    if (OC_${option})
      list(APPEND options ${option} ${OC_${option}})
    endif()
  endforeach()
  if (OC_LTS)
    list(APPEND options LTS)
    list(APPEND OC_SET "Discretization.CFL=0.125")
    set(steps 128)
    set(interval 3.90625e-03)
    set(sampling 6.103515625e-05)
  else()
    set(steps 24)
    set(interval 4.8828125e-04)
    set(sampling 7.62939453125e-06)
  endif()
  # as many as the material with the most quantities has
  set(all "'1 1 1 1 1 1 1 1 1 1 1 1 1'")
  set(degree 8)
  foreach (form cells vtkhdf)
    if (form STREQUAL "cells")
      set(name ${OC_NAME})
      set(outputs "Output.Refinement=1"
                  "Output.SurfaceOutputRefinement=1"
                  "Output.SurfaceProjection='pointwise'")
    else()
      set(name ${OC_NAME}-vtkhdf)
      set(outputs "Output.WaveFieldVtkOrder=${degree}"
                  "Output.WaveFieldProjection='l2'"
                  "Output.SurfaceVtkOrder=${degree}")
    endif()
    seissol_add_minitest(
        NAME ${name}
        MESH ${OC_MESH}
        PARAMETERS wave.par
        STEPS ${steps}
        OUTPUT_POINTS ${degree}
        REQUIRE ${OC_REQUIRE}
        SET "IniCondition.kVec=0.04 0.05 -0.03"
            "Output.pickdt=${sampling}"
            "Output.ReceiverComputeRotation=1"
            "Output.ReceiverComputeStrainRate=1"
            "Output.WaveFieldOutput=1"
            "Output.iOutputMask=${all}"
            "Output.IntegrationMask=${all}"
            "Output.WaveFieldComputeRotation=1"
            "Output.WaveFieldComputeStrain=1"
            "Output.TimeInterval=${interval}"
            "Output.SurfaceOutput=1"
            "Output.SurfaceOutputMask=${all}"
            "Output.SurfaceOutputInterval=${interval}"
            ${outputs}
            ${OC_SET}
        ACTIVITY "v1:1e-12"
        NO_SNAPSHOT
        LABELS "output;${OC_LABELS}"
        ${options})
    add_test(NAME verification.outputs.${name}${SEISSOL_VERIFICATION_SUFFIX}
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py outputs
                     --name ${name}
                     --case-result ${SEISSOL_VERIFICATION_DIR}/results/${name}.json
                     --work ${SEISSOL_VERIFICATION_DIR}/work/${name}
                     --timestep ${SEISSOL_MINITEST_TIMESTEP}
                     --tolerance-double ${OC_TOLERANCE}
                     --tolerance-single ${OC_SINGLE_TOLERANCE}
                     --result ${SEISSOL_VERIFICATION_DIR}/results/outputs-${name}.json)
    set_tests_properties(verification.outputs.${name}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
        SKIP_RETURN_CODE 77
        FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${name};verification"
        TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
        LABELS "verification;output;${OC_LABELS}")
    set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
        "    {\"name\": \"outputs-${name}\", \"mesh\": \"${OC_MESH}\", \"requires\": []},\n")
  endforeach()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_rupture(NAME <name> FL <law> FAULT <file> [SET ...] [ENV ...] [MESH mesh]
#                     [RANKS n] [THREADS n] [EXPECT_FAILURE regex] [EXPECT_ZERO]
#                     [EXPECT_LOG regex ...] [EXPECT_SUMMARY path=value ...]
#                     [FILES name ...] [RESTART step [RESTART_SET ...]]
#                     [REQUIRE key=value ...])
#
# A case of a friction law on fault48 (see the friction laws in Cases.cmake).
# REQUIRE adds to the elastic build every such case requires.
# ---------------------------------------------------------------------------

function(seissol_add_rupture)
  cmake_parse_arguments(RUP
      "EXPECT_ZERO;NO_SNAPSHOT;SNAPSHOT_EVERYWHERE"
      "NAME;FL;FAULT;MESH;RANKS;THREADS;EXPECT_FAILURE;RESTART"
      "SET;ENV;FILES;RESTART_SET;REQUIRE;EXPECT_LOG;EXPECT_SUMMARY;LABELS"
      ${ARGN})
  if (NOT RUP_MESH)
    set(RUP_MESH fault48)
  endif()
  set(options "")
  if (RUP_EXPECT_ZERO)
    list(APPEND options EXPECT_ZERO)
  else()
    list(APPEND options ACTIVITY "SRs|SRd:1e-6")
  endif()
  if (RUP_EXPECT_FAILURE)
    list(APPEND options EXPECT_FAILURE "${RUP_EXPECT_FAILURE}")
  endif()
  if (RUP_RANKS)
    list(APPEND options RANKS ${RUP_RANKS})
  endif()
  if (RUP_THREADS)
    list(APPEND options THREADS ${RUP_THREADS})
  endif()
  if (RUP_NO_SNAPSHOT)
    list(APPEND options NO_SNAPSHOT)
  endif()
  foreach (option ENV EXPECT_LOG EXPECT_SUMMARY)
    if (RUP_${option})
      list(APPEND options ${option} ${RUP_${option}})
    endif()
  endforeach()
  if (RUP_RESTART)
    list(APPEND options RESTART ${RUP_RESTART} RESTART_SET ${RUP_RESTART_SET})
  endif()
  seissol_add_minitest(
      NAME ${RUP_NAME}
      MESH ${RUP_MESH}
      PARAMETERS rupture.par
      # the quadrature rule on the fault changes the result of every case with one; it holds for
      # all configurations of the executable, so the name of the configuration does not carry it
      SNAPSHOT_KEY "{configuration}-{dr-quad-rule}"
      FILES ${RUP_FAULT} faultreceiver.dat ${RUP_FILES}
      STEPS 64
      REQUIRE equations=elastic ${RUP_REQUIRE}
      SET "DynamicRupture.FL=${RUP_FL}"
          "DynamicRupture.ModelFileName='${RUP_FAULT}'"
          ${RUP_SET}
      ${options}
      LABELS "dr;${RUP_LABELS}")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_plastic_relaxation(NAME <name> [STEPS n] [SET ...] [LABELS ...])
#
# A uniform initial stress beyond the yield of its Drucker-Prager material
# (cases/plasticity-overstress.yaml) on periodic162, which has no boundary to
# send out a wave from: the stress relaxes towards the yield uniformly, as
# run_case.py plastic computes it in closed form, which holds the volume
# receivers, the plastic strain of the wave field output, and the plastic
# moment and the strain energy of the energy output, to rounding.
# ---------------------------------------------------------------------------

function(seissol_add_plastic_relaxation)
  cmake_parse_arguments(PR "" "NAME;STEPS" "SET;LABELS" ${ARGN})
  if (NOT PR_STEPS)
    set(PR_STEPS 64)
  endif()
  seissol_add_minitest(
      NAME ${PR_NAME}
      MESH periodic162
      PARAMETERS wave.par
      STEPS ${PR_STEPS}
      REQUIRE equations=elastic
      SET "IniCondition.cICType='Zero'" "equations.Plasticity=1"
          "equations.PlasticityFileName='plasticity-overstress.yaml'"
          "Output.EnergyOutput=1" "Output.EnergyOutputInterval=1.220703125e-04"
          "Output.WaveFieldOutput=1" "Output.TimeInterval=2.44140625e-04"
          "Output.iPlasticityMask='1 1 1 1 1 1 1'" ${PR_SET}
      FILES plasticity-overstress.yaml
      ACTIVITY "s_xy:1e5"
      NO_SNAPSHOT
      LABELS "plasticity;exact;${PR_LABELS}")
  add_test(NAME verification.exact.${PR_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py plastic
                   --name ${PR_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${PR_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${PR_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/periodic162.json
                   --tolerance-double 1e-10
                   --tolerance-single 1e-4
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${PR_NAME}.json)
  set_tests_properties(verification.exact.${PR_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${PR_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;plasticity;exact;${PR_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${PR_NAME}\", \"mesh\": \"periodic162\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_plastic_wave(NAME <name> TV <time> [STEPS n] [SET ...] [LABELS ...])
#
# The planar wave of wave.par on periodic162 through Drucker-Prager parameters
# without cohesion, friction and initial stress (cases/plasticity-maxwell.yaml),
# under which every deviatoric stress relaxes towards zero with the time TV: a
# Maxwell body in shear, whose wave stays linear and disperses. run_case.py
# plastic holds the volume receivers, and the energies and the plastic moment of
# the energy output, against the wave as SeisSol splits each step into an
# elastic one and the relaxation, to the thresholds of
# cases/thresholds-plasticity.json, and reports how far the split lies from the
# Maxwell body itself.
# ---------------------------------------------------------------------------

function(seissol_add_plastic_wave)
  cmake_parse_arguments(PW "" "NAME;TV;STEPS" "SET;LABELS" ${ARGN})
  if (NOT PW_STEPS)
    set(PW_STEPS 512)
  endif()
  seissol_add_minitest(
      NAME ${PW_NAME}
      MESH periodic162
      PARAMETERS wave.par
      STEPS ${PW_STEPS}
      REQUIRE equations=elastic
      SET "equations.Plasticity=1" "equations.Tv=${PW_TV}"
          "equations.PlasticityFileName='plasticity-maxwell.yaml'"
          "Output.EnergyOutput=1" "Output.EnergyOutputInterval=9.765625e-04" ${PW_SET}
      FILES plasticity-maxwell.yaml
      ACTIVITY "s_xy:1e-3"
      NO_SNAPSHOT
      LABELS "plasticity;exact;${PW_LABELS}")
  add_test(NAME verification.exact.${PW_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py plastic
                   --name ${PW_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${PW_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${PW_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/periodic162.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-plasticity.json
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${PW_NAME}.json)
  set_tests_properties(verification.exact.${PW_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${PW_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;plasticity;exact;${PW_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${PW_NAME}\", \"mesh\": \"periodic162\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_wave(NAME <name> MESH <mesh> STEPS <n> [INITIAL <scenario>]
#                  [MATERIAL file] [RECEIVERS file] [RANKS n] [THREADS n]
#                  [TIMESTEP dt] [ANALYSIS] [ENERGIES interval]
#                  [LTS [SPEEDUP s]]
#                  [REQUIRE key=value ...] [SET Section.Key=Value ...]
#                  [ENV ...] [FILES ...] [LABELS label ...])
#
# A wave of the scenarios of SeisSol in a homogeneous medium, held against the
# solution that run_case.py wave computes on its own: the volume receivers, with
# the rotation and the strain rate of the velocity, and with ENERGIES, the
# energy output at this interval. ANALYSIS judges the analytical error that
# SeisSol reports at the end of the run as well, over the whole volume. The
# thresholds of both are in cases/thresholds-waves.json, by test and
# configuration: those of the solution under exact-<name>. The case is one of its
# own without a snapshot, as the exact solution is the better reference.
# ---------------------------------------------------------------------------

function(seissol_add_wave)
  cmake_parse_arguments(WV "ANALYSIS;LTS"
                        "NAME;MESH;STEPS;INITIAL;MATERIAL;RECEIVERS;RANKS;THREADS;TIMESTEP;ENERGIES;SPEEDUP"
                        "REQUIRE;SET;ENV;FILES;LABELS" ${ARGN})
  set(options "")
  foreach (option MATERIAL RANKS THREADS TIMESTEP SPEEDUP)
    if (WV_${option})
      list(APPEND options ${option} ${WV_${option}})
    endif()
  endforeach()
  if (WV_ANALYSIS)
    list(APPEND options THRESHOLDS thresholds-waves.json THRESHOLDS_BY case)
  endif()
  if (WV_LTS)
    list(APPEND options LTS)
  endif()
  if (WV_ENV)
    list(APPEND options ENV ${WV_ENV})
  endif()
  if (WV_INITIAL)
    list(APPEND WV_SET "IniCondition.cICType='${WV_INITIAL}'")
  endif()
  if (WV_RECEIVERS)
    list(APPEND WV_SET "Output.RFileName='${WV_RECEIVERS}'")
    list(APPEND WV_FILES ${WV_RECEIVERS})
  endif()
  if (WV_ENERGIES)
    list(APPEND WV_SET "Output.EnergyOutput=1" "Output.EnergyOutputInterval=${WV_ENERGIES}")
  endif()
  seissol_add_minitest(
      NAME ${WV_NAME}
      MESH ${WV_MESH}
      PARAMETERS wave.par
      STEPS ${WV_STEPS}
      REQUIRE ${WV_REQUIRE}
      SET "Output.ReceiverComputeRotation=1" "Output.ReceiverComputeStrainRate=1" ${WV_SET}
      FILES ${WV_FILES}
      ACTIVITY "v1|v2|v3:1e-12"
      NO_SNAPSHOT
      LABELS "waves;exact;${WV_LABELS}"
      ${options})
  add_test(NAME verification.exact.${WV_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py wave
                   --name ${WV_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${WV_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${WV_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/${WV_MESH}.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-waves.json
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${WV_NAME}.json)
  set_tests_properties(verification.exact.${WV_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${WV_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;waves;exact;${WV_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${WV_NAME}\", \"mesh\": \"${WV_MESH}\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_fault1d(NAME <name> FL <law> FAULT <file> [MESH mesh] [STEPS n]
#                     [MATERIAL file] [REQUIRE capability ...] [LTS]
#                     [FILES file ...] [SET ...] [LABELS label ...])
#
# A friction law on a fault1d mesh, held against the exact solution of the
# ordinary differential equation that every point of a uniform fault solves
# there (see fault1d.py), on fault2d, against the one of a forced rupture
# front (see fault1d.Front), or on fault2d-periodic, fault2d-surface and
# fault2d-cross, against the antiplane rupture of a spectral boundary integral
# method (see antiplane.py), which needs scipy. The run is a case of its own, without a snapshot,
# since the exact solution is the better reference; the comparison is a test of
# its own, so that it can be repeated, and its thresholds recorded, without
# running SeisSol again. Without MATERIAL, the case takes the material of its
# build, and without REQUIRE, it runs in elastic and anisotropic builds; a case
# in an anelastic or a porous medium requires its equations. FILES
# are further inputs, such as receivers that SET names. LTS steps locally (see
# seissol_add_minitest).
#
# A case on fault2d-periodic takes minutes, many times what the others take,
# in every configuration it runs in. It runs where scipy is there to compare it
# with, and in double precision, in order 6, without fused simulations only: in
# single precision, these cases deviate from the spectral method as in double,
# and in the other orders, which ci-cpu holds as well, and with fused
# simulations, of order 3, they have no thresholds to be judged by. The cases
# on fault1d hold the friction laws in those configurations. They carry the
# label spectral, so that a job without the time for them can leave them out.
#
# The spectral solution at the receivers is the same in every configuration
# that runs a case on fault2d-periodic; the comparisons keep it in
# SEISSOL_SPECTRAL_DIR, under a key of all that it is computed from, so that
# the first of them computes it and the others read it. RESOURCE_LOCK runs
# them one after another.
# ---------------------------------------------------------------------------

set(SEISSOL_SPECTRAL_DIR ${CMAKE_CURRENT_BINARY_DIR}/solutions)

function(seissol_add_fault1d)
  cmake_parse_arguments(F1D "LTS" "NAME;FL;FAULT;MESH;STEPS;MATERIAL" "SET;LABELS;REQUIRE;FILES"
                        ${ARGN})
  if (NOT F1D_MESH)
    set(F1D_MESH fault1d)
  endif()
  if (NOT F1D_STEPS)
    set(F1D_STEPS 1536)
  endif()
  # the exact solution holds for elastic media, isotropic or not, and for
  # isotropic anelastic and porous ones; an anisotropic build runs the isotropic
  # cases with the material of material-anisotropic.yaml
  if (NOT F1D_REQUIRE)
    set(F1D_REQUIRE "equations=elastic|anisotropic")
  endif()
  if (F1D_MESH MATCHES "^fault2d-(periodic|surface|cross)")
    list(APPEND F1D_REQUIRE "scipy=true" "precision=double" "order=6" "fused=1")
    list(APPEND F1D_LABELS spectral)
  endif()
  if (F1D_MATERIAL)
    set(F1D_MATERIAL MATERIAL ${F1D_MATERIAL})
  endif()
  set(F1D_OPTIONS "")
  if (F1D_LTS)
    set(F1D_OPTIONS LTS)
  endif()
  seissol_add_minitest(
      NAME ${F1D_NAME}
      MESH ${F1D_MESH}
      PARAMETERS rupture1d.par
      ${F1D_OPTIONS}
      ${F1D_MATERIAL}
      FILES ${F1D_FAULT} faultreceiver.dat ${F1D_FILES}
      STEPS ${F1D_STEPS}
      REQUIRE ${F1D_REQUIRE}
      SET "DynamicRupture.FL=${F1D_FL}"
          "DynamicRupture.ModelFileName='${F1D_FAULT}'"
          ${F1D_SET}
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3"
      LABELS "dr;exact;${F1D_LABELS}")

  add_test(NAME verification.exact.${F1D_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py exact
                   --name ${F1D_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${F1D_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${F1D_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/${F1D_MESH}.json
                   --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-fault1d.json
                   --solutions ${SEISSOL_SPECTRAL_DIR}
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${F1D_NAME}.json)
  set_tests_properties(verification.exact.${F1D_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED
      "case.${SEISSOL_VERIFICATION_CONFIG}.${F1D_NAME};minimesh.${F1D_MESH};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;dr;exact;${F1D_LABELS}")
  if (F1D_MESH MATCHES "^fault2d-(periodic|surface|cross)")
    set_tests_properties(verification.exact.${F1D_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
        RESOURCE_LOCK verification.spectral.${F1D_NAME})
  endif()
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${F1D_NAME}\", \"mesh\": \"${F1D_MESH}\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_strip(NAME <name> FAULT <file>)
#
# A rupture along a strip of a fault on fault3d-strip that is locked beside it,
# which runs on or stops by the energy that the width of the strip lets it
# release: run_case.py strip takes from the fault model which of them it has to
# do, and holds the slip that it leaves behind against the static one (see
# run_case.Strip). It takes cells enough along the fault and across the strip, and
# runs in order 4 and in double precision only.
# ---------------------------------------------------------------------------

function(seissol_add_strip)
  cmake_parse_arguments(ST "" "NAME;FAULT" "" ${ARGN})
  seissol_add_minitest(
      NAME ${ST_NAME}
      MESH fault3d-strip
      PARAMETERS rupture1d.par
      FILES ${ST_FAULT} faultreceiver3d-strip.dat
      TIMESTEP 2.44140625e-04
      STEPS 1280
      REQUIRE equations=elastic order=4 precision=double fused=1
      SET "DynamicRupture.FL=16"
          "DynamicRupture.ModelFileName='${ST_FAULT}'"
          "Pickpoint.PPFileName='faultreceiver3d-strip.dat'"
      NO_SNAPSHOT
      ACTIVITY "SRs|SRd:1e-3"
      LABELS "dr;exact;convergence")
  add_test(NAME verification.exact.${ST_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py strip
                   --name ${ST_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${ST_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${ST_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/fault3d-strip.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-fault1d.json
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${ST_NAME}.json)
  set_tests_properties(verification.exact.${ST_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED
      "case.${SEISSOL_VERIFICATION_CONFIG}.${ST_NAME};minimesh.fault3d-strip;verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;dr;exact;convergence")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${ST_NAME}\", \"mesh\": \"fault3d-strip\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_order(NAME <name> PROBLEM <problem> [LEAST_ORDER r]
#                   [THRESHOLDS file] LABELS <label> ...)
#
# Judge the order of convergence of two cases that run the same waves with an
# exact solution: NAME-coarse, and NAME-fine in cells half as long, with half the
# time step. From one to the other, the errors that run_case.py order finds have to
# fall with the order of the configuration, less 0.75 for meshes this coarse (see
# order_bounds there), or with LEAST_ORDER. THRESHOLDS is a table for those of the fine
# run. Where a build holds a configuration in several orders, their errors are held
# against each other as well (see the end of this file).
#
# Cases with LTS step with CFL = 0.4: with 0.5, the waves in a viscoelastic medium grow
# in order 7.
# ---------------------------------------------------------------------------

function(seissol_add_order)
  cmake_parse_arguments(OR "" "NAME;PROBLEM;LEAST_ORDER;THRESHOLDS" "LABELS" ${ARGN})
  set(arguments --name ${OR_NAME} --problem ${OR_PROBLEM})
  set(fixtures verification)
  foreach (name coarse fine)
    set(case ${OR_NAME}-${name})
    list(APPEND fixtures case.${SEISSOL_VERIFICATION_CONFIG}.${case})
    list(APPEND arguments
         --${name} ${SEISSOL_VERIFICATION_DIR}/work/${case}
         --${name}-result ${SEISSOL_VERIFICATION_DIR}/results/${case}.json)
  endforeach()
  if (OR_LEAST_ORDER)
    list(APPEND arguments --least-order ${OR_LEAST_ORDER})
  endif()
  if (OR_THRESHOLDS)
    list(APPEND arguments --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/${OR_THRESHOLDS})
  endif()
  add_test(NAME verification.order.${OR_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py order
                   ${arguments}
                   --result ${SEISSOL_VERIFICATION_DIR}/results/order-${OR_NAME}.json)
  set_tests_properties(verification.order.${OR_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "${fixtures}"
      FIXTURES_SETUP order.${SEISSOL_VERIFICATION_CONFIG}.${OR_NAME}
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;${OR_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"order-${OR_NAME}\", \"mesh\": \"-\", \"requires\": []},\n")
  if (NOT OR_LEAST_ORDER)
    set_property(GLOBAL APPEND PROPERTY SEISSOL_ORDER_CASES ${OR_NAME})
  endif()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_wave_order(NAME <name> [LTS])
#
# The planar wave oblique to a periodic mesh whose vertices are off the lattice, in
# every material, on periodicskew288 as NAME-coarse and on periodicskew1152 as
# NAME-fine; with LTS, on meshes of cells of different size along y, in clusters. The
# errors are those that SeisSol reports at the end of either run, for each quantity
# by itself.
#
# The media are such that the waves show all that a material adds: the anisotropic one
# is tilted against the axes, and the porous one as permeable as gravel. In a rock as
# tight as that of material-poroelastic.yaml, the drag stops the pore fluid within a
# fraction of a time step. The error of its velocity relative to the rock then goes with
# the time step and exceeds all others, and at the CFL limit it falls more slowly than
# the order says. In single precision, rounding would set the errors of the high orders.
# ---------------------------------------------------------------------------

function(seissol_add_wave_order)
  cmake_parse_arguments(WO "LTS" "NAME" "" ${ARGN})
  set(options "")
  set(suffix "")
  set(cfl "")
  set(labels "waves;exact;convergence")
  if (WO_LTS)
    set(options LTS)
    set(suffix "-lts")
    set(cfl "Discretization.CFL=0.4")
    list(APPEND labels lts)
  endif()
  set(material material-${SEISSOL_CAP_MATERIALS}.yaml)
  if (SEISSOL_CAP_MATERIALS STREQUAL "anisotropic")
    set(material material-fault1d-anisotropic.yaml)
  elseif (SEISSOL_CAP_MATERIALS STREQUAL "poroelastic")
    set(material material-poroelastic-permeable.yaml)
  endif()
  # below the CFL limit of either mesh up to order 8
  foreach (run "coarse|periodicskew288|3.0517578125e-05|128"
               "fine|periodicskew1152|1.52587890625e-05|256")
    string(REPLACE "|" ";" run "${run}")
    list(GET run 0 name)
    list(GET run 1 mesh)
    list(GET run 2 step)
    list(GET run 3 steps)
    seissol_add_minitest(
        NAME ${WO_NAME}-${name}
        MESH ${mesh}${suffix}
        PARAMETERS wave.par
        MATERIAL ${material}
        FILES receiver-periodicskew.dat
        TIMESTEP ${step}
        STEPS ${steps}
        THRESHOLDS thresholds-waves.json
        THRESHOLDS_BY case
        REQUIRE ${SEISSOL_WAVE_MATERIALS} precision=double
        SET "IniCondition.kVec=0.06283185307179587 0.06283185307179587 0.0"
            "Output.RFileName='receiver-periodicskew.dat'"
            ${cfl}
        NO_SNAPSHOT
        ACTIVITY "v1|v2:1e-12"
        LABELS "${labels}"
        ${options})
  endforeach()
  seissol_add_order(NAME ${WO_NAME} PROBLEM planar-wave LABELS "${labels}")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_fault_modes(NAME <name> PROBLEM free|slide|weakening
#                         [LEAST_ORDER r] [LTS])
#
# Waves of a box with a slipping fault that are exact and smooth in space and
# time (see faultmodes.py). They run on faultskew288, as NAME-coarse, and on
# faultskew1152, whose cells are half as long, as NAME-fine, with half the time
# step; with LTS, on meshes of cells of different size along the fault, in
# clusters. The errors are those of the outputs of the fault and of the wave field at
# the end of either run; those of the fine run have to stay below the thresholds of
# cases/thresholds-faultmodes.json. LEAST_ORDER is for a friction law that does not
# reach the order of the configuration. In single precision, rounding is all that is
# left of the errors. The waves at the start are functions in an
# easi file, for which easi needs Lua. (With functions of the time as well, SeisSol
# would compare the waves by itself; but these need easi 1.5, and not every machine
# has it.)
#
# The solid attenuates P and S waves alike in the viscoelastic builds, by mechanisms
# about the frequencies of the waves, 1.5 to 5 Hz, and the porous medium is as permeable
# as gravel, as for the waves of seissol_add_wave_order.
# ---------------------------------------------------------------------------

function(seissol_add_fault_modes)
  cmake_parse_arguments(FM "LTS" "NAME;PROBLEM;LEAST_ORDER" "" ${ARGN})
  set(material material-${SEISSOL_CAP_MATERIALS}.yaml)
  set(equations "elastic|anisotropic")
  if (NOT FM_PROBLEM STREQUAL "weakening")
    string(APPEND equations "|viscoelastic|poroelastic")
  endif()
  if (SEISSOL_CAP_MATERIALS STREQUAL "viscoelastic")
    set(material material-faultmodes-viscoelastic.yaml)
  elseif (SEISSOL_CAP_MATERIALS STREQUAL "poroelastic")
    set(material material-poroelastic-permeable.yaml)
  endif()
  set(SEISSOL_ANELASTIC_CENTRAL 3.0)
  set(SEISSOL_ANELASTIC_RATIO 100.0)

  # the states at the start and the faults of all problems, by the medium
  set(files ${SEISSOL_VERIFICATION_DIR}/faultmodes)
  set(writer verification.faultmodes${SEISSOL_VERIFICATION_SUFFIX})
  if ("${SEISSOL_CAP_MATERIALS}" MATCHES "^(elastic|anisotropic|viscoelastic|poroelastic)$" AND
      NOT TEST ${writer})
    set(attenuation "")
    if (SEISSOL_CAP_MATERIALS STREQUAL "viscoelastic")
      set(attenuation --attenuation ${SEISSOL_ANELASTIC_CENTRAL} ${SEISSOL_ANELASTIC_RATIO}
                      ${SEISSOL_CAP_MECHANISMS})
    endif()
    add_test(NAME ${writer}
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/faultmodes.py
                     write ${files} ${CMAKE_CURRENT_SOURCE_DIR}/cases/${material} ${attenuation})
    set_tests_properties(${writer} PROPERTIES
                         FIXTURES_SETUP faultmodes.${SEISSOL_VERIFICATION_CONFIG}
                         LABELS "verification;dr")
  endif()

  set(options "")
  set(suffix "")
  set(cfl "")
  if (FM_LTS)
    set(options LTS)
    set(suffix "-lts")
    set(cfl "Discretization.CFL=0.4")
  endif()
  foreach (run "coarse|faultskew288|2.44140625e-04|500" "fine|faultskew1152|1.220703125e-04|1000")
    string(REPLACE "|" ";" run "${run}")
    list(GET run 0 name)
    list(GET run 1 mesh)
    list(GET run 2 step)
    list(GET run 3 steps)
    string(APPEND mesh ${suffix})
    set(case ${FM_NAME}-${name})
    seissol_add_minitest(
        NAME ${case}
        MESH ${mesh}
        PARAMETERS rupture1d.par
        MATERIAL ${material}
        FILES "${files}/faultmodes-${FM_PROBLEM}-initial.yaml"
              "${files}/faultmodes-${FM_PROBLEM}-fault.yaml"
              receiver-faultmodes.dat
        TIMESTEP ${step}
        STEPS ${steps}
        REQUIRE equations=${equations} precision=double fused=1 easi-lua=true
        SET "IniCondition.cICType='easi'"
            "IniCondition.filename='faultmodes-${FM_PROBLEM}-initial.yaml'"
            "IniCondition.hastime=0"
            "DynamicRupture.FL=16"
            "DynamicRupture.ModelFileName='faultmodes-${FM_PROBLEM}-fault.yaml'"
            "DynamicRupture.OutputPointType=4"
            "DynamicRupture.SlipRateOutputType=0"
            "Elementwise.printtimeinterval_sec=0.1220703125"
            "Elementwise.OutputMask=1 1 1 1 1 1 0 1 1 1 1 0"
            "Elementwise.refinement_strategy=2"
            "Elementwise.refinement=1"
            "Output.WaveFieldOutput=1"
            "Output.iOutputMask=1 1 1 1 1 1 1 1 1 1 1 1 1"
            "Output.TimeInterval=0.1220703125"
            "Output.Refinement=2"
            "Output.RFileName='receiver-faultmodes.dat'"
            "Output.EnergyOutput=0"
            ${cfl}
        NO_SNAPSHOT
        ACTIVITY "v2:1e-2"
        LABELS "dr;exact;convergence"
        ${options})
    # the files of the problem come from a test of their own
    set_property(TEST verification.${case}${SEISSOL_VERIFICATION_SUFFIX}
                 APPEND PROPERTY FIXTURES_REQUIRED faultmodes.${SEISSOL_VERIFICATION_CONFIG})
  endforeach()
  set(judged "")
  if (FM_LEAST_ORDER)
    set(judged LEAST_ORDER ${FM_LEAST_ORDER})
  endif()
  seissol_add_order(NAME ${FM_NAME} PROBLEM ${FM_PROBLEM} ${judged}
                    THRESHOLDS thresholds-faultmodes.json
                    LABELS "dr;exact;convergence")
endfunction()

# ---------------------------------------------------------------------------
# The cases of Cases.cmake, for every configuration they are registered for.
#
# The tests of a configuration carry its name, as in
# verification.smoke-box48<elastic-o6-f64>, and work in a
# directory of their own; the runner chooses the configuration of the
# executable with SEISSOL_CONFIGURATION. The coverage test of a configuration
# runs after its cases because it cleans up the fixture they require, and fails
# when a declared case has never been run by any build.
# ---------------------------------------------------------------------------

if (SEISSOL_VERIFICATION_CONFIGS STREQUAL "all")
  set(verification_configs ${SEISSOL_CONFIG_NAMES})
elseif (SEISSOL_VERIFICATION_CONFIGS STREQUAL "first")
  list(GET SEISSOL_CONFIG_NAMES 0 verification_configs)
else()
  set(verification_configs ${SEISSOL_VERIFICATION_CONFIGS})
endif()
message(STATUS "Verification: cases for ${verification_configs}")

# all configurations of the executable, which a case that computes in several of them requires
list(TRANSFORM SEISSOL_CONFIG_NAMES REPLACE "^(.+)$" "\"\\1\"" OUTPUT_VARIABLE quoted_names)
string(JOIN ", " SEISSOL_CAP_CONFIGURATIONS ${quoted_names})

foreach (SEISSOL_VERIFICATION_CONFIG IN LISTS verification_configs)
  list(FIND SEISSOL_CONFIG_NAMES ${SEISSOL_VERIFICATION_CONFIG} index)
  if (index LESS 0)
    message(FATAL_ERROR "SEISSOL_VERIFICATION_CONFIGS: ${SEISSOL_VERIFICATION_CONFIG} is not "
                        "built; the build holds ${SEISSOL_CONFIG_NAMES}")
  endif()
  # what the configuration is, for capabilities.json and the snapshot keys; the quadrature rule of
  # the dynamic rupture faces is the one of the executable
  foreach (property MATERIALS SOLVERS MECHANISMS ORDERS PRECISIONS SIMULATIONS)
    list(GET SEISSOL_CONFIG_${property} ${index} SEISSOL_CAP_${property})
  endforeach()
  set(SEISSOL_CAP_DRQUADRULE ${DR_QUAD_RULE})
  set(SEISSOL_BUILD_CONFIGURATION ${SEISSOL_VERIFICATION_CONFIG})
  set(SEISSOL_VERIFICATION_SUFFIX "<${SEISSOL_VERIFICATION_CONFIG}>")
  set(SEISSOL_VERIFICATION_DIR ${CMAKE_CURRENT_BINARY_DIR}/${SEISSOL_VERIFICATION_CONFIG})
  configure_file(
      ${CMAKE_CURRENT_SOURCE_DIR}/Capabilities.json.in
      ${SEISSOL_VERIFICATION_DIR}/capabilities.json
      @ONLY
  )

  set_property(GLOBAL PROPERTY SEISSOL_DECLARED_CASES "")
  include(${CMAKE_CURRENT_SOURCE_DIR}/Cases.cmake)

  get_property(declared GLOBAL PROPERTY SEISSOL_DECLARED_CASES)
  string(REGEX REPLACE ",\n$" "\n" declared "${declared}")
  file(GENERATE
       OUTPUT ${SEISSOL_VERIFICATION_DIR}/declared.json
       CONTENT "{\n  \"cases\": [\n${declared}  ]\n}\n")

  add_test(NAME verification.coverage${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py coverage
                   --declared ${SEISSOL_VERIFICATION_DIR}/declared.json
                   --results ${SEISSOL_VERIFICATION_DIR}/results)
  set_tests_properties(verification.coverage${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
                       FIXTURES_CLEANUP verification
                       LABELS "verification;coverage")
endforeach()

# ---------------------------------------------------------------------------
# From order to order. A build may hold configurations that differ in their order
# alone; on the same mesh, the errors of the cases of seissol_add_order have to fall
# from each of these orders to the next one (verification.orders.<case>.<configuration
# without its order>). For the other materials, the thresholds have to, which hold the
# errors of every build below them.
# ---------------------------------------------------------------------------

get_property(order_cases GLOBAL PROPERTY SEISSOL_ORDER_CASES)
list(REMOVE_DUPLICATES order_cases)
set(families "")
foreach (config IN LISTS verification_configs)
  string(REGEX REPLACE "-o[0-9]+" "" family "${config}")
  list(APPEND families ${family})
  list(APPEND configs_of_${family} ${config})
endforeach()
list(REMOVE_DUPLICATES families)
foreach (family IN LISTS families)
  list(LENGTH configs_of_${family} count)
  if (count LESS 2)
    continue()
  endif()
  foreach (case IN LISTS order_cases)
    set(results "")
    set(fixtures "")
    foreach (config IN LISTS configs_of_${family})
      list(APPEND results ${CMAKE_CURRENT_BINARY_DIR}/${config}/results/order-${case}.json)
      list(APPEND fixtures order.${config}.${case})
    endforeach()
    add_test(NAME verification.orders.${case}.${family}
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py orders --results ${results})
    set_tests_properties(verification.orders.${case}.${family} PROPERTIES
                         SKIP_RETURN_CODE 77
                         FIXTURES_REQUIRED "${fixtures}"
                         LABELS "verification;exact;convergence")
  endforeach()
endforeach()

add_test(NAME verification.orders.thresholds
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py orders
                 --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds.json
                              ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-waves.json
                              ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-faultmodes.json
                 --cases convergence ${order_cases})
set_tests_properties(verification.orders.thresholds PROPERTIES
                     LABELS "verification;smoke")

# ---------------------------------------------------------------------------
# The suite of an installation, which run_suite.py runs against the installed
# executable, without the build, e.g. on a machine with a GPU, which the build
# does not need: the scripts, the cases and the snapshot references, what the
# configuration wrote to the build (to build/ of the suite), and suite.json,
# what CTest knows of the tests of the build, which the installation writes.
# Each executable has a suite of its own, under its name, as the builds of
# several executables may share an installation.
# ---------------------------------------------------------------------------

set(SEISSOL_SUITE_DESTINATION
    share/seissol/verification/$<TARGET_FILE_BASE_NAME:seissol-bin>)
file(GLOB suite_scripts ${CMAKE_CURRENT_SOURCE_DIR}/*.py)
install(FILES ${suite_scripts} DESTINATION ${SEISSOL_SUITE_DESTINATION})
install(DIRECTORY cases DESTINATION ${SEISSOL_SUITE_DESTINATION})
install(DIRECTORY ${SEISSOL_SNAPSHOT_DIR}/ DESTINATION ${SEISSOL_SUITE_DESTINATION}/references)
set(suite_files environment.json)
foreach (config IN LISTS verification_configs)
  list(APPEND suite_files ${config}/capabilities.json ${config}/declared.json)
endforeach()
foreach (file IN LISTS suite_files)
  get_filename_component(directory ${file} DIRECTORY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/${file}
          DESTINATION ${SEISSOL_SUITE_DESTINATION}/build/${directory})
endforeach()
list(TRANSFORM suite_files REPLACE "^(.+)$" "\"\\1\"" OUTPUT_VARIABLE quoted_files)
string(JOIN ", " suite_files_json ${quoted_files})
file(GENERATE
     OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/suite-origin.json
     CONTENT "{
  \"source\": \"${CMAKE_CURRENT_SOURCE_DIR}\",
  \"references\": \"${SEISSOL_SNAPSHOT_DIR}\",
  \"project\": \"${PROJECT_SOURCE_DIR}\",
  \"build\": \"${CMAKE_CURRENT_BINARY_DIR}\",
  \"binary\": \"$<TARGET_FILE:seissol-bin>\",
  \"python\": \"${Python3_EXECUTABLE}\",
  \"mpiexec\": \"${MPIEXEC_EXECUTABLE}\",
  \"files\": [${suite_files_json}]
}
")
# the destination names the executable, which only the generation knows
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/InstallSuite.cmake.in
               ${CMAKE_CURRENT_BINARY_DIR}/InstallSuite.cmake.configured @ONLY)
file(GENERATE OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/InstallSuite.cmake
     INPUT ${CMAKE_CURRENT_BINARY_DIR}/InstallSuite.cmake.configured)
install(SCRIPT ${CMAKE_CURRENT_BINARY_DIR}/InstallSuite.cmake)
