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
                  "Without them, no mini mesh can be generated and none of the cases runs.")
endif()

# The spectral method that the cases on fault2d-periodic are held against needs scipy as well.
# Without it, there is nothing to compare those runs with, which take minutes each; they are skipped
# then, as their comparisons are, by the capability scipy of capabilities.json. (The modules, as
# scipy_loads in antiplane.py: where scipy does not fit to numpy, scipy itself loads all the same.)
execute_process(COMMAND ${Python3_EXECUTABLE}
                        -c "from scipy import fft, integrate, sparse, special"
                RESULT_VARIABLE SEISSOL_SCIPY_MODULE
                OUTPUT_QUIET ERROR_QUIET)
if (SEISSOL_SCIPY_MODULE EQUAL 0)
  set(SEISSOL_CAP_SCIPY "true")
else()
  set(SEISSOL_CAP_SCIPY "false")
endif()

set(SEISSOL_MINITEST_TIMEOUT 300 CACHE STRING
    "Timeout in seconds for a single verification case; one of order 7 or 8, and one whose cells \
hold a material that varies inside them or are curved, gets four times as much, with a \
poroelastic medium of order 6 or more twenty times as much")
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

# 2^-14 s. It lies below the CFL limit of every mini mesh of straight cells up
# to order 8 for the materials in cases/, with a margin of at least 1.26, so the
# cap in FixTimeStep is what sets the step; on one of curved cells, the cases of
# the orders 7 and 8 take half of it (see seissol_add_minitest). Being a power
# of two, it also keeps N * dt and the accumulated time exact; the runner
# insists on both.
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

foreach (flag MPI OPENMP MATERIAL_NODAL)
  if (${flag})
    set(SEISSOL_CAP_${flag} "true")
  else()
    set(SEISSOL_CAP_${flag} "false")
  endif()
endforeach()
# A curved cell samples its material as a cell of MATERIAL_NODAL does, and SeisSol treats a build
# with either alike (AnyNodalMaterial): what a case asks of a build without a material that varies
# inside a cell, a build with curved cells lacks as well.
if (CURVILINEAR)
  set(SEISSOL_CAP_MATERIAL_NODAL "true")
endif()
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
                fault2d-periodic mat48 mat324-lts periodicx72 periodic162 periodic324
                periodic324-halves column1296 open96 slot60
                box48-relabel fault48-relabel fault1d-relabel fault2d-periodic-relabel
                box48-lts
                fault1d-dip60 fault1d-dip30 fault1d-flat fault1d-lts fault2d-surface
                fault1d-long fault1d-long-bimaterial fault1d-across fault1d-beside fault2d-cross
                fault3d-strip
                periodic216-halves matfault48 fault324-lts periodic216-fault
                mat48-bent periodic162-bent periodic324-bent periodic216-halves-bent fault1d-bent
                fault1d-bimaterial-bent fault1d-long-bimaterial-bent matfault48-bent
                 periodic216-fault-bent surface96-bent fault1d-curved fault1d-periodic-curved
                 layer192 layer192-sphere ring432 ring432-fault ring432-fault-upright
                 half48 mirrored96 half48-bent mirrored96-bent
                periodic324-lts periodic324-lts-bent periodic324-lts-fault-bent box324-lts
                box324-lts-bent)
  seissol_add_minimesh(NAME ${preset} PRESET ${preset})
endforeach()
# those of the waves with an exact solution (seissol_add_wave), with receivers of their own
set(SEISSOL_WAVE_MESHES ocean96 ocean120-lts scholte108 snell48 lts120 lts120-near)
foreach (preset ${SEISSOL_WAVE_MESHES})
  seissol_add_minimesh(NAME ${preset} PRESET ${preset})
endforeach()

# Analytical has meshes of its own (skew48-analytical and box162-analytical,
# below), for scenarios with an exact solution. Free surface with gravity is
# meant for acoustic media only. fsg2 is there for cells with two such faces, a
# case still to be looked at in the implementation. A Kuhn tetrahedron touches
# exactly one lower and one upper cube plane, on different axes, so two upper
# planes never share a cell; zmax with xmin gives one such cell.
seissol_add_minimesh(NAME box6-outflow PRESET box6 ARGS --bc all=outflow)
seissol_add_minimesh(NAME box6-mixed PRESET box6
                     ARGS --bc xmin=free-surface,xmax=outflow,ymin=outflow,ymax=free-surface,zmin=free-surface,zmax=outflow)
seissol_add_minimesh(NAME box6-fsg PRESET box6 ARGS --bc zmax=free-surface-gravity)
seissol_add_minimesh(NAME box6-fsg2 PRESET box6
                     ARGS --bc zmax=free-surface-gravity,xmin=free-surface-gravity)
# absorbing boundaries of several tags, which a face map of the case knows: one tag for each axis
# and one above; and two tags on one plane
seissol_add_minimesh(NAME open96-tags PRESET open96
                     ARGS --bc xmin=11,xmax=11,ymin=10,ymax=10,zmin=10,zmax=12)
seissol_add_minimesh(NAME open96-halves PRESET open96
                     ARGS --bc all=10,xmin=12,ymax-upper=11,zmin-upper=12)
# box48 less (0.5, -0.25, 1) and 1024 times smaller, for the displacement and the scaling of a mesh
seissol_add_minimesh(NAME box48-small PRESET box48
                     ARGS --size 0.09765625,0.09765625,0.09765625
                          --origin=-0.548828125,0.201171875,-1.048828125)
# the cases give the Dirichlet faces their ghost state in an easi file
seissol_add_minimesh(NAME box48-dirichlet PRESET box48 ARGS --bc xmin=dirichlet)
seissol_add_minimesh(NAME mat48-dirichlet PRESET mat48 ARGS --bc all=dirichlet)
# two walls, without an end along them
seissol_add_minimesh(NAME walls162 PRESET box48
                     ARGS --cells 3,3,3 --periodic y --periodic z
                          --bc xmin=dirichlet,xmax=dirichlet)
# two free surfaces, without an end along them; and with curved cells between the two planes
seissol_add_minimesh(NAME plate162 PRESET box48
                     ARGS --cells 3,3,3 --periodic x --periodic y
                          --bc zmin=free-surface,zmax=free-surface)
seissol_add_minimesh(NAME plate162-bent PRESET box48
                     ARGS --cells 3,3,3 --periodic x --periodic y
                          --bc zmin=free-surface,zmax=free-surface --bend 0.03 --flat z)
# the exact solution of the scenario behind every outer face
seissol_add_minimesh(NAME skew48-analytical PRESET skew48 ARGS --bc all=analytical)

# meshes elsewhere and in other units, which the run moves back by &MeshNml: by a matrix that turns,
# shears and stretches; by one that swaps x and y, which mirrors the cells; and by one that
# stretches the axes by powers of two, which is exact
set(SEISSOL_PLACED_MESHES skew48-placed skew48-mirrored mat48-bent-mirrored lts120-placed)
seissol_add_minimesh(NAME skew48-placed PRESET skew48
                     ARGS --displacement=12.5,-40,7.3
                          --scaling=1.5,-0.4,0.3,0.6,0.8,-0.2,-0.1,0.5,1.2)
seissol_add_minimesh(NAME skew48-mirrored PRESET skew48 ARGS --scaling=0,2,0,0.5,0,0,0,0,1)
seissol_add_minimesh(NAME mat48-bent-mirrored PRESET mat48-bent
                     ARGS --scaling=0,2,0,0.5,0,0,0,0,1)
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
seissol_add_minimesh(NAME mat48-dirichlet-bent PRESET mat48-bent ARGS --bc all=dirichlet)
# the cells of periodic162 and of periodic162-bent, whose outer faces take the solution itself
seissol_add_minimesh(NAME box162-analytical PRESET box48 ARGS --cells 3,3,3 --bc all=analytical)
seissol_add_minimesh(NAME box162-analytical-bent PRESET box48
                     ARGS --cells 3,3,3 --bend 0.03 --bc all=analytical)

add_test(NAME verification.minimesh.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py self-test)
set_tests_properties(verification.minimesh.self-test PROPERTIES
                     LABELS "verification;smoke")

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

# the exact oscillation of the ocean of layer192-sphere, against the equations it solves
add_test(NAME verification.ocean.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/ocean.py self-test)
set_tests_properties(verification.ocean.self-test PROPERTIES
                     LABELS "verification;smoke")

# the exact oscillation of a ring of two media on ring432, against the equations it solves, and the
# polynomials that its initial state is written as
add_test(NAME verification.ring.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/ring.py self-test)
set_tests_properties(verification.ring.self-test PROPERTIES
                     LABELS "verification;smoke")

# the exact relaxation of a solid that is sheared at a constant rate, against the inverse transform of
# its modulus and the work of the walls
add_test(NAME verification.sheared.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/sheared.py self-test)
set_tests_properties(verification.sheared.self-test PROPERTIES
                     LABELS "verification;smoke")

# the exact swing of a layer that softens towards its surfaces, against the equations of motion and
# the balance of its energies
add_test(NAME verification.graded.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/graded.py self-test)
set_tests_properties(verification.graded.self-test PROPERTIES
                     LABELS "verification;smoke")

# the exact slip of a fault along a ring on ring432-fault-upright, against the solution by Bessel
# functions, that of a plane fault and the balance of its energies
add_test(NAME verification.ringfault.self-test
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/ringfault.py self-test)
set_tests_properties(verification.ringfault.self-test PROPERTIES
                     LABELS "verification;dr;smoke")

# every receiver strictly inside a cell of every mesh, but of fault2d-surface, whose cases take
# receivers of their own (below), as it is the half y > 0 of fault2d-periodic, and those of the
# layers, the rings and the halves x < 0 (half48) do, of box48-lts, whose case puts them at points of its
# outputs, of the meshes of the waves (below), and of the ones that the run moves to where another one is
# (box48-small and those of SEISSOL_PLACED_MESHES); see minimesh.py locate
get_property(meshes GLOBAL PROPERTY SEISSOL_MINIMESHES)
list(REMOVE_ITEM meshes fault2d-surface box48-lts box48-small layer192 layer192-sphere ring432 ring432-fault
     ring432-fault-upright half48 half48-bent ${SEISSOL_WAVE_MESHES} ${SEISSOL_PLACED_MESHES})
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
                 ${SEISSOL_MINIMESH_DIR}/fault1d-across.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/matfault48.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-bent.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-bimaterial-bent.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/fault1d-long-bimaterial-bent.puml.h5)
set_tests_properties(verification.faultreceivers PROPERTIES
                     FIXTURES_REQUIRED
                     "minimesh.fault48;minimesh.faultskew48;minimesh.fault1d;minimesh.fault1d-bimaterial;minimesh.fault1d-long;minimesh.fault1d-long-bimaterial;minimesh.fault1d-across;minimesh.matfault48;minimesh.fault1d-bent;minimesh.fault1d-bimaterial-bent;minimesh.fault1d-long-bimaterial-bent"
                     LABELS "verification;smoke;dr")

# the receivers of the layers, near their surface as well as near their bottom
add_test(NAME verification.receivers-ocean-layer
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver-ocean-layer.dat
                 ${SEISSOL_MINIMESH_DIR}/layer192.puml.h5
                 ${SEISSOL_MINIMESH_DIR}/layer192-sphere.puml.h5)
set_tests_properties(verification.receivers-ocean-layer PROPERTIES
                     FIXTURES_REQUIRED "minimesh.layer192;minimesh.layer192-sphere"
                     LABELS "verification;smoke")

# the receivers of the halves x < 0, which their comparisons look for in the whole as well
set(half_files "")
set(half_fixtures "")
foreach (mesh half48 mirrored96 half48-bent mirrored96-bent)
  list(APPEND half_files ${SEISSOL_MINIMESH_DIR}/${mesh}.puml.h5)
  list(APPEND half_fixtures minimesh.${mesh})
endforeach()
add_test(NAME verification.receivers-symmetric
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver-symmetric.dat ${half_files})
set_tests_properties(verification.receivers-symmetric PROPERTIES
                     FIXTURES_REQUIRED "${half_fixtures}"
                     LABELS "verification;smoke")

# the receivers of the patchworks, on the presets their meshes are made of
set(patchwork_files "")
set(patchwork_fixtures "")
foreach (mesh mat324-lts fault324-lts periodic324-lts periodic324-lts-bent
              periodic324-lts-fault-bent box324-lts-bent)
  list(APPEND patchwork_files ${SEISSOL_MINIMESH_DIR}/${mesh}.puml.h5)
  list(APPEND patchwork_fixtures minimesh.${mesh})
endforeach()
add_test(NAME verification.receivers-patchwork
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver-patchwork.dat ${patchwork_files})
set_tests_properties(verification.receivers-patchwork PROPERTIES
                     FIXTURES_REQUIRED "${patchwork_fixtures}"
                     LABELS "verification;smoke")

# the receivers of the rings, in both of their layers
add_test(NAME verification.receivers-ring
         COMMAND ${Python3_EXECUTABLE}
                 ${CMAKE_CURRENT_SOURCE_DIR}/minimesh.py locate
                 ${CMAKE_CURRENT_SOURCE_DIR}/cases/receiver-ring.dat
                 ${SEISSOL_MINIMESH_DIR}/ring432.puml.h5)
set_tests_properties(verification.receivers-ring PROPERTIES
                     FIXTURES_REQUIRED "minimesh.ring432"
                     LABELS "verification;smoke")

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
foreach (pair "ocean:ocean96;ocean120-lts" "interface:scholte108;snell48" "lts:lts120;lts120-near")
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

# Finite sources in the NRF format, which only a build with netCDF reads, and the same ones as the
# point sources of FSRM files, for as many fused simulations as the sources in cases/ (sources.py).
set(SEISSOL_FINITE_SOURCES ${CMAKE_CURRENT_BINARY_DIR}/sources)
if (NETCDF)
  add_test(NAME verification.sources
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/sources.py
                   --finite ${SEISSOL_FINITE_SOURCES} 1 8 32)
  set_tests_properties(verification.sources PROPERTIES
                       FIXTURES_SETUP finite-sources
                       LABELS "verification;source;nrf")
endif()

# ---------------------------------------------------------------------------
# seissol_add_minitest(NAME <name> MESH <mesh> PARAMETERS <file>
#                      [MATERIAL file] [RANKS n] [THREADS n] [STEPS n]
#                      [TIMESTEP dt] [THRESHOLDS file [THRESHOLDS_BY case|mesh]]
#                      [EXPECT_ZERO]
#                      [EXPECT_FAILURE regex] [NO_SNAPSHOT] [SNAPSHOT_KEY key]
#                      [SNAPSHOT_EVERYWHERE] [LTS [SPEEDUP s]]
#                      [GENERATE_MESH]
#                      [REQUIRE key=value ...] [SET Section.Key=Value ...]
#                      [ENV NAME=VALUE ...] [FILES name ...]
#                      [CONFIG_MAP group,...:configuration ...]
#                      [ACTIVITY column:threshold[:threshold] ...]
#                      [AT_MOST column:bound[:bound] ...]
#                      [EXPECT_SUMMARY path=value ...] [EXPECT_LOG regex ...]
#                      [EXPECT_QUANTITIES output=names ...]
#                      [RESTART step [RESTART_SET Section.Key=Value ...]]
#                      [OUTPUT_POINTS degree] [SOURCES digits] [LABELS label ...])
#
# ACTIVITY and AT_MOST require the largest size of a column of the receivers, on
# and off the fault, to exceed a threshold and to stay within a bound. Of several
# columns, separated by |, one has to exceed the threshold, and all have to stay
# within the bound. A second bound is the one of a build in single precision, for
# what holds to rounding, such as a state of rest: v1|v2|v3:1e-12:1e-4.
#
# CONFIG_MAP gives the entries of equations.ConfigMap, the configurations of the
# cells by their groups, where there are several (its separator is CMake's).
#
# EXPECT_SUMMARY requires values of the run summary, the path through its keys
# separated by dots: e.g. simulation.cellUpdates, which counts the time steps.
# EXPECT_LOG requires a match in the log, for what the run summary does not know.
# EXPECT_QUANTITIES requires the quantities that an Xdmf output holds, separated
# by blanks: no fewer and no more.
#
# REQUIRE is matched against capabilities.json by the runner, not here: a case
# that this build cannot run has to remain a visible skip. File names and
# overrides may contain {equations}, {order} or {precision}; MATERIAL defaults
# to material-{equations}.yaml, and a build whose equation system has no such
# file yet skips the case, which keeps that gap visible as well.
#
# The easi files of a case do without !FunctionMap and !LuaMap, which is checked
# below: most CI jobs build easi without Lua and ImpalaJIT, which it needs for
# them (scripts/ci/build-easi.sh). A cosine can be a !PolynomialMap. And an
# !EvalModel does not go below a filter, such as !GroupFilter: easi before 1.5.2,
# which the CI images have, then writes behind the end of its values.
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
# Without a TIMESTEP, a case takes SEISSOL_MINITEST_TIMESTEP, and one on a mesh of
# curved cells in the order 7 or 8 half of it and twice as many STEPS.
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
# A case with GENERATE_MESH has SeisSol generate its mesh, a plain box, with
# the cube generator rather than read it: MESH then only gives the box.
#
# A case with OUTPUT_POINTS takes volume receivers at points of the outputs of
# the wave field and of the free surface instead of those of receiver.dat (see
# seissol_add_output_check, which sets up such cases).
#
# A case with SOURCES has a point source, a force and a moment, in every cell of
# the media whose digits these are, the last ones of the groups of its mesh; the
# check `balance` then holds the momentum against the impulse of the forces.
# ---------------------------------------------------------------------------

file(GLOB SEISSOL_CASE_MODELS "${CMAKE_CURRENT_SOURCE_DIR}/cases/*.yaml")
# (the damaged solids that vary in space have a sine in a denominator; only cells
# that take it at their points use them, which the CI builds in its images, and
# the easi there has Lua)
list(FILTER SEISSOL_CASE_MODELS EXCLUDE REGEX "/material-damage-(beside|varying)[.]yaml$")
foreach (file ${SEISSOL_CASE_MODELS})
  file(STRINGS ${file} functions REGEX "^[^#]*!(FunctionMap|LuaMap)" LIMIT_COUNT 1)
  if (functions)
    message(FATAL_ERROR "${file} has functions (${functions}). The easi of most CI jobs cannot "
                        "read them, so that the cases with this file would fail there. Please use "
                        "e.g. an !AffineMap, a !PolynomialMap or a domain filter instead.")
  endif()
endforeach()

function(seissol_add_minitest)
  cmake_parse_arguments(MT
      "EXPECT_ZERO;NO_SNAPSHOT;SNAPSHOT_EVERYWHERE;LTS;GENERATE_MESH;RING"
      "NAME;MESH;PARAMETERS;MATERIAL;RANKS;THREADS;STEPS;TIMESTEP;THRESHOLDS;THRESHOLDS_BY;EXPECT_FAILURE;SNAPSHOT_KEY;RESTART;OUTPUT_POINTS;SPEEDUP;SOURCES"
      "REQUIRE;SET;ENV;FILES;CONFIG_MAP;ACTIVITY;AT_MOST;EXPECT_SUMMARY;EXPECT_LOG;EXPECT_QUANTITIES;RESTART_SET;LABELS"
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
    if (MT_MESH MATCHES "-bent$" AND "${SEISSOL_VERIFICATION_CONFIG};${MT_SET}" MATCHES "-o[78]-")
      set(MT_TIMESTEP 3.0517578125e-05)
      foreach (count MT_STEPS MT_RESTART)
        if (${count})
          math(EXPR ${count} "2 * ${${count}}")
        endif()
      endforeach()
    endif()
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
  if (MT_GENERATE_MESH)
    list(APPEND arguments --generate-mesh)
  endif()
  if (MT_SPEEDUP)
    list(APPEND arguments --lts-speedup ${MT_SPEEDUP})
  endif()
  if (MT_RING)
    list(APPEND arguments --ring)
  endif()
  if (MT_OUTPUT_POINTS)
    list(APPEND arguments --output-points ${MT_OUTPUT_POINTS})
  endif()
  if (MT_SOURCES)
    list(APPEND arguments --sources ${MT_SOURCES})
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
  foreach (entry ${MT_CONFIG_MAP})
    list(APPEND arguments --config-map ${entry})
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
  foreach (entry ${MT_AT_MOST})
    list(APPEND arguments --at-most ${entry})
  endforeach()
  foreach (entry ${MT_EXPECT_SUMMARY})
    list(APPEND arguments --expect-summary ${entry})
  endforeach()
  foreach (entry ${MT_EXPECT_LOG})
    list(APPEND arguments "--expect-log=${entry}")
  endforeach()
  foreach (entry ${MT_EXPECT_QUANTITIES})
    list(APPEND arguments --expect-quantities ${entry})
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

  # on a mesh of curved cells, those of any configuration form their operator at their points, and
  # some of the configurations of a patchwork do
  set(timeout ${SEISSOL_CASE_TIMEOUT})
  if (MT_MESH MATCHES "^(ring|patchwork)|-(bent|sphere)$"
      AND timeout EQUAL SEISSOL_MINITEST_TIMEOUT)
    math(EXPR timeout "4 * ${SEISSOL_MINITEST_TIMEOUT}")
  endif()

  math(EXPR slots "${MT_RANKS} * ${MT_THREADS}")
  set_tests_properties(verification.${MT_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      # the runner reports a configuration this build lacks as skipped, so that
      # it is neither a failure nor silently absent
      SKIP_RETURN_CODE 77
      FIXTURES_SETUP case.${SEISSOL_VERIFICATION_CONFIG}.${MT_NAME}
      FIXTURES_REQUIRED "minimesh.${MT_MESH};verification"
      PROCESSORS ${slots}
      TIMEOUT ${timeout}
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
#                        [COLUMNS quantity ...]
#                        [SCALE value|column|vector] [RESTARTED tolerance]
#                        [DECAY rate] [ENERGIES tolerance] [UNTIL time] [LABELS label ...])
#
# Holds two runs against each other. A tolerance of zero demands identical
# output; SINGLE_TOLERANCE, if given, is the one of a build in single
# precision. With SIMULATIONS, only the simulations given as pairs are compared:
# r:c holds the simulation c of the candidate against the simulation r of the
# reference, counted from zero, so that runs of different numbers of
# simulations can be compared. RECEIVERS restricts the comparison to the
# volume or the on-fault receivers. The columns NEGATE names are compared with
# the opposite sign of the candidate, for a candidate that states them in a
# frame of the other orientation. COLUMNS compares the quantities it names
# alone, for runs in materials that have no others in common. SCALE column
# relates a difference to the
# largest value of its column rather than to the two values, for runs that
# differ by rounding, which a value that passes through zero would magnify, and
# SCALE vector to the largest value of all components of the vector or tensor
# the column belongs to, whose rounding even its smallest component takes.
# DECAY is for a candidate that a sponge damps everywhere at this rate: it is
# held against the reference times exp(-rate t).
# ENERGIES compares the energy output as well, each quantity to this
# tolerance relative to its largest value (0 where the waves of the two runs are
# the same bit by bit); those of a candidate in the medium
# and in its sponge add up to those of a reference without one. The runner propagates a skip: if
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
      "NAME;REFERENCE;CANDIDATE;TOLERANCE;SINGLE_TOLERANCE;PREFIX;RECEIVERS;SCALE;DECAY;ENERGIES;UNTIL;RESTARTED"
      "SIMULATIONS;NEGATE;COLUMNS;LABELS"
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
  foreach (column ${CMP_COLUMNS})
    list(APPEND simulations --column ${column})
  endforeach()
  if (DEFINED CMP_DECAY)
    list(APPEND simulations --decay ${CMP_DECAY})
  endif()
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
# seissol_add_output_check(NAME <name> CONFIGS <configuration> ... MESHES <name>
#                          PRESET <preset> MATERIAL <file> STATE <file> ...)
#
# A wave whose outputs of the wave field and of the free surface are held
# against volume receivers at points of both, with every field they know: the
# unknowns, their time integrals, the rotation, the integrated strain rate and
# the displacements. Each of the two is written twice, as nodal values of the
# degree 8, projected onto the output points in L2, which is exact for an order
# of convergence up to 9, and as values per cell, evaluated at the centers of
# four subcells. The receivers sample every time step eight times, from which
# run_case.py outputs integrates exactly what the outputs integrate, for time
# steps that are the same everywhere. With LTS, the time integrals only agree
# to the first order in the time step of a cell, in which the outputs add them
# up. The case then runs longer, sampled once per TIMESTEP, with time steps a
# quarter of what they would be, and the tolerances have to leave room for the
# rest.
#
# With CONFIGS, the case is a run in all of these configurations at once, on a
# mesh of a patchwork (see seissol_add_patchwork): every cell writes what its
# material has, in its order and its precision. On a mesh of curved cells, the
# outputs of values per cell are left out, as they do not tell where the values
# are (see output_points in run_case.py).
# ---------------------------------------------------------------------------

function(seissol_add_output_check)
  cmake_parse_arguments(OC "LTS"
      "NAME;MESH;MESHES;PRESET;MATERIAL;STATE;RANKS;THREADS;RESTART;TOLERANCE;SINGLE_TOLERANCE"
      "CONFIGS;REQUIRE;SET;ENV;EXPECT_LOG;LABELS" ${ARGN})
  set(options "")
  foreach (option RANKS THREADS RESTART MATERIAL ENV EXPECT_LOG)
    if (OC_${option})
      list(APPEND options ${option} ${OC_${option}})
    endif()
  endforeach()
  set(step ${SEISSOL_MINITEST_TIMESTEP})
  if (OC_LTS)
    list(APPEND options LTS)
    list(APPEND OC_SET "Discretization.CFL=0.125")
    set(steps 128)
    set(interval 3.90625e-03)
    set(sampling 6.103515625e-05)
  elseif (OC_CONFIGS)
    # the step of SEISSOL_PATCHWORK_STEP
    set(step 1.52587890625e-05)
    set(steps 24)
    set(interval 1.220703125e-04)
    set(sampling 1.9073486328125e-06)
  elseif (OC_MESH MATCHES "-bent$")
    # the step that the orders 7 and 8 take there (see seissol_add_minitest)
    set(step 3.0517578125e-05)
    set(steps 48)
    set(interval 4.8828125e-04)
    set(sampling 3.814697265625e-06)
  else()
    set(steps 24)
    set(interval 4.8828125e-04)
    set(sampling 7.62939453125e-06)
  endif()
  if ("${OC_MESH}${OC_PRESET}" MATCHES "-bent$")
    list(APPEND OC_SET "Output.WaveFieldOutput=0" "Output.SurfaceOutput=0")
  endif()
  # as many as the material with the most quantities has
  set(all "'1 1 1 1 1 1 1 1 1 1 1 1 1'")
  set(degree 8)
  if (OC_CONFIGS)
    set(mesh ${OC_PRESET})
    set(case seissol_add_patchwork)
    list(APPEND options CONFIGS ${OC_CONFIGS} MESHES ${OC_MESHES} PRESET ${OC_PRESET}
                        STATE ${OC_STATE})
    list(APPEND OC_SET "Output.RFileName='receiver.dat'")
    if (NOT OC_CONFIGS MATCHES "-o[78]-")
      # enough for the orders up to 6, in a third of the size
      set(degree 5)
    endif()
  else()
    set(mesh ${OC_MESH})
    set(case seissol_add_minitest)
    list(APPEND options MESH ${OC_MESH} PARAMETERS wave.par ACTIVITY "v1:1e-12" NO_SNAPSHOT)
    list(APPEND OC_SET "IniCondition.kVec=0.04 0.05 -0.03")
  endif()
  cmake_language(CALL ${case}
      NAME ${OC_NAME}
      TIMESTEP ${step}
      STEPS ${steps}
      OUTPUT_POINTS ${degree}
      REQUIRE ${OC_REQUIRE}
      SET "Output.pickdt=${sampling}"
          "Output.ReceiverComputeRotation=1"
          "Output.ReceiverComputeStrainRate=1"
          "Output.WaveFieldOutput=1"
          "Output.iOutputMask=${all}"
          "Output.IntegrationMask=${all}"
          "Output.WaveFieldComputeRotation=1"
          "Output.WaveFieldComputeStrain=1"
          "Output.TimeInterval=${interval}"
          "Output.Refinement=1"
          "Output.SurfaceOutput=1"
          "Output.SurfaceOutputMask=${all}"
          "Output.SurfaceOutputInterval=${interval}"
          "Output.SurfaceOutputRefinement=1"
          "Output.SurfaceProjection='pointwise'"
          "OutputVolume1.Mask=${all}"
          "OutputVolume1.IntegrationMask=${all}"
          "OutputVolume1.ComputeRotation=1"
          "OutputVolume1.ComputeStrain=1"
          "OutputVolume1.Interval=${interval}"
          "OutputVolume1.VtkOrder=${degree}"
          "OutputVolume1.Projection='l2'"
          "OutputSurface1.Mask=${all}"
          "OutputSurface1.Interval=${interval}"
          "OutputSurface1.VtkOrder=${degree}"
          ${OC_SET}
      LABELS "output;${OC_LABELS}"
      ${options})
  add_test(NAME verification.outputs.${OC_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py outputs
                   --name ${OC_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${OC_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${OC_NAME}
                   --timestep ${step}
                   --tolerance-double ${OC_TOLERANCE}
                   --tolerance-single ${OC_SINGLE_TOLERANCE}
                   --result ${SEISSOL_VERIFICATION_DIR}/results/outputs-${OC_NAME}.json)
  set_tests_properties(verification.outputs.${OC_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${OC_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;output;${OC_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"outputs-${OC_NAME}\", \"mesh\": \"${mesh}\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_case_check(NAME <case> MESH <mesh> KIND <kind> CHECK <command>
#                        [ARGS <argument>...] LABELS <label>...)
#
# verification.<kind>.<case>: a command of run_case.py that holds the output of a case against what
# is known of it, such as its exact solution (kind exact), skipped where the case is.
# ---------------------------------------------------------------------------
function(seissol_add_case_check)
  cmake_parse_arguments(CC "" "NAME;MESH;KIND;CHECK" "ARGS;LABELS" ${ARGN})
  set(test verification.${CC_KIND}.${CC_NAME}${SEISSOL_VERIFICATION_SUFFIX})
  add_test(NAME ${test}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py ${CC_CHECK}
                   --name ${CC_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${CC_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${CC_NAME}
                   ${CC_ARGS}
                   --result ${SEISSOL_VERIFICATION_DIR}/results/${CC_KIND}-${CC_NAME}.json)
  set_tests_properties(${test} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${CC_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;${CC_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"${CC_KIND}-${CC_NAME}\", \"mesh\": \"${CC_MESH}\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_matched_waves(NEAR <configuration> FAR <configuration> MEDIA <media>
#                           [VARIANT nodal|curved] [FAULT])
#
# Two waves along x that cross the plane between cells of the configuration NEAR and those of FAR,
# in the media of cases/material-matched-<media>.yaml. These match, so that the waves cross the
# plane as if it was none, and they are polynomials that each of the configurations holds (see
# cases/inicondition-matched.yaml): a run follows the exact solution up to the rounding, to which
# run_case.py two-waves holds its receivers. matched-gts-<near>-<far> takes global time stepping,
# matched-lts-<near>-<far> a local one that has a cluster on each side of the plane (see mat324-lts
# in minimesh.py): there, the faster cells evaluate the predictor of a neighbor over their part of
# its step, in the time basis of its configuration, before they convert it, and the slower ones read
# what the faster ones have added up over several steps. With VARIANT, both halves compute in their
# companions of that name, <configuration>-nodal or <configuration>-curved, which hold the waves as
# well: the media are uniform and the cells are straight (matched-<stepping>-<variant>-...).
#
# With FAULT (matched-fault-...), the plane is a fault, which the waves cross as if it was none
# either, for it has no friction law (see cases/fault-welded.yaml); and the two media, solids, carry
# shear waves as well (see cases/inicondition-matched-shear.yaml), whose tractions lie in the plane.
# The cells on both sides of a fault step together, so that with local time stepping, the clusters
# meet one layer of cells beyond the fault.
# ---------------------------------------------------------------------------
function(seissol_add_matched_waves)
  cmake_parse_arguments(MW "FAULT" "NEAR;FAR;MEDIA;VARIANT" "" ${ARGN})
  if ("${MW_NEAR}-:${MW_FAR}-" MATCHES "-o[23]-")
    # the waves are cubic, so that a method below order 4 does not hold them
    return()
  endif()
  set(companions "")
  set(far ${MW_FAR})
  set(variant "")
  if (MW_VARIANT)
    set(far ${MW_FAR}-${MW_VARIANT})
    set(variant ${MW_VARIANT}-)
    set(companions REQUIRE configurations=${MW_NEAR}-${MW_VARIANT} configurations=${far}
                   SET "equations.Configuration='${MW_NEAR}-${MW_VARIANT}'")
  endif()
  set(tolerance 1e-10)
  if ("${MW_NEAR}:${MW_FAR}" MATCHES "f32")
    set(tolerance 1e-5)
  endif()
  set(matched matched)
  set(mesh mat324-lts)
  set(state inicondition-matched.yaml)
  set(shear "")
  set(fault "")
  set(labels "exact;interaction")
  if (MW_FAULT)
    set(matched matched-fault)
    set(mesh fault324-lts)
    set(state inicondition-matched-shear.yaml)
    set(shear --shear-speed 2000 --shear-impedance 5e6)
    set(fault SET "DynamicRupture.FL=0" "DynamicRupture.ModelFileName='fault-welded.yaml'"
              FILES fault-welded.yaml)
    list(APPEND labels dr)
  endif()
  foreach (stepping gts lts)
    set(name ${matched}-${stepping}-${variant}${MW_NEAR}-${MW_FAR})
    set(options "")
    set(synchronization "")
    if (stepping STREQUAL "lts")
      set(options LTS)
      # Halfway, all cells synchronize (three of the six steps below): the last step before that is
      # cut off, and what a cell takes from a neighbor in it shows at the receivers afterwards. The
      # CFL number is the one of wave.par in orders 7 and 8 as well, for which run_case.py lowers
      # it: nothing grows in so few steps, while in more of them, what happens at the outer ends of
      # the mesh reaches the receivers.
      set(synchronization "Output.ReceiverOutputInterval=9.1552734375e-05" "Discretization.CFL=0.5")
    endif()
    seissol_add_minitest(
        NAME ${name}
        MESH ${mesh}
        PARAMETERS wave.par
        MATERIAL material-matched-${MW_MEDIA}.yaml
        FILES ${state}
        TIMESTEP 3.0517578125e-05
        STEPS 6
        ${options}
        ${companions}
        ${fault}
        REQUIRE configuration=${MW_NEAR} configurations=${MW_FAR}
        # the relaxation frequencies are read where a configuration of the run is anelastic
        SET "equations.ConfigMap='2:${far}'" "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
            "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
            "IniCondition.filename='${state}'"
            ${synchronization}
        NO_SNAPSHOT
        ACTIVITY "v1:1e-12"
        LABELS "${labels};${stepping}")
    seissol_add_case_check(
        NAME ${name}
        MESH ${mesh}
        KIND exact
        CHECK two-waves
        ARGS --speed 4000 --impedance 1e7 ${shear} --tolerance ${tolerance}
        LABELS ${labels} ${stepping})
  endforeach()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_steady(NAME <name> MEDIA <media> [FAR <configuration>] [FAULT|DIRICHLET]
#                    [REQUIRE key=value ...])
#
# Two steady states of curved cells, of the two media of cases/material-interaction-<media>.yaml,
# which meet along a curved surface: moving-<name>, a body under a pressure that moves along a
# straight line (on periodic216-halves-bent), and turning-<name>, one without any stress that turns
# (on mat48-bent, whose outer surfaces are free and curved as well). Nothing changes in either of
# them, whatever the media are. A curved cell holds both states as they are, the velocity of the
# second one from order 3 on, since it is linear in space and thus a polynomial of the coordinates
# of the reference cell. So the receivers may change by rounding only, to which run_case.py steady
# holds them; a wrong normal or scale of a face, or a point of a face that is another one in the cell
# beyond it, changes them by about the size of the state itself. The far half computes in FAR where
# that is given. The configurations are the bases, whose cells find that they are curved and take
# the companion that holds such cells (<configuration>-curved), or this one itself. With FAULT
# (moving-fault-<name> and turning-fault-<name>), the surface between the media is a fault without a
# friction law, curved as well (on periodic216-fault-bent and matfault48-bent). With DIRICHLET
# (moving-dirichlet-<name>), the moving body ends at outer surfaces that are curved as well and
# move along with it, as a condition of Dirichlet type demands there (on mat48-dirichlet-bent).
#
# A damaged cell takes the rate of its strain in the weak form, so a rotation leaves its strain only
# where the points of a face integrate the test functions with the velocity and the normal exactly:
# the degree O + 3 on faces of the second order, of 2 (O - 1), hence from order 5 on. Below, the
# strain changes by 3.3e-4 (order 3) and 3.8e-6 (order 4) of the velocity over the wave speed.
# ---------------------------------------------------------------------------
function(seissol_add_steady)
  cmake_parse_arguments(ST "FAULT;DIRICHLET" "NAME;MEDIA;FAR" "REQUIRE" ${ARGN})
  set(configurations "${SEISSOL_VERIFICATION_CONFIG}:${ST_FAR}")
  set(far "")
  if (ST_FAR)
    set(far "equations.ConfigMap='2:${ST_FAR}'")
  endif()
  set(moving_mesh periodic216-halves-bent)
  set(turning_mesh mat48-bent)
  set(kind "")
  set(condition "")
  set(states moving turning)
  if ("${SEISSOL_VERIFICATION_CONFIG}:${ST_FAR}" MATCHES "-o2-")
    set(states moving)
  endif()
  set(labels "exact;curved")
  if (ST_FAULT)
    set(kind fault-)
    set(moving_mesh periodic216-fault-bent)
    set(turning_mesh matfault48-bent)
    set(condition SET "DynamicRupture.FL=0" "DynamicRupture.ModelFileName='fault-welded.yaml'"
                  FILES fault-welded.yaml)
    list(APPEND labels dr)
  elseif (ST_DIRICHLET)
    set(kind dirichlet-)
    set(states moving)
    set(moving_mesh mat48-dirichlet-bent)
    set(condition SET "equations.BoundaryFileName='boundary-moving.yaml'"
                  FILES boundary-moving.yaml)
  endif()
  foreach (state ${states})
    set(name ${state}-${kind}${ST_NAME})
    set(tolerance 1e-10)
    if (configurations MATCHES "f32")
      set(tolerance 1e-4)
    endif()
    if (state STREQUAL "turning")
      if (configurations MATCHES "damage-o3")
        set(tolerance 1e-3)
      elseif (configurations MATCHES "damage-o4" AND NOT configurations MATCHES "f32")
        set(tolerance 1e-5)
      endif()
    endif()
    set(mesh ${${state}_mesh})
    seissol_add_minitest(
        NAME ${name}
        MESH ${mesh}
        PARAMETERS wave.par
        MATERIAL material-interaction-${ST_MEDIA}.yaml
        FILES inicondition-${state}.yaml
        STEPS 20
        ${condition}
        REQUIRE ${ST_REQUIRE}
        # the relaxation frequencies are read where a configuration of the run is anelastic
        SET ${far} "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
            "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
            "IniCondition.filename='inicondition-${state}.yaml'"
        NO_SNAPSHOT
        ACTIVITY "v1:1e-2"
        LABELS "${labels}")
    seissol_add_case_check(
        NAME ${name}
        MESH ${mesh}
        KIND exact
        CHECK steady
        ARGS --speed 4000 --impedance 1e7 --tolerance ${tolerance}
        LABELS ${labels})
  endforeach()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_oscillation_check(<body> <name> <mesh> <labels>)
#
# Holds the case <name> on the mesh <mesh>, the oscillation of an ocean on a sphere (the body ocean,
# see ocean.py) or of a ring of two media (ring, see ring.py), against its exact solution, to the
# table cases/thresholds-<body>.json (run_case.py ocean and ring).
# ---------------------------------------------------------------------------
function(seissol_add_oscillation_check body name mesh labels)
  seissol_add_case_check(
      NAME ${name}
      MESH ${mesh}
      KIND exact
      CHECK ${body}
      ARGS --capabilities ${SEISSOL_VERIFICATION_DIR}/capabilities.json
           --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-${body}.json
      LABELS ${labels})
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_ring(NAME <name> MEDIA <media> [FAR <configuration>] [FAULT] [REQUIRE key=value ...])
#
# The free oscillation of a ring of the two media of cases/material-ring-<media>.yaml, which meet
# along a cylinder (ring432): ring-<name>, held against its exact solution (see ring.py). Its waves
# cross the curved face between the media all the time. The outer half computes in FAR where that is
# given. The configurations are the bases, whose cells find that they are curved and take the
# companion that holds such cells, or this one itself. With FAULT (ring-fault-<name>), the face is a
# fault without a friction law, curved as well, which is no fault at all.
# ---------------------------------------------------------------------------
function(seissol_add_ring)
  cmake_parse_arguments(RG "FAULT" "NAME;MEDIA;FAR" "REQUIRE" ${ARGN})
  set(far "")
  if (RG_FAR)
    set(far "equations.ConfigMap='2:${RG_FAR}'")
  endif()
  set(name ring-${RG_NAME})
  set(mesh ring432)
  set(labels "exact;curved;interaction")
  set(fault "")
  if (RG_FAULT)
    set(name ring-fault-${RG_NAME})
    set(mesh ring432-fault)
    list(APPEND labels dr)
    # the reference point on the axis lies on the inner side of every face of the fault
    set(fault SET "DynamicRupture.FL=0" "DynamicRupture.ModelFileName='fault-welded.yaml'"
                  "DynamicRupture.XRef=0.0" "DynamicRupture.YRef=0.0" "DynamicRupture.ZRef=0.0"
              FILES fault-welded.yaml)
  endif()
  seissol_add_minitest(
      NAME ${name}
      MESH ${mesh}
      PARAMETERS wave.par
      MATERIAL material-ring-${RG_MEDIA}.yaml
      RING
      # about a sixth of a period; the smallest cells need half the usual step
      STEPS 256
      TIMESTEP 3.0517578125e-05
      ${fault}
      REQUIRE ${RG_REQUIRE}
      # the relaxation frequencies are read where a configuration of the run is anelastic
      SET ${far} "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
          "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='inicondition-ring.yaml'"
          "Output.RFileName='receiver-ring.dat'"
      FILES receiver-ring.dat
      NO_SNAPSHOT
      ACTIVITY "v1:1e-2"
      LABELS "${labels}")
  seissol_add_oscillation_check(ring ${name} ${mesh} "${labels}")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_with_companions(NAME <name> [APPROXIMATE <variant>]
#                             <arguments of seissol_add_minitest>...)
#
# A case on straight cells, each of one material, and the same one in the companions of the
# configuration it runs in, <name>-nodal and <name>-curved, where the build has them. A companion
# computes there what its configuration does, but at the points of its cells and faces: compared
# with it, its receivers differ by rounding, against the largest value of the vector or tensor a
# quantity belongs to. The companion APPROXIMATE names takes something of the case at other points
# than the configuration: its result differs by the error of the scheme and is not held against that
# of the configuration.
# ---------------------------------------------------------------------------
function(seissol_add_with_companions)
  cmake_parse_arguments(WC "" "NAME;APPROXIMATE" "" ${ARGN})
  seissol_add_minitest(NAME ${WC_NAME} ${WC_UNPARSED_ARGUMENTS})
  if (SEISSOL_VERIFICATION_CONFIG MATCHES "-(nodal|curved)$")
    return()
  endif()
  set(tolerance 1e-9)
  if (SEISSOL_VERIFICATION_CONFIG MATCHES "-f32")
    set(tolerance 1e-4)
  endif()
  # The comparisons take the labels of the case as well: ctest runs what a test requires even where
  # a selection leaves it out, so that one without the label would bring back the cases that
  # ctest -LE convergence is to leave out.
  get_property(labels TEST verification.${WC_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTY LABELS)
  list(REMOVE_ITEM labels verification)
  foreach (variant nodal curved)
    set(companion ${SEISSOL_VERIFICATION_CONFIG}-${variant})
    seissol_add_minitest(
        NAME ${WC_NAME}-${variant}
        ${WC_UNPARSED_ARGUMENTS}
        NO_SNAPSHOT
        REQUIRE configurations=${companion}
        SET "equations.Configuration='${companion}'")
    if (NOT variant STREQUAL "${WC_APPROXIMATE}")
      seissol_add_comparison(
          NAME identity-${WC_NAME}-${variant}
          REFERENCE ${WC_NAME}
          CANDIDATE ${WC_NAME}-${variant}
          TOLERANCE ${tolerance}
          SCALE vector
          LABELS identity ${labels})
    endif()
  endforeach()
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_patchwork(NAME <name> CONFIGS <configuration>... MESHES <name> PRESET <preset>
#                       STATE <file> [ALL_IN <configuration>]
#                       <arguments of seissol_add_minitest>...)
#
# A run in all of CONFIGS at once, from the initial state STATE. Each of them has two groups of
# cells, of two media, and every cell of PRESET is in one of these groups on its own (--patches of
# minimesh.py). So any two of them may share a face, and the neighbors of a cell are of several, as
# the cells around an edge are; the cases of two configurations have one plane between two halves.
# The number of a group is ten times the place of its configuration in the list, counted from zero,
# plus the number of its medium in cases/material-patchwork*.yaml: 1 and 2 are the solids, 3 and 4
# the porous ones, 5 and 6 the fluids. With ALL_IN, every cell computes in that configuration, in
# the medium that it has anyway. MESHES names the meshes, which the cases with the same CONFIGS
# share.
# ---------------------------------------------------------------------------
function(seissol_add_patchwork)
  cmake_parse_arguments(PW "" "NAME;MESHES;PRESET;STATE;ALL_IN" "CONFIGS" ${ARGN})
  set(groups "")
  set(map "")
  set(place 0)
  foreach (config IN LISTS PW_CONFIGS)
    set(media 1 2)
    if (config MATCHES "^poroelastic")
      set(media 3 4)
    elseif (config MATCHES "acoustic")
      set(media 5 6)
    endif()
    list(TRANSFORM media PREPEND ${place})
    # a group of the first configuration has no digit in front of the one of its medium
    list(TRANSFORM media REPLACE "^0" "")
    list(APPEND groups ${media})
    string(JOIN "," media ${media})
    if (PW_ALL_IN)
      set(config ${PW_ALL_IN})
    endif()
    list(APPEND map "${media}:${config}")
    math(EXPR place "${place} + 1")
  endforeach()
  set(mesh patchwork-${SEISSOL_VERIFICATION_CONFIG}-${PW_MESHES}-${PW_PRESET})
  string(JOIN "," groups ${groups})
  get_property(meshes GLOBAL PROPERTY SEISSOL_MINIMESHES)
  if (NOT mesh IN_LIST meshes)
    seissol_add_minimesh(NAME ${mesh} PRESET ${PW_PRESET} ARGS --patches=${groups})
    set_property(GLOBAL PROPERTY SEISSOL_PATCHES_${mesh} "${groups}")
  endif()
  get_property(patches GLOBAL PROPERTY SEISSOL_PATCHES_${mesh})
  if (NOT patches STREQUAL groups)
    message(FATAL_ERROR
      "The mesh ${mesh} has the groups ${patches}, but ${PW_NAME} needs ${groups}: MESHES names "
      "the meshes of other CONFIGS already.")
  endif()
  seissol_add_minitest(
      NAME ${PW_NAME}
      MESH ${mesh}
      PARAMETERS wave.par
      FILES ${PW_STATE} receiver-patchwork.dat
      CONFIG_MAP ${map}
      # the relaxation frequencies are read where a configuration of the run is anelastic
      SET "equations.FreqCentral=60.0" "equations.FreqRatio=100.0"
          "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='${PW_STATE}'"
          "Output.RFileName='receiver-patchwork.dat'"
      NO_SNAPSHOT
      ACTIVITY "v1:1e-12"
      LABELS interaction patchwork
      ${PW_UNPARSED_ARGUMENTS})
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_rupture(NAME <name> FL <law> FAULT <file> [SET ...] [ENV ...] [MESH mesh]
#                     [RANKS n] [THREADS n] [EXPECT_FAILURE regex] [EXPECT_ZERO]
#                     [ACTIVITY column:threshold ...] [AT_MOST column:bound ...]
#                     [EXPECT_LOG regex ...] [EXPECT_SUMMARY path=value ...]
#                     [FILES name ...] [RESTART step [RESTART_SET ...]]
#                     [REQUIRE key=value ...])
#
# A case of a friction law on fault48 (see the friction laws in Cases.cmake),
# whose fault has to slip, unless EXPECT_ZERO, ACTIVITY or AT_MOST says otherwise.
# REQUIRE adds to the elastic build every such case requires.
# ---------------------------------------------------------------------------

function(seissol_add_rupture)
  cmake_parse_arguments(RUP
      "EXPECT_ZERO;NO_SNAPSHOT;SNAPSHOT_EVERYWHERE"
      "NAME;FL;FAULT;MESH;RANKS;THREADS;EXPECT_FAILURE;RESTART"
      "SET;ENV;FILES;ACTIVITY;AT_MOST;RESTART_SET;REQUIRE;EXPECT_LOG;EXPECT_SUMMARY;LABELS"
      ${ARGN})
  if (NOT RUP_MESH)
    set(RUP_MESH fault48)
  endif()
  set(options "")
  if (RUP_EXPECT_ZERO)
    list(APPEND options EXPECT_ZERO)
  elseif (RUP_ACTIVITY OR RUP_AT_MOST)
    foreach (option ACTIVITY AT_MOST)
      if (RUP_${option})
        list(APPEND options ${option} ${RUP_${option}})
      endif()
    endforeach()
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
# seissol_add_plastic_relaxation(NAME <name> [STEPS n] [MATERIAL file]
#                                [REQUIRE ...] [SET ...] [FILES ...] [LABELS ...])
#
# A uniform initial stress beyond the yield of its Drucker-Prager material
# (cases/plasticity-overstress.yaml) on periodic162, which has no boundary to
# send out a wave from, in any solid: the stress relaxes towards the yield
# uniformly, as run_case.py plastic computes it step by step, which holds the
# volume receivers, the plastic strain of the wave field output, as values per
# cell and as nodal values, and the plastic moment and the strain energy of the
# energy output, to rounding.
# ---------------------------------------------------------------------------

function(seissol_add_plastic_relaxation)
  cmake_parse_arguments(PR "" "NAME;STEPS;MATERIAL" "REQUIRE;SET;FILES;LABELS" ${ARGN})
  if (NOT PR_STEPS)
    set(PR_STEPS 64)
  endif()
  if (NOT PR_REQUIRE)
    set(PR_REQUIRE equations=elastic|anisotropic|viscoelastic|poroelastic)
  endif()
  set(options)
  if (PR_MATERIAL)
    list(APPEND options MATERIAL ${PR_MATERIAL})
  endif()
  seissol_add_minitest(
      NAME ${PR_NAME}
      MESH periodic162
      PARAMETERS wave.par
      STEPS ${PR_STEPS}
      REQUIRE ${PR_REQUIRE}
      ${options}
      SET "IniCondition.cICType='Zero'" "equations.Plasticity=1"
          "equations.PlasticityFileName='plasticity-overstress.yaml'"
          "Output.EnergyOutput=1" "Output.EnergyOutputInterval=1.220703125e-04"
          "Output.WaveFieldOutput=1" "Output.TimeInterval=2.44140625e-04"
          "Output.iPlasticityMask='1 1 1 1 1 1 1'"
          "OutputVolume1.Interval=2.44140625e-04" "OutputVolume1.VtkOrder=3"
          "OutputVolume1.Mask='0 0 0 0 0 0 0 0 0'"
          "OutputVolume1.PlasticityMask='1 1 1 1 1 1 1'" ${PR_SET}
      FILES plasticity-overstress.yaml ${PR_FILES}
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
# seissol_add_damage_wave(NAME <name> MATERIAL <file> [STEPS n] [TIMESTEP dt]
#                         [REFERENCE plane|column] [MESH name] [REQUIRE ...] [SET ...]
#                         [LABELS ...])
#
# A plane wave of small amplitude (cases/inicondition-damage-wave.yaml) through a
# damaged solid that a uniform strain pre-stresses (MATERIAL, see
# cases/material-damage-prestrain-*.yaml), on periodic324 (or MESH, a mesh of the
# same box): the stress- and
# damage-induced anisotropy of Niu et al. (2025, JGR 130, e2025JB031378, Section
# 3.3). run_case.py damagewave holds the volume receivers against the waves of
# the tangent of the stress at the pre-strain along x (see damagewave.py), to the
# thresholds of cases/thresholds-damagewave.json. With REFERENCE column, the solid
# may vary along x (cases/material-damage-varying.yaml), and the reference is a
# column of it along x (damagewave.VaryingColumn). REQUIRE adds to what the case
# requires of the configuration.
# ---------------------------------------------------------------------------

function(seissol_add_damage_wave)
  cmake_parse_arguments(DW "" "NAME;MATERIAL;STEPS;TIMESTEP;REFERENCE;MESH" "REQUIRE;SET;LABELS"
                        ${ARGN})
  if (NOT DW_MESH)
    set(DW_MESH periodic324)
  endif()
  # about a period of the slowest wave, of a speed of 1793 m/s over the 100 m of the mesh
  if (NOT DW_STEPS)
    set(DW_STEPS 1024)
  endif()
  if (NOT DW_REFERENCE)
    set(DW_REFERENCE plane)
  endif()
  set(timestep)
  if (DW_TIMESTEP)
    set(timestep TIMESTEP ${DW_TIMESTEP})
  endif()
  # four threads, as the step of a damaged cell is costly, the more so at order 6 and in the
  # companions, whose cells form their operator at the points of the step
  seissol_add_minitest(
      NAME ${DW_NAME}
      MESH ${DW_MESH}
      PARAMETERS wave.par
      MATERIAL ${DW_MATERIAL}
      STEPS ${DW_STEPS}
      THREADS 4
      ${timestep}
      REQUIRE equations=damage precision=double ${DW_REQUIRE}
      SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='inicondition-damage-wave.yaml'" ${DW_SET}
      FILES inicondition-damage-wave.yaml
      NO_SNAPSHOT
      LABELS "damage;exact;${DW_LABELS}")
  add_test(NAME verification.exact.${DW_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py damagewave
                   --name ${DW_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${DW_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${DW_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/${DW_MESH}.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-damagewave.json
                   --reference ${DW_REFERENCE}
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${DW_NAME}.json)
  set_tests_properties(verification.exact.${DW_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${DW_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;damage;exact;${DW_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${DW_NAME}\", \"mesh\": \"${DW_MESH}\", \"requires\": []},\n")
endfunction()

# ---------------------------------------------------------------------------
# seissol_add_damage_riemann(NAME <name> FLUX <flux> [STEPS n] [SET ...] [LABELS ...])
#
# The Riemann problems of cases/inicondition-damage-riemann.yaml along the
# periodic column column1296, through the damaged solid of
# cases/material-damage-prestrain-30.yaml, with the numerical flux FLUX
# (equations.numflux): their waves are shocks and rarefactions of the nonlinear
# flux. run_case.py damageriemann holds the volume receivers against a solution
# of finite volumes on a fine grid (see damageriemann.py), to the thresholds of
# cases/thresholds-damageriemann.json.
# ---------------------------------------------------------------------------

function(seissol_add_damage_riemann)
  cmake_parse_arguments(DR "" "NAME;FLUX;STEPS" "SET;LABELS" ${ARGN})
  # 0.039 s, before the fastest waves of the two jumps meet
  if (NOT DR_STEPS)
    set(DR_STEPS 640)
  endif()
  seissol_add_minitest(
      NAME ${DR_NAME}
      MESH column1296
      PARAMETERS wave.par
      MATERIAL material-damage-prestrain-30.yaml
      STEPS ${DR_STEPS}
      THREADS 4
      REQUIRE equations=damage precision=double
      SET "IniCondition.cICType='easi'" "IniCondition.hasTime=0"
          "IniCondition.filename='inicondition-damage-riemann.yaml'"
          "Output.RFileName='receiver-damage-riemann.dat'" "equations.numflux='${DR_FLUX}'"
          ${DR_SET}
      FILES inicondition-damage-riemann.yaml receiver-damage-riemann.dat
      NO_SNAPSHOT
      LABELS "damage;exact;${DR_LABELS}")
  add_test(NAME verification.exact.${DR_NAME}${SEISSOL_VERIFICATION_SUFFIX}
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_CURRENT_SOURCE_DIR}/run_case.py damageriemann
                   --name ${DR_NAME}
                   --case-result ${SEISSOL_VERIFICATION_DIR}/results/${DR_NAME}.json
                   --work ${SEISSOL_VERIFICATION_DIR}/work/${DR_NAME}
                   --mesh-manifest ${SEISSOL_MINIMESH_DIR}/column1296.json
                   --thresholds ${CMAKE_CURRENT_SOURCE_DIR}/cases/thresholds-damageriemann.json
                   --result ${SEISSOL_VERIFICATION_DIR}/results/exact-${DR_NAME}.json)
  set_tests_properties(verification.exact.${DR_NAME}${SEISSOL_VERIFICATION_SUFFIX} PROPERTIES
      SKIP_RETURN_CODE 77
      FIXTURES_REQUIRED "case.${SEISSOL_VERIFICATION_CONFIG}.${DR_NAME};verification"
      TIMEOUT ${SEISSOL_MINITEST_TIMEOUT}
      LABELS "verification;damage;exact;${DR_LABELS}")
  set_property(GLOBAL APPEND_STRING PROPERTY SEISSOL_DECLARED_CASES
      "    {\"name\": \"exact-${DR_NAME}\", \"mesh\": \"column1296\", \"requires\": []},\n")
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
#                     [TIMESTEP dt] [MATERIAL file] [REQUIRE capability ...] [LTS]
#                     [FILES file ...] [SET ...] [LABELS label ...])
#
# A friction law on a fault1d mesh, held against the exact solution of the
# ordinary differential equation that every point of a uniform fault solves
# there (see fault1d.py), on fault2d, against the one of a forced rupture
# front (see fault1d.Front), on fault2d-periodic, fault2d-surface and
# fault2d-cross, against the antiplane rupture of a spectral boundary integral
# method (see antiplane.py), which needs scipy, or on ring432-fault-upright, against the slip
# of a closed fault along a ring (see ringfault.py). The run is a case of its own, without a snapshot,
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
  cmake_parse_arguments(F1D "LTS" "NAME;FL;FAULT;MESH;STEPS;TIMESTEP;MATERIAL"
                        "SET;LABELS;REQUIRE;FILES" ${ARGN})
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
  if (F1D_TIMESTEP)
    list(APPEND F1D_OPTIONS TIMESTEP ${F1D_TIMESTEP})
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
  foreach (property VARIANTS MATERIALS SOLVERS MECHANISMS ORDERS PRECISIONS SIMULATIONS)
    list(GET SEISSOL_CONFIG_${property} ${index} SEISSOL_CAP_${property})
  endforeach()
  set(SEISSOL_CAP_DRQUADRULE ${DR_QUAD_RULE})
  # a run of order 7 or 8 takes several times as long as one of order 6, and so does one that forms
  # its operator at the points of a cell; the space-time predictor of a poroelastic cell does the
  # latter for all of its functions of time (see "Cost" in docs/weight-adjusted-cells.rst)
  set(SEISSOL_CASE_TIMEOUT ${SEISSOL_MINITEST_TIMEOUT})
  if (SEISSOL_CAP_ORDERS GREATER_EQUAL 6
      AND SEISSOL_VERIFICATION_CONFIG MATCHES "^poroelastic.*-(nodal|curved)$")
    math(EXPR SEISSOL_CASE_TIMEOUT "20 * ${SEISSOL_MINITEST_TIMEOUT}")
  elseif (SEISSOL_CAP_ORDERS GREATER_EQUAL 7
          OR SEISSOL_VERIFICATION_CONFIG MATCHES "-(nodal|curved)$")
    math(EXPR SEISSOL_CASE_TIMEOUT "4 * ${SEISSOL_MINITEST_TIMEOUT}")
  endif()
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
