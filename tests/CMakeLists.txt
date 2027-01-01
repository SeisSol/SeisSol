# SPDX-FileCopyrightText: 2025 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# ---------------------------------------------------------------------------
# Test data files
# ---------------------------------------------------------------------------

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/mesh.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/mesh-permuted.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-permuted.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/mesh-offgrid.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-offgrid.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/mesh-offgrid-permuted.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-offgrid-permuted.h5
    COPYONLY
)
foreach(highOrderMesh cube2-o2-permuted.h5 cube2-o3.h5 cube2-o2-straight.h5)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/Core/Geometry/${highOrderMesh}
        ${CMAKE_CURRENT_BINARY_DIR}/Testing/${highOrderMesh}
        COPYONLY
    )
endforeach()
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/material.yaml
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/material.yaml
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Core/TimeStepping/Clustering/material-graded.yaml
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/material-graded.yaml
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/WavePropagation/Output/receiver_correct.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/receiver_correct.dat
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Features/SourceTerm/fsrm_source1.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/fsrm_source1.dat
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Features/SourceTerm/fsrm_source2.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/fsrm_source2.dat
    COPYONLY
)

if (NETCDF)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/Features/SourceTerm/source_loh.nrf
        ${CMAKE_CURRENT_BINARY_DIR}/Testing/source_loh.nrf
        COPYONLY
    )
endif()

configure_file("Setup.h.in"
               "${CMAKE_CURRENT_BINARY_DIR}/Setup.h")


# =============================================================================
# Shared test infrastructure
# =============================================================================

# Interface library that carries the common compile/link settings for all test
# targets.  Every per-module binary links against this instead of duplicating
# the same target_link_libraries / target_include_directories calls.
add_library(seissol-test-base INTERFACE)
target_link_libraries(seissol-test-base INTERFACE seissol-lib seissol-external)
target_include_directories(seissol-test-base INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(seissol-test-base INTERFACE ${CMAKE_CURRENT_BINARY_DIR})
target_compile_definitions(seissol-test-base INTERFACE YATETO_TESTING_NO_FLOP_COUNTER)

# Each layer links on its own: an executable of all its objects and those of the layers below it
# (and those of the generated code), which may leave no symbol undefined, shows that none of them
# uses a layer above or beside it: the core no wave propagation, feature or composition; the wave
# propagation no feature or composition; a feature no other feature and no composition.
# scripts/ci/layering.py checks the includes.
get_property(SEISSOL_CORE_TARGETS GLOBAL PROPERTY SEISSOL_CORE_TARGETS)
add_executable(seissol-core-link LayerLink.cpp)
target_link_libraries(seissol-core-link PRIVATE
    ${SEISSOL_CORE_TARGETS} seissol-kernel-lib seissol-common-properties)
add_executable(seissol-wavepropagation-link LayerLink.cpp)
target_link_libraries(seissol-wavepropagation-link PRIVATE
    ${SEISSOL_CORE_TARGETS} seissol-wavepropagation seissol-kernel-lib seissol-common-properties)
foreach(feature dynamicrupture initialconditions plasticity sourceterm sponge timemirror)
  add_executable(seissol-${feature}-link LayerLink.cpp)
  target_link_libraries(seissol-${feature}-link PRIVATE
      ${SEISSOL_CORE_TARGETS} seissol-wavepropagation seissol-${feature} seissol-kernel-lib
      seissol-common-properties)
endforeach()

# =============================================================================
# Helper function: add a per-module test executable
# =============================================================================
#
# Usage:
#   seissol_add_test_module(<name> <source1> [<source2> ...])
#
# Creates an executable  seissol-test-<name>  from the given sources plus the
# shared TestMain.cpp.  The target is automatically registered with CTest via
# doctest_discover_tests().  Doctest test_suite labels are forwarded as CTest
# labels (ADD_LABELS) so that  ctest -L <suite>  works out of the box.
#

function(seissol_add_test_module NAME)
    set(TARGET_NAME "seissol-test-${NAME}")

    add_executable(${TARGET_NAME} ${ARGN} TestMain.cpp)
    target_link_libraries(${TARGET_NAME} PRIVATE seissol-test-base)

    separate_arguments(_CMD_LIST NATIVE_COMMAND ${TESTING_COMMAND})
    set_property(TARGET ${TARGET_NAME} PROPERTY CROSSCOMPILING_EMULATOR ${_CMD_LIST})

    if (NOT TESTING_BUILD_ONLY)
        doctest_discover_tests(${TARGET_NAME}
            ADD_LABELS 1
            TEST_PREFIX "${NAME}/"
        )
    endif()

    if (NOT NEW_BINARY_NAMING)
        set_target_properties(${TARGET_NAME} PROPERTIES OUTPUT_NAME "SeisSol_test_${NAME}_${EXE_NAME_PREFIX}")
    else()
        set_target_properties(${TARGET_NAME} PROPERTIES OUTPUT_NAME "testseissol-${NAME}${NAME_SUFFIX}")
    endif()
endfunction()


# =============================================================================
# Helper function: add a per-module MPI test executable
# =============================================================================
#
# Usage:
#   seissol_add_mpi_test_module(<n> <ranks> <source1> [<source2> ...] [LIBRARIES <target> ...])
#
# Like seissol_add_test_module, but both discovery and execution run under
# mpirun -n <ranks>; LIBRARIES replace seissol-test-base, which links all of SeisSol (the objects
# of an OBJECT library only go into a target that links it itself).  Only rank 0 lists the tests (see TestMain.cpp), so that
# each is registered once rather than once per rank, and a test takes a core
# per rank, so that CTest starts no more of them at a time than there are cores.
#
function(seissol_add_mpi_test_module NAME RANKS)
    cmake_parse_arguments(PARSE_ARGV 2 ARG "" "" "LIBRARIES")
    if (NOT ARG_LIBRARIES)
        set(ARG_LIBRARIES seissol-test-base)
    endif()
    set(TARGET_NAME "seissol-test-${NAME}")

    add_executable(${TARGET_NAME} ${ARG_UNPARSED_ARGUMENTS} TestMain.cpp)
    target_link_libraries(${TARGET_NAME} PRIVATE ${ARG_LIBRARIES})

    # use the MPI command; append the rank count
    separate_arguments(_CMD_LIST NATIVE_COMMAND ${TESTING_COMMAND_MPI})
    list(APPEND _CMD_LIST "-n")
    list(APPEND _CMD_LIST "${RANKS}")
    set_property(TARGET ${TARGET_NAME} PROPERTY CROSSCOMPILING_EMULATOR ${_CMD_LIST})

    if (NOT TESTING_BUILD_ONLY)
        doctest_discover_tests(${TARGET_NAME}
            ADD_LABELS 1
            TEST_PREFIX "${NAME}/"
            PROPERTIES PROCESSORS ${RANKS}
        )
    endif()

    if (NOT NEW_BINARY_NAMING)
        set_target_properties(${TARGET_NAME} PROPERTIES OUTPUT_NAME "SeisSol_test_${NAME}_${EXE_NAME_PREFIX}")
    else()
        set_target_properties(${TARGET_NAME} PROPERTIES OUTPUT_NAME "testseissol-${NAME}${NAME_SUFFIX}")
    endif()
endfunction()

# ---------------------------------------------------------------------------
# Per-layer test targets
# ---------------------------------------------------------------------------
#
# The tests mirror src/: a folder of the tests holds those of the folder of src/ of the same path,
# and its file Test<Folder>.cpp gathers them (scripts/ci/restructure_tests.py ordered them so).
# Each layer is one test executable.

seissol_add_test_module(core
    Core/Common/TestCommon.cpp
    Core/Data/TestData.cpp
    Core/Geometry/TestGeometry.cpp
    Core/IO/TestIO.cpp
    Core/Kernels/TestKernels.cpp
    Core/Memory/TestMemory.cpp
    Core/Modules/TestModules.cpp
    Core/Monitoring/TestMonitoring.cpp
    Core/Numerical/TestNumerical.cpp
    Core/Parallel/TestParallel.cpp
    Core/TimeStepping/TestTimeStepping.cpp
)
seissol_add_test_module(wavepropagation
    WavePropagation/Output/TestOutput.cpp
    # (in several files, as they take much memory and time to compile)
    WavePropagation/Physics/TestCoefficientStructure.cpp
    WavePropagation/Physics/TestCurvedCells.cpp
    WavePropagation/Physics/TestFaceCorrector.cpp
    WavePropagation/Physics/TestInterfaceFlux.cpp
    WavePropagation/Physics/TestMaterialOperators.cpp
    WavePropagation/Physics/TestPhysics.cpp
    WavePropagation/Physics/TestRiemannProblem.cpp
    WavePropagation/Setup/TestSetup.cpp
    WavePropagation/Solver/TestSolver.cpp
)
seissol_add_test_module(features
    Features/DynamicRupture/TestDynamicRupture.cpp
    Features/DynamicRupture/TestFrictionSolver.cpp
    Features/DynamicRupture/TestImpedance.cpp
    Features/InitialConditions/TestInitialConditions.cpp
    Features/Plasticity/TestPlasticity.cpp
    Features/SourceTerm/TestSourceTerm.cpp
    Features/Sponge/TestSponge.cpp
    Features/TimeMirror/TestTimeMirror.cpp
)
seissol_add_test_module(simulation
    Simulation/TestSimulation.cpp
)

# the thread of the outputs once more, with OpenMP binding its threads as it does in runs on GPUs
if (NOT TESTING_BUILD_ONLY)
    separate_arguments(_CMD_LIST NATIVE_COMMAND ${TESTING_COMMAND})
    add_test(NAME "core/OutputWorker with bound OpenMP threads"
        COMMAND ${_CMD_LIST} $<TARGET_FILE:seissol-test-core> "--test-case=*OutputWorker*"
    )
    set_tests_properties("core/OutputWorker with bound OpenMP threads" PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=2;OMP_PROC_BIND=close"
        LABELS "modules"
    )
endif()

# =============================================================================
# Multi-rank MPI test targets
# =============================================================================
#
# These tests are executed via  mpirun -n <N>  and exercise MPI collectives,
# parallel statistics, and cross-rank data redistribution; the files Test<Folder>MPI.cpp gather
# them.

seissol_add_mpi_test_module(core-mpi 4
    Core/Geometry/TestGeometryMPI.cpp
    Core/IO/TestIOMPI.cpp
    Core/Monitoring/TestMonitoringMPI.cpp
    Core/Numerical/TestNumericalMPI.cpp
    Core/Parallel/TestParallelMPI.cpp
    Core/TimeStepping/TestTimeSteppingMPI.cpp
    WavePropagation/Setup/TestSetupMPI.cpp
)

# SeisSol as an engine (see Engine/Engine.t.h): a simulation of the core and the wave propagation
# alone, which links nothing above them (as seissol-wavepropagation-link), on two ranks.
add_library(seissol-test-engine-base INTERFACE)
target_link_libraries(seissol-test-engine-base INTERFACE seissol-external)
target_include_directories(seissol-test-engine-base INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(seissol-test-engine-base INTERFACE ${CMAKE_CURRENT_BINARY_DIR})
target_compile_definitions(seissol-test-engine-base INTERFACE YATETO_TESTING_NO_FLOP_COUNTER)

seissol_add_mpi_test_module(engine 2
    Engine/TestEngine.cpp
    LIBRARIES ${SEISSOL_CORE_TARGETS} seissol-wavepropagation seissol-kernel-lib
        seissol-common-properties seissol-test-engine-base
)

# =============================================================================
# Handle TESTING_GENERATED kernel sources
# =============================================================================
#
# The generated kernel test code must be compiled into every target that
# contains tests exercising codegen kernels.  GPU builds additionally need a
# separate device library.

if (TESTING_GENERATED)
    set(_GENERATED_KERNEL_TARGETS seissol-test-wavepropagation)

    # A generated test compares a kernel of the library with a reference the test computes itself,
    # which needs little optimization to run fast; with -O1, the tests compile several times as
    # fast as with -O3.
    set_source_files_properties(${SEISSOL_CODEGEN_TESTS} PROPERTIES
        COMPILE_OPTIONS "$<$<NOT:$<CONFIG:Debug>>:-O1>")
    if (WARNINGS_AS_ERRORS)
        # what the generated code looks like is up to yateto
        set_property(SOURCE ${SEISSOL_CODEGEN_TESTS} APPEND PROPERTY COMPILE_OPTIONS -Wno-error)
    endif()

    foreach(_TGT IN LISTS _GENERATED_KERNEL_TARGETS)
        if (WITH_GPU)
            make_device_hostapi_lib(${_TGT}-device "${SEISSOL_CODEGEN_TESTS}")
            target_link_libraries(${_TGT}-device PRIVATE seissol-kernel-lib)
            target_link_libraries(${_TGT}-device PRIVATE seissol-external)
            target_include_directories(${_TGT}-device PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
            target_include_directories(${_TGT}-device PUBLIC ${CMAKE_CURRENT_BINARY_DIR})
            target_link_libraries(${_TGT} PRIVATE ${_TGT}-device)
            target_compile_definitions(${_TGT}-device PRIVATE YATETO_TESTING_NO_FLOP_COUNTER)

            if (NOT NEW_BINARY_NAMING)
                set_target_properties(${_TGT}-device PROPERTIES OUTPUT_NAME "SeisSol_testdevice_${EXE_NAME_PREFIX}")
            else()
                set_target_properties(${_TGT}-device PROPERTIES OUTPUT_NAME "testdeviceseissol${NAME_SUFFIX}")
            endif()
        else()
            target_sources(${_TGT} PRIVATE ${SEISSOL_CODEGEN_TESTS})
        endif()
    endforeach()
endif()

# Get all propreties that cmake supports
if(NOT CMAKE_PROPERTY_LIST)
    execute_process(COMMAND cmake --help-property-list OUTPUT_VARIABLE CMAKE_PROPERTY_LIST)

    # Convert command output into a CMake list
    string(REGEX REPLACE ";" "\\\\;" CMAKE_PROPERTY_LIST "${CMAKE_PROPERTY_LIST}")
    string(REGEX REPLACE "\n" ";" CMAKE_PROPERTY_LIST "${CMAKE_PROPERTY_LIST}")
    list(REMOVE_DUPLICATES CMAKE_PROPERTY_LIST)
endif()

if (TESTING_PYTHON)
    add_subdirectory(python/codegen)
endif()
