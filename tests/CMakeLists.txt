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
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/mesh.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/mesh-permuted.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-permuted.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/mesh-offgrid.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-offgrid.h5
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/mesh-offgrid-permuted.h5
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/mesh-offgrid-permuted.h5
    COPYONLY
)
foreach(highOrderMesh cube2-o2-permuted.h5 cube2-o3.h5 cube2-o2-straight.h5)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/Geometry/${highOrderMesh}
        ${CMAKE_CURRENT_BINARY_DIR}/Testing/${highOrderMesh}
        COPYONLY
    )
endforeach()
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/material.yaml
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/material.yaml
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Initializer/Clustering/material-graded.yaml
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/material-graded.yaml
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/ResultWriter/receiver_correct.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/receiver_correct.dat
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Reader/fsrm_source1.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/fsrm_source1.dat
    COPYONLY
)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/Reader/fsrm_source2.dat
    ${CMAKE_CURRENT_BINARY_DIR}/Testing/fsrm_source2.dat
    COPYONLY
)

if (NETCDF)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/Reader/source_loh.nrf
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
#   seissol_add_mpi_test_module(<n> <ranks> <source1> [<source2> ...])
#
# Like seissol_add_test_module, but both discovery and execution run under
# mpirun -n <ranks>.  Only rank 0 lists the tests (see TestMain.cpp), so that
# each is registered once rather than once per rank, and a test takes a core
# per rank, so that CTest starts no more of them at a time than there are cores.
#
function(seissol_add_mpi_test_module NAME RANKS)
    set(TARGET_NAME "seissol-test-${NAME}")

    add_executable(${TARGET_NAME} ${ARGN} TestMain.cpp)
    target_link_libraries(${TARGET_NAME} PRIVATE seissol-test-base)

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
# Per-module test targets
# ---------------------------------------------------------------------------

seissol_add_test_module(common          Common/TestCommon.cpp)
seissol_add_test_module(dynamicrupture  DynamicRupture/TestDynamicRupture.cpp)
seissol_add_test_module(equations       Equations/TestEquations.cpp)
seissol_add_test_module(expr            Expr/ExprTest.cpp)
# The references of the tests compute as the interpreter does (src/Expr/CMakeLists.txt).
set_source_files_properties(Expr/ExprTest.cpp PROPERTIES COMPILE_OPTIONS "${IEEE_MATH_OPTIONS}")
# The accuracy of the bounded operations against a reference of high precision (the specification
# of sderiv, "Conformance"), where MPFR is there; without it, those cases are left out.
find_path(MPFR_INCLUDE_DIR mpfr.h)
find_library(MPFR_LIBRARY mpfr)
find_library(GMP_LIBRARY gmp)
if (MPFR_INCLUDE_DIR AND MPFR_LIBRARY AND GMP_LIBRARY)
    target_include_directories(seissol-test-expr PRIVATE ${MPFR_INCLUDE_DIR})
    target_link_libraries(seissol-test-expr PRIVATE ${MPFR_LIBRARY} ${GMP_LIBRARY})
    target_compile_definitions(seissol-test-expr PRIVATE SEISSOL_TEST_MPFR)
else()
    message(STATUS "MPFR not found: the accuracy of the bounded operations of sderiv is not tested")
endif()
# The interpreter, built with -ffast-math, must find so in its self-test at its first use: a
# reference that is not IEEE 754 must not judge the compiled backends.
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    add_executable(seissol-test-expr-fastmath
        Expr/FastMath.cpp
        ${PROJECT_SOURCE_DIR}/src/Expr/Interp.cpp
        ${PROJECT_SOURCE_DIR}/src/Expr/Maths.cpp
        ${PROJECT_SOURCE_DIR}/src/Expr/SubnormalNumbers.cpp)
    target_link_libraries(seissol-test-expr-fastmath PRIVATE seissol-test-base)
    # (clang warns that an infinity and a NaN are undefined then)
    set_source_files_properties(${PROJECT_SOURCE_DIR}/src/Expr/Interp.cpp
        TARGET_DIRECTORY seissol-test-expr-fastmath
        PROPERTIES COMPILE_OPTIONS "-ffast-math;-Wno-nan-infinity-disabled;-Wno-error")
    if (NOT TESTING_BUILD_ONLY)
        add_test(NAME "expr/the self-test of the interpreter rejects a build with -ffast-math"
                 COMMAND seissol-test-expr-fastmath)
    endif()
endif()
seissol_add_test_module(geometry        Geometry/TestGeometry.cpp)
seissol_add_test_module(initializer     Initializer/TestInitializer.cpp)
seissol_add_test_module(io              IO/TestIO.cpp)
seissol_add_test_module(kernel          Kernel/TestKernel.cpp)
seissol_add_test_module(memory          Memory/TestMemory.cpp)
seissol_add_test_module(model           Model/TestModel.cpp)
seissol_add_test_module(modules         Modules/TestModule.cpp)
# (as src/Modules/Module.cpp, whose sums it computes)
set_source_files_properties(Modules/TestModule.cpp PROPERTIES COMPILE_OPTIONS "${IEEE_MATH_OPTIONS}")
seissol_add_test_module(monitoring      Monitoring/TestMonitoring.cpp)
seissol_add_test_module(numerical       Numerical/TestNumerical.cpp)
seissol_add_test_module(parallel        Parallel/TestParallel.cpp)
seissol_add_test_module(physics         Physics/TestPhysics.cpp)
seissol_add_test_module(resultwriter    ResultWriter/TestResultWriter.cpp)
seissol_add_test_module(solver          Solver/TestSolver.cpp)
seissol_add_test_module(sourceterm      SourceTerm/TestSourceTerm.cpp)

if (NETCDF)
    seissol_add_test_module(reader      Reader/ReaderTest.cpp Reader/LuaOracle.cpp)
    # Without contraction of floating-point expressions, as the interpolation it compares bit for
    # bit with a transcription of easi's (src/Reader/CMakeLists.txt): the same operations.
    set_source_files_properties(Reader/ReaderTest.cpp PROPERTIES COMPILE_OPTIONS
        "${IEEE_MATH_OPTIONS}")
endif()

# =============================================================================
# Multi-rank MPI test targets (WS2)
# =============================================================================
#
# These tests are executed via  mpirun -n <N>  and exercise MPI collectives,
# parallel statistics, and cross-rank data redistribution.

seissol_add_mpi_test_module(mpi 4
    Parallel/TestParallelMPI.cpp
)

seissol_add_mpi_test_module(iompi 4
    IO/TestIOMPI.cpp
)

seissol_add_mpi_test_module(geometrympi 4
    Geometry/TestGeometryMPI.cpp
)

# =============================================================================
# Handle TESTING_GENERATED kernel sources
# =============================================================================
#
# The generated kernel test code must be compiled into every target that
# contains tests exercising codegen kernels.  GPU builds additionally need a
# separate device library.

if (TESTING_GENERATED)
    set(_GENERATED_KERNEL_TARGETS seissol-test-kernel)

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
