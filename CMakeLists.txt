# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

cmake_minimum_required(VERSION 3.20)

project(SeisSol LANGUAGES C CXX)

# TODO: Move one dir up.
set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake"
                      "${PROJECT_SOURCE_DIR}/submodules/Device/cmake"
                      ${CMAKE_MODULE_PATH})

if (CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
  if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS "22.1.0")
    message(FATAL_ERROR "NVHPC version 22.1.0 or higher is required")
  endif()
  if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS "24.5.0")
    message(WARNING "NVHPC version 24.7.0 or higher is recommended")
  endif()
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
  set(GNU_REQUIRED_VERSION "10.0")
  if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS GNU_REQUIRED_VERSION)
    message(WARNING "GCC versions below ${GNU_REQUIRED_VERSION} are not supported.")
  endif()
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
  message(WARNING "The Intel Compiler Classic (ICC) is not supported; use the Intel oneAPI C++ Compiler (ICX) instead.")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "Cray|CrayClang")
  message(WARNING "The communication thread is not supported for the Cray compiler. Make sure to set `SEISSOL_COMMTHREAD=0` when running SeisSol in multi-node setups.")
endif()

# find Python early
find_package(Python3 REQUIRED COMPONENTS Interpreter)

# set hardware specific definition needed for seissol compilation
# 'process_users_input' returns the following:
#
#       switches: HDF5, NETCDF, GRAPH_PARTITIONING_LIBS, MPI, OPENMP, ASAGI, MEMKIND,
#                 PROXY_PYBINDING, ENABLE_PIC_COMPILATION, PREMULTIPLY_FLUX, SHARED
#
#       user input:   HOST_ARCH, DEVICE_ARCH, DEVICE_SUB_ARCH,
#                     ORDER, NUMBER_OF_MECHANISMS, EQUATIONS,
#                     PRECISION, DYNAMIC_RUPTURE_METHOD,
#                     NUMBER_OF_FUSED_SIMULATIONS,
#                     MEMORY_LAYOUT,
#                     LOG_LEVEL_MASTER,
#                     GEMM_TOOLS_LIST, EXTRA_CXX_FLAGS,
#                     DR_QUAD_RULE
#
#       derived input: WITH_GPU, DEVICE_VENDOR
#
include(cmake/confignames.cmake)
include(cmake/process_users_input.cmake)
include(cmake/configs.cmake)

if (TESTING AND COVERAGE AND CMAKE_COMPILER_IS_GNUCXX)
  message(STATUS "Enable coverage computation.")
  include(cmake/CodeCoverage.cmake)
  append_coverage_compiler_flags()
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
  message(STATUS "Set build type to Release as none was supplied.")
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
        "Release" "Debug" "RelWithDebInfo") # MinSizeRel is useless for us

# before any target is defined, so that every C and C++ translation unit of the build is instrumented
include(cmake/sanitizers.cmake)

# before any target is defined as well: the installed executables find the shared libraries that
# SeisSol installs (see install(TARGETS ... LIBRARY), next to bin), wherever the installation is;
# a build may give an RPATH of its own (as Spack does)
if (NOT DEFINED CMAKE_INSTALL_RPATH)
  set(SEISSOL_INSTALL_LIBDIR lib)
  if (DEFINED CMAKE_INSTALL_LIBDIR)
    set(SEISSOL_INSTALL_LIBDIR "${CMAKE_INSTALL_LIBDIR}")
  endif()
  if (IS_ABSOLUTE "${SEISSOL_INSTALL_LIBDIR}")
    set(CMAKE_INSTALL_RPATH "${SEISSOL_INSTALL_LIBDIR}")
  elseif (APPLE)
    set(CMAKE_INSTALL_RPATH "@loader_path/../${SEISSOL_INSTALL_LIBDIR}")
  else()
    set(CMAKE_INSTALL_RPATH "$ORIGIN/../${SEISSOL_INSTALL_LIBDIR}")
  endif()
endif()

if(PROXY_PYBINDING)
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
else()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
endif()

find_package(GemmTools REQUIRED)

# that the compiler targets what the host kernels need, before the code generation, which takes a
# while
include(cmake/cpu_arch_flags.cmake)
check_host_compiler()

add_subdirectory(codegen)

add_library(seissol-common-properties INTERFACE)

# The external libraries that only some libraries of SeisSol use directly: an interface library
# for each, which those link (PUBLIC, where their headers include it), and the others get from them
# along with their headers. scripts/ci/layering.py checks that no other library includes one of
# them. Their definitions (USE_ASAGI, USE_HDF, ...) stay with seissol-common-properties: they change
# what headers of SeisSol declare, which every library has to see alike.
foreach(dependency easi asagi netcdf hdf5 puml partitioning numa memkind yaml-cpp)
  add_library(seissol-dep-${dependency} INTERFACE)
endforeach()
# PUML reads the meshes with HDF5, and partitions them with the partitioning libraries
target_link_libraries(seissol-dep-puml INTERFACE seissol-dep-hdf5 seissol-dep-partitioning)

if (WITH_GPU)
  set(SEISSOL_DEVICE_INCLUDE ${DEVICE_INCLUDE_DIRS})

  if (DEVICE_BACKEND STREQUAL "cuda")
    include(cmake/cuda.cmake)
  endif()
  if (DEVICE_BACKEND STREQUAL "hip")
    include(cmake/hip.cmake)
  endif()
  if (DEVICE_BACKEND STREQUAL "hipsycl" OR DEVICE_BACKEND STREQUAL "acpp" OR DEVICE_BACKEND STREQUAL "oneapi")
    include(cmake/sycl.cmake)
  endif()
endif()

target_compile_options(seissol-common-properties INTERFACE ${EXTRA_CXX_FLAGS})
target_compile_options(seissol-common-properties INTERFACE -fPIC)

add_subdirectory(src)

# enforce code generation to run before any other target
add_dependencies(seissol-common-properties seissol-codegen)

target_link_libraries(seissol-lib PUBLIC seissol-common-properties)
target_link_libraries(seissol-kernel-lib PUBLIC seissol-common-properties)
target_link_libraries(seissol-lib PRIVATE seissol-kernel-lib)

if (WITH_GPU)
  add_dependencies(seissol-device-lib seissol-codegen)
endif()

if(GemmTools_INCLUDE_DIRS)
  target_include_directories(seissol-common-properties INTERFACE ${GemmTools_INCLUDE_DIRS})
endif()
if(GemmTools_LIBRARIES)
  target_link_libraries(seissol-common-properties INTERFACE ${GemmTools_LIBRARIES})
endif()
if(GemmTools_COMPILER_DEFINITIONS)
  target_compile_definitions(seissol-common-properties INTERFACE ${GemmTools_COMPILER_DEFINITIONS})
endif()

# Find appropriate compiler flags based on the target computer architecture
# and the target compiler
# 'get_arch_specific_flags' returns: CPU_ARCH_FLAGS (cmake/cpu_arch_flags.cmake, included above)
get_arch_flags(${HOST_ARCH} ${CMAKE_CXX_COMPILER_ID})

# set hardware/compiler specific definitions and flags
target_compile_options(seissol-common-properties INTERFACE ${CPU_ARCH_FLAGS})

target_compile_definitions(seissol-common-properties INTERFACE LOG_LEVEL=${LOG_LEVEL_MASTER})

# enable interproc. opts for small cores
#if cpu in ['knc', 'knl', 'skx']:
#    flags.extend(['-ip'])

# Libs
include(ExternalProject)

find_package(easi 1.0.0 REQUIRED)
target_link_libraries(seissol-dep-easi INTERFACE easi::easi)

if (OPENMP)
  find_package(OpenMP REQUIRED)
  target_link_libraries(seissol-common-properties INTERFACE OpenMP::OpenMP_CXX)
  target_compile_definitions(seissol-common-properties INTERFACE OMP OMPI_SKIP_MPICXX)

  # What the task graph on the host takes (see Core/Parallel/Runtime/HostRuntime.h): tasks with
  # dependencies on a list of runtime length (iterators), detached tasks, taskloop and masked. The
  # version that _OPENMP reports cannot tell: GCC reports 4.5 up to version 15, though it has them
  # from 12 on, and NVHPC reports 5.1 without them.
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES OpenMP::OpenMP_CXX)
  check_cxx_source_compiles([=[
#include <cstddef>
#include <omp.h>
struct Runtime {
  char own{0};
  char shared{0};
  void action(const char* const* neighbors, std::size_t count) {
#pragma omp task default(none) depend(iterator(std::size_t i = 0 : count), in : neighbors[i][0]) depend(inout : this->own, this->shared)
    {
    }
  }
};
int main() {
  Runtime runtime;
  const char* neighbors[1] = {&runtime.shared};
  int sum = 0;
#pragma omp parallel default(none) shared(runtime, neighbors, sum)
  {
#pragma omp masked
    {
      runtime.action(neighbors, 1);
      omp_event_handle_t event{};
#pragma omp task detach(event) depend(in : runtime.shared)
      {
      }
      omp_fulfill_event(event);
#pragma omp taskloop default(none) shared(sum) grainsize(1)
      for (int i = 0; i < 4; ++i) {
#pragma omp atomic
        sum += i;
      }
      const char* token = &runtime.own;
#pragma omp taskwait depend(in : token[0])
#pragma omp taskyield
#pragma omp taskwait
    }
  }
  return sum == 6 ? 0 : 1;
}
]=] SEISSOL_OPENMP_TASK_GRAPH)
  unset(CMAKE_REQUIRED_LIBRARIES)
  if (SEISSOL_OPENMP_TASK_GRAPH)
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_OPENMP_TASK_GRAPH)
  endif()
endif()

if (MPI)
  find_package(MPI REQUIRED)

  # The headers of MPI, also for the compilers that do not go through the host compiler (hipcc for
  # the device code, nvcc). With an MPI wrapper as the host compiler (e.g. CC of the Cray PE), MPI
  # works implicitly and FindMPI reports no include directories, as the wrapper adds them itself;
  # they are then among the include directories of the host compiler.
  set(SEISSOL_MPI_INCLUDE_DIRS ${MPI_CXX_INCLUDE_DIRS})
  if (NOT SEISSOL_MPI_INCLUDE_DIRS)
    find_path(SEISSOL_MPI_INCLUDE_DIR mpi.h PATHS ${CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES}
        NO_DEFAULT_PATH)
    if (SEISSOL_MPI_INCLUDE_DIR)
      set(SEISSOL_MPI_INCLUDE_DIRS ${SEISSOL_MPI_INCLUDE_DIR})
    endif()
  endif()
  target_include_directories(seissol-common-properties SYSTEM INTERFACE ${SEISSOL_MPI_INCLUDE_DIRS})
  target_link_libraries(seissol-common-properties INTERFACE MPI::MPI_C)

  target_compile_definitions(seissol-common-properties INTERFACE USE_MPI PARALLEL)

  # PUML counts its exchanges in MPI_Count where the MPI library has the calls of MPI 4 for it. It
  # tells them from MPI_VERSION, which some libraries that have them do not raise to 4 (Intel MPI
  # 2021); the CMakeLists.txt of PUML looks for those, but SeisSol takes the headers of PUML without
  # it, so it looks here
  include(${CMAKE_CURRENT_SOURCE_DIR}/submodules/PUML/cmake/PumlMpiLargeCount.cmake)
  puml_mpi_has_large_count(SEISSOL_MPI_HAS_LARGE_COUNT MPI::MPI_C)
  if (SEISSOL_MPI_HAS_LARGE_COUNT)
    target_compile_definitions(seissol-common-properties INTERFACE PUML_MPI_LARGE_COUNT)
  endif()
endif()

if (NUMA_AWARE_PINNING)
  target_compile_definitions(seissol-common-properties INTERFACE USE_NUMA_AWARE_PINNING)
  find_package(NUMA REQUIRED)

  target_link_libraries(seissol-dep-numa INTERFACE NUMA::NUMA)
endif()

if (ASAGI)
  find_package (asagi)
  if (NOT asagi_FOUND)
      find_package (PkgConfig REQUIRED)
      pkg_check_modules (ASAGI REQUIRED IMPORTED_TARGET asagi)
      add_library(asagi::asagi ALIAS PkgConfig::ASAGI)
  endif()

  target_link_libraries(seissol-dep-asagi INTERFACE asagi::asagi)
  target_compile_definitions(seissol-common-properties INTERFACE USE_ASAGI)
endif()

# A static library does not bring the libraries it needs along: CMake puts them after it on a link
# line where it knows that it needs them. ASAGI reads its grids with NetCDF; its CMake package says
# so, but pkg-config (which easi and the images of the CI use for ASAGI) only with --static, which
# CMake does not use. And the target of pkg-config lists the library of ASAGI as a file, of which
# CMake does not know what it needs: a static library of ASAGI becomes an imported library of its own
# there, which needs the other files of the target and NetCDF (easi links the same target).
if (TARGET PkgConfig::ASAGI)
  get_target_property(asagiFiles PkgConfig::ASAGI INTERFACE_LINK_LIBRARIES)
  set(asagiLibrary ${asagiFiles})
  list(FILTER asagiLibrary INCLUDE REGEX
    "/${CMAKE_STATIC_LIBRARY_PREFIX}asagi\\${CMAKE_STATIC_LIBRARY_SUFFIX}$")
  if (asagiLibrary)
    list(GET asagiLibrary 0 asagiLibrary)
    list(REMOVE_ITEM asagiFiles ${asagiLibrary})
    list(APPEND asagiFiles seissol-dep-netcdf)
    add_library(seissol-asagi-library STATIC IMPORTED)
    set_target_properties(seissol-asagi-library PROPERTIES
      IMPORTED_LOCATION "${asagiLibrary}"
      INTERFACE_LINK_LIBRARIES "${asagiFiles}")
    set_property(TARGET PkgConfig::ASAGI PROPERTY INTERFACE_LINK_LIBRARIES seissol-asagi-library)
  endif()
endif()

#set(HDF5_PREFER_PARALLEL True)
if (NETCDF)
  find_package(NetCDF REQUIRED)
  # NetCDF reads its files with HDF5, which a static library of it needs after it (see above): the
  # library of NetCDF becomes an imported library that needs HDF5 (NetCDF::NetCDF of FindNetCDF
  # lists it as a file of pkg-config). easi brings NetCDF along as such a file, too; this one comes
  # after ASAGI and the libraries of SeisSol that need NetCDF, with HDF5 after it, which covers both.
  add_library(seissol-netcdf-library UNKNOWN IMPORTED)
  set_target_properties(seissol-netcdf-library PROPERTIES
    IMPORTED_LOCATION "${NetCDF_LIBRARY}"
    INTERFACE_LINK_LIBRARIES seissol-dep-hdf5)
  target_include_directories(seissol-dep-netcdf INTERFACE ${NetCDF_INCLUDE_DIRS})
  target_link_libraries(seissol-dep-netcdf INTERFACE seissol-netcdf-library)
  target_compile_definitions(seissol-common-properties INTERFACE USE_NETCDF)
endif()

if (HDF5)
  if (MPI)
    set(HDF5_PREFER_PARALLEL True)
  endif()
  if (NETCDF)
    find_package(HDF5 REQUIRED COMPONENTS C HL)
    target_include_directories(seissol-dep-hdf5 INTERFACE ${HDF5_INCLUDE_DIRS})
    target_link_libraries(seissol-dep-hdf5 INTERFACE ${HDF5_C_HL_LIBRARIES} ${HDF5_C_LIBRARIES})
  else()
    find_package(HDF5 REQUIRED COMPONENTS C)
    target_include_directories(seissol-dep-hdf5 INTERFACE ${HDF5_INCLUDE_DIRS})
    target_link_libraries(seissol-dep-hdf5 INTERFACE ${HDF5_C_LIBRARIES})
  endif()
  target_compile_definitions(seissol-common-properties INTERFACE USE_HDF)

  # HDF5_PROVIDES_PARALLEL needed for Hdf5 2.0 upwards (cf. https://www.hdfgroup.org/2025/11/10/release-of-hdf5-2-0-0-newsletter-207/ )
  if (NOT (HDF5_IS_PARALLEL OR HDF5_ENABLE_PARALLEL OR HDF5_PROVIDES_PARALLEL))
    message(WARNING "The found parallel Hdf5 installation is not parallel (i.e. MPI-ready). Compile errors will occur.")
  endif()
endif()

# Parmetis
if ("parmetis" IN_LIST GRAPH_PARTITIONING_LIBS)
  find_package(METIS REQUIRED)
  if (NOT METIS_64_BIT_INTEGER)
      message(WARNING "Found METIS compiled with IDXTYPEWIDTH = 32. It is strongly recommend to compile METIS with IDXTYPEWIDTH = 64, because otherwise the partitioning of large meshes might fail.")
  endif()
  find_package(ParMETIS REQUIRED)
  target_link_libraries(seissol-dep-partitioning INTERFACE ParMETIS::ParMETIS)
  target_compile_definitions(seissol-common-properties INTERFACE USE_METIS USE_PARMETIS)
endif()
if ("parhip" IN_LIST GRAPH_PARTITIONING_LIBS)
  find_package(ParHIP REQUIRED)
  target_link_libraries(seissol-dep-partitioning INTERFACE ParHIP::ParHIP)
  target_compile_definitions(seissol-common-properties INTERFACE USE_PARHIP)
endif()
if ("ptscotch" IN_LIST GRAPH_PARTITIONING_LIBS)
  find_package(SCOTCH REQUIRED)
  target_link_libraries(seissol-dep-partitioning INTERFACE SCOTCH::ptscotch SCOTCH::ptscotcherr)
  target_compile_definitions(seissol-common-properties INTERFACE USE_PTSCOTCH)
endif()
if (NOT GRAPH_PARTITIONING_LIBS)
  message(WARNING "Compiling without graph partitioning library. It is highly recommended to use a graph partitioning library in multi-rank settings (e.g. on a cluster); otherwise the performance will be much worse than it could be.")
endif()

if (MEMKIND)
  find_package(Memkind REQUIRED)
  target_include_directories(seissol-dep-memkind INTERFACE ${MEMKIND_INCLUDE_DIR})
  target_link_libraries(seissol-dep-memkind INTERFACE ${MEMKIND_LIBRARIES})
  target_compile_definitions(seissol-common-properties INTERFACE USE_MEMKIND)
endif()

if (USE_DEVICE_EXPERIMENTAL_EXPLICIT_KERNELS)
  target_compile_definitions(seissol-common-properties INTERFACE DEVICE_EXPERIMENTAL_EXPLICIT_KERNELS)
endif()

if (DEVICE_COMBINE_LOCAL_FLUX)
  target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_DEVICE_COMBINE_LOCAL_FLUX)
endif()

# TensorForge reports the arithmetic it emits for a kernel, which the run then counts as the
# hardware FLOP of the device; the other device code generators report none (see
# src/Core/Monitoring/Metric.h)
if (WITH_GPU AND DEVICE_CODEGEN STREQUAL "tensorforge")
  target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_DEVICE_CODEGEN_REPORTS_FLOP)
endif()

find_package(Eigen3 REQUIRED)
target_link_libraries(seissol-common-properties INTERFACE Eigen3::Eigen)

# needed explicitly also to silence some clang-tidy differences
if (NOT WITH_GPU)
  # but: it still causes issues with some GPU builds until we refactor the DR parameter datastructures
  target_compile_definitions(seissol-common-properties INTERFACE EIGEN_INITIALIZE_MATRICES_BY_ZERO)
endif()

# the following check is needed because allowing 3.4 and 5.0.0 at the same
# time was not possible inline in the find_package
if ("${Eigen3_VERSION}" VERSION_LESS "3.4")
  message(FATAL_ERROR "Your installed Eigen version is too old. Needed: at least 3.4 .")
endif()

find_package(yaml-cpp REQUIRED)

include(cmake/check_easi.cmake)
check_easi()

if ("${yaml-cpp_VERSION}" VERSION_GREATER_EQUAL "0.8")
  target_link_libraries(seissol-dep-yaml-cpp INTERFACE yaml-cpp::yaml-cpp)
elseif ("${yaml-cpp_VERSION}" VERSION_GREATER_EQUAL "0.7")
  target_link_libraries(seissol-dep-yaml-cpp INTERFACE yaml-cpp)
else()
  # fallback code for old versions
  if (YAML_CPP_INCLUDE_DIR AND EXISTS "${YAML_CPP_INCLUDE_DIR}")
    target_include_directories(seissol-dep-yaml-cpp INTERFACE ${YAML_CPP_INCLUDE_DIR})
  endif()
  if (YAML_CPP_LIBRARIES)
    # use the YAML_CPP_LIBRARIES, if available (though it may just say `yaml-cpp`)
    target_link_libraries(seissol-dep-yaml-cpp INTERFACE ${YAML_CPP_LIBRARIES})
  else()
    # fallback
    target_link_libraries(seissol-dep-yaml-cpp INTERFACE yaml-cpp)
  endif()
endif()

# Note: eigen3 enables cuda support in its headers by default.
# The problem happens in `eigen3/Eigen/src/Core/util/Meta.h` while
# including `math_constants.h`. This header file is located in
# a different sub-folder in case of ROCm HIP. SeisSol does not
# use eigen in GPU kernels. Therefore, it is better to change
# the default behaviour (which assumes CUDA support) and
# set `EIGEN_NO_CUDA`
target_compile_definitions(seissol-common-properties INTERFACE EIGEN_NO_CUDA)

if (EIGEN3_INCLUDE_DIR)
  target_include_directories(seissol-common-properties INTERFACE ${EIGEN3_INCLUDE_DIR})
endif()

target_include_directories(seissol-common-properties INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_BINARY_DIR}/src/
    ${CMAKE_CURRENT_BINARY_DIR}/codegen/
)

# submodule includes

# Note: it is better to include `async` as
# system headers because they emit lots of warnings
# from clang. Most of them are issues with respect
# to overriden virtual methods

# for the same reason, do the same for all other submodules (for now)

# not explicitly listed: PUML, utils, fty
target_include_directories(seissol-common-properties SYSTEM INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/submodules
    ${CMAKE_CURRENT_SOURCE_DIR}/submodules/yateto/include
    ${CMAKE_CURRENT_SOURCE_DIR}/submodules/async
)

if (NOT NEW_BINARY_NAMING)
  # adjust prefix name of executables
  if ("${DEVICE_ARCH}" STREQUAL "none")
    set(EXE_NAME_PREFIX "${CMAKE_BUILD_TYPE}_${PRECISION_PREFIX}${HOST_ARCH}_${ORDER}_${EQUATIONS}")
  else()
    set(EXE_NAME_PREFIX "${CMAKE_BUILD_TYPE}_${PRECISION_PREFIX}${DEVICE_ARCH}_${DEVICE_BACKEND}_${ORDER}_${EQUATIONS}")
  endif()

  if(${NUMBER_OF_FUSED_SIMULATIONS} GREATER 1)
    set(EXE_NAME_PREFIX "${EXE_NAME_PREFIX}_f${NUMBER_OF_FUSED_SIMULATIONS}")
  endif()
  if(NOT ${CUSTOM_BINARY_SUFFIX} STREQUAL "")
    set(EXE_NAME_PREFIX "${EXE_NAME_PREFIX}_${CUSTOM_BINARY_SUFFIX}")
  endif()
else()
  # the suffix of the names of the executables and libraries, with its leading dash: the name of the
  # configuration (cmake/confignames.cmake) for a build of one
  if ("${CONFIGS}" STREQUAL "" AND "${EXTRA_CONFIGS}" STREQUAL "")
    list(GET SEISSOL_CONFIG_NAMES 0 _config_name)
    set(NAME_SUFFIX "-${_config_name}")
  else()
    # one executable for all configurations of the list; a run chooses its own
    set(NAME_SUFFIX "")
  endif()
  if(NOT ${CUSTOM_BINARY_SUFFIX} STREQUAL "")
    set(NAME_SUFFIX "${NAME_SUFFIX}-${CUSTOM_BINARY_SUFFIX}")
  endif()
endif()

if (SHARED)
  if (NOT NEW_BINARY_NAMING)
    set_target_properties(seissol-lib PROPERTIES OUTPUT_NAME "SeisSol_lib_${EXE_NAME_PREFIX}")
  else()
    set_target_properties(seissol-lib PROPERTIES OUTPUT_NAME "seissollib${NAME_SUFFIX}")
  endif()
  install(TARGETS seissol-lib LIBRARY)
endif()

if (WITH_GPU)
  if (DEVICE_BACKEND STREQUAL "cuda")
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_CUDA)
  endif()
  if (DEVICE_BACKEND STREQUAL "hip")
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_HIP)
  endif()
  if (DEVICE_BACKEND STREQUAL "hipsycl" OR DEVICE_BACKEND STREQUAL "acpp" OR DEVICE_BACKEND STREQUAL "oneapi")
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_SYCL)
  endif()

  # set SeisSol GPU definitions
  target_compile_definitions(seissol-common-properties INTERFACE ACL_DEVICE)

  set(DEVICE_SUBMODULES "${CMAKE_CURRENT_SOURCE_DIR}/submodules")

  # add device submodule
  add_subdirectory(submodules/Device)

  # for now, always enforce PIC here
  target_compile_options(device PRIVATE -fPIC)

  target_link_libraries(seissol-common-properties INTERFACE device)

  # add SeisSol GPU part
  target_link_libraries(seissol-common-properties INTERFACE seissol-device-lib)

  if (NOT NEW_BINARY_NAMING)
    set_target_properties(seissol-device-lib PROPERTIES OUTPUT_NAME "SeisSol_gpucodegen_${EXE_NAME_PREFIX}")
    set_target_properties(device PROPERTIES OUTPUT_NAME "device_${CMAKE_BUILD_TYPE}_${DEVICE_BACKEND}")
  else()
    set_target_properties(seissol-device-lib PROPERTIES OUTPUT_NAME "seissol-gpucode${NAME_SUFFIX}")
  endif()

  # set up GPU install targets
  install(TARGETS seissol-device-lib LIBRARY)
  install(TARGETS device LIBRARY)
endif()

# C++ compiler settings
# TODO: mostly remove or make optional? (except the EIGEN_DONT_VECTORIZE for NVHPC below)
if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
  target_compile_options(seissol-common-properties INTERFACE $<$<OR:$<COMPILE_LANGUAGE:CXX>,$<COMPILE_LANGUAGE:C>>:-pedantic -Wall -Wextra -Wno-unused-parameter -Wno-unknown-pragmas -Wno-maybe-uninitialized>)

  # using GCC
elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
  # using Intel C++
  # todo remove std?, is ffreestanding needed?
  target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:-pedantic>)

  # Activate interprocedual optimization.
  #set_property(TARGET seissol-lib PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
elseif (CMAKE_CXX_COMPILER_ID MATCHES "Clang|IntelLLVM")
  target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:-pedantic -Wall -Wextra -Wno-unused-parameter>)

elseif(CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
    # warning 186 - pointless comparison of unsigned integer with zero detected
    # warning 612 - overloaded virtual function is only partially overridden
    # warning 111 - statement is unreachable
    target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:--display_error_number --diag_suppress186 --diag_suppress612 --diag_suppress111>)
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS "22.3.1")
      target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:--diag_suppress1>)
    endif()

    # NOTE:
    # 1. --pending_instantiations=0 allows an infinite recursive template instantiation
    target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:-Wc,--pending_instantiations=0>)

    if ("${Eigen3_VERSION}" VERSION_LESS "5.0")
      # 2. EIGEN_DONT_VECTORIZE=1 ; Eigen3 3.4 does not have support for NVHPC vectorization
      target_compile_definitions(seissol-common-properties INTERFACE EIGEN_DONT_VECTORIZE=0)
    endif()
endif()

if (WARNINGS_AS_ERRORS)
  # the generated code and the device code take it back where their targets are defined
  # (codegen/CMakeLists.txt, src/sources.cmake and tests/CMakeLists.txt)
  target_compile_options(seissol-common-properties INTERFACE $<$<COMPILE_LANGUAGE:CXX>:-Werror>)
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|IntelLLVM")
    # a loop under "omp simd" that the vectorizer leaves as it is (-Wpass-failed) costs time, but
    # computes the same
    target_compile_options(seissol-common-properties INTERFACE
      $<$<COMPILE_LANGUAGE:CXX>:-Wno-error=pass-failed>)
  endif()
endif()

# put every executable and shared library in the root build directory at the end
# (for compatibility reasons; TODO: remove at some point)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if (LIKWID)
  find_package(likwid REQUIRED)
  target_compile_definitions(seissol-lib PUBLIC LIKWID_PERFMON)
  target_include_directories(seissol-lib PUBLIC ${LIKWID_INCLUDE_DIR})
  target_link_libraries(seissol-lib PUBLIC likwid::likwid)
endif()

add_subdirectory(external)

if (TESTING)
  enable_testing()
  include(cmake/doctest.cmake)
  include(cmake/SmokeTest.cmake)

  add_subdirectory(tests)
endif()

add_subdirectory(app)

# the verification cases drive the executable, so they are registered after it
# exists. They need enable_testing(), hence the TESTING guard.
option(VERIFICATION_TESTS "Register the mini-mesh verification cases" ON)
if (TESTING AND VERIFICATION_TESTS)
  add_subdirectory(tests/verification)
endif()

# Coverage (should run last; after all folders have been added)
if(TESTING AND COVERAGE AND CMAKE_COMPILER_IS_GNUCXX)
  # The verification cases of the label convergence run what the smoke cases run, for 256 steps
  # rather than 20; that adds no coverage, but minutes per case in this unoptimized build.
  setup_target_for_coverage_lcov(
          NAME seissol-coverage
          EXECUTABLE ctest -j -LE convergence
          EXCLUDE "/usr/*"
                  "submodules/*"
                  "tests/*"
                  "external/*"
                  "*/codegen/GeneratedCode/*"
                  "/opt/*"
          LCOV_ARGS --ignore-errors inconsistent
                    --ignore-errors unused
                    --ignore-errors mismatch
          GENHTML_ARGS --ignore-errors inconsistent
  )
endif()

if (WITH_GPU)
  # the variable that leaves each process the GPU of its local rank (SeisSol takes the first GPU it
  # sees): one of the runtime underneath, which the vendor decides, not the backend (e.g. there is
  # no ONEAPI_VISIBLE_DEVICES)
  if (DEVICE_VENDOR STREQUAL "intel")
    # Level Zero; with ZE_FLAT_DEVICE_HIERARCHY=FLAT, each stack of a GPU is a device of its own
    set(RUN_GPU_TIME_SELECTOR "ZE_AFFINITY_MASK")
  elseif (DEVICE_VENDOR STREQUAL "amd")
    # ROCR needed for proper chiplet selection in TPX/CPX mode
    set(RUN_GPU_TIME_SELECTOR "ROCR_VISIBLE_DEVICES")
  elseif (DEVICE_VENDOR STREQUAL "nvidia")
    set(RUN_GPU_TIME_SELECTOR "CUDA_VISIBLE_DEVICES")
  else()
    string(TOUPPER "${DEVICE_BACKEND}" BACKEND_UPPER_CASE)
    set(RUN_GPU_TIME_SELECTOR "${BACKEND_UPPER_CASE}_VISIBLE_DEVICES")
  endif()
  configure_file(${PROJECT_SOURCE_DIR}/cmake/gpu-launch-template.in
                 ${PROJECT_BINARY_DIR}/seissol-launch
                 @ONLY)
  file(CHMOD ${PROJECT_BINARY_DIR}/seissol-launch PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE)
  install(FILES ${PROJECT_BINARY_DIR}/seissol-launch DESTINATION ${CMAKE_INSTALL_PREFIX}/share
          PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE)
endif()

if (BUILD_DOXYGEN)
  add_subdirectory(docs/doxygen)
endif()

if (BUILD_DOCS OR BUILD_MAN)
  add_subdirectory(docs)
endif()

# https://blog.kitware.com/static-checks-with-cmake-cdash-iwyu-clang-tidy-lwyu-cpplint-and-cppcheck/
# https://ortogonal.github.io/cmake-clang-tidy/
