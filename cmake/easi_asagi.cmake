# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# Finds easi, which evaluates the models of materials and faults, and with the option ASAGI, the
# library that reads gridded data for it; or builds them as a part of SeisSol, from their submodules.
#
# EASI_SOURCE and ASAGI_SOURCE tell which: "auto" takes an installed one if CMake finds it, and else
# the submodule; "system" and "submodule" allow only one of the two. An installed easi has been built
# with an installed ASAGI, so an ASAGI from the submodule needs the easi from the submodule as well.
#
# Afterwards, there are the targets easi::easi and asagi::asagi, and
#   EASI_FROM_SUBMODULE    whether easi comes from the submodule
#   ASAGI_NEEDS_NETCDF     whether SeisSol has to link the libraries that ASAGI reads files with
#
# To be included once MPI and NUMA have been looked for, which ASAGI needs, and HDF5_PREFER_PARALLEL
# has been set.

# Adds a submodule to the build. The functions below set the options of the submodule before, as
# variables of their own scope; the options of SeisSol with the same names (e.g. TESTING) stay as
# they are. The submodules allow it, as they need CMake 3.13 or later (policy CMP0077).
function(add_bundled_library name target file)
  set(source_dir "${PROJECT_SOURCE_DIR}/submodules/${name}")
  if (NOT EXISTS "${source_dir}/CMakeLists.txt" OR NOT EXISTS "${source_dir}/${file}")
    string(TOUPPER "${name}" option)
    message(FATAL_ERROR "The submodule of ${name} is empty or incomplete. Get it with\n"
                        "  git submodule update --init --recursive\n"
                        "or install ${name}, and add its prefix to CMAKE_PREFIX_PATH"
                        " (with ${option}_SOURCE=auto or system).")
  endif()

  # SeisSol itself may become a shared library
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
  add_subdirectory("${source_dir}" "${PROJECT_BINARY_DIR}/submodules/${name}" EXCLUDE_FROM_ALL)

  # as for the other submodules, no warnings from their headers in the code of SeisSol
  get_target_property(include_dirs ${target} INTERFACE_INCLUDE_DIRECTORIES)
  set_target_properties(${target} PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${include_dirs}")
endfunction()

function(add_bundled_asagi)
  set(STATIC_LIB ON)
  set(SHARED_LIB OFF)
  set(FORTRAN_SUPPORT OFF)
  set(TESTS OFF)
  set(EXAMPLES OFF)
  set(ASAGI_INSTALL OFF)
  # netCDF-4 files are HDF5 files; only those in the older formats need NetCDF
  set(HDF5 ON)
  set(NETCDF ${ASAGI_NETCDF})
  if (MPI)
    set(NOMPI OFF)
  else()
    set(NOMPI ON)
  endif()
  if (NUMA_AWARE_PINNING)
    set(NONUMA OFF)
  else()
    set(NONUMA ON)
  endif()
  add_bundled_library(ASAGI asagi-static submodules/utils/logger.h)
endfunction()

function(add_bundled_easi)
  if (EASI_LUA)
    find_package(Lua QUIET)
    if (NOT LUA_FOUND)
      message(FATAL_ERROR "Lua was not found, which easi needs for !LuaMap and !FunctionMap. Install "
                          "it (with its headers), and add its prefix to CMAKE_PREFIX_PATH; or do "
                          "without the two with EASI_LUA=OFF.")
    endif()
  endif()
  set(LUA ${EASI_LUA})
  set(BUILD_SHARED_LIBS OFF)
  set(TESTING OFF)
  set(EASICUBE OFF)
  set(PYTHON_BINDINGS OFF)
  set(EASI_INSTALL OFF)
  # (ASAGI is the option of SeisSol; easi takes the target asagi::asagi)
  add_bundled_library(easi easi include/easi/YAMLParser.h)
endfunction()

set(ASAGI_FROM_SUBMODULE OFF)
set(ASAGI_NEEDS_NETCDF OFF)
if (ASAGI)
  if (NOT ASAGI_SOURCE STREQUAL "submodule")
    find_package(asagi QUIET)
    if (NOT asagi_FOUND)
      find_package(PkgConfig QUIET)
      if (PKG_CONFIG_FOUND)
        pkg_check_modules(ASAGI QUIET IMPORTED_TARGET asagi)
      endif()
      if (TARGET PkgConfig::ASAGI)
        add_library(asagi::asagi ALIAS PkgConfig::ASAGI)
      endif()
    endif()
  endif()

  if (TARGET asagi::asagi)
    if (asagi_FOUND)
      message(STATUS "ASAGI: found ${asagi_VERSION} (${asagi_DIR})")
    else()
      message(STATUS "ASAGI: found ${ASAGI_VERSION} (${ASAGI_LINK_LIBRARIES})")
    endif()
    # An ASAGI that can read files with HDF5 tells so in its package config, and brings the
    # libraries along that it uses. An older one reads them with NetCDF, and leaves that to our link
    # if it is a static library, together with the high-level library of HDF5.
    if (NOT DEFINED asagi_HDF5)
      set(ASAGI_NEEDS_NETCDF ON)
    endif()
  elseif (ASAGI_SOURCE STREQUAL "system")
    message(FATAL_ERROR "ASAGI was not found. Add its prefix to CMAKE_PREFIX_PATH, or build it "
                        "along with SeisSol with ASAGI_SOURCE=submodule.")
  else()
    message(STATUS "ASAGI: from submodules/ASAGI")
    set(ASAGI_FROM_SUBMODULE ON)
    add_bundled_asagi()
  endif()
endif()

set(EASI_FROM_SUBMODULE OFF)
if (ASAGI_FROM_SUBMODULE)
  if (EASI_SOURCE STREQUAL "system")
    message(FATAL_ERROR "The installed easi cannot use the ASAGI from the submodule. Either set "
                        "EASI_SOURCE to auto or submodule, or install ASAGI as well.")
  endif()
elseif (NOT EASI_SOURCE STREQUAL "submodule")
  find_package(easi 1.0.0 QUIET)
endif()

if (easi_FOUND)
  message(STATUS "easi: found ${easi_VERSION} (${easi_DIR})")
  if (EASI_ASAGI AND NOT TARGET asagi::asagi)
    # (the package config of easi before 1.7.2 does not look for the target it names)
    find_package(asagi QUIET)
  endif()
  if (ASAGI AND DEFINED EASI_ASAGI AND NOT EASI_ASAGI)
    message(FATAL_ERROR "The easi in ${easi_DIR} was built without ASAGI. Build it with ASAGI=ON, "
                        "or build easi along with SeisSol with EASI_SOURCE=submodule; or do "
                        "without ASAGI (ASAGI=OFF).")
  endif()
elseif (EASI_SOURCE STREQUAL "system")
  message(FATAL_ERROR "easi was not found. Add its prefix to CMAKE_PREFIX_PATH, or build it along "
                      "with SeisSol with EASI_SOURCE=submodule.")
else()
  message(STATUS "easi: from submodules/easi")
  set(EASI_FROM_SUBMODULE ON)
  add_bundled_easi()
endif()
