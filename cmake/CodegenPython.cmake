# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# The Python interpreter of the build, and the packages that it runs with: the code generators
# (codegen/requirements.txt, and codegen/requirements-gpu.txt or codegen/requirements-gemmforge.txt
# for GPUs) and, with TESTING, those of the tests (tests/requirements.txt).
# CODEGEN_PYTHON_ENV decides where the packages come from:
#   system: the interpreter that CMake found, as it is
#   venv:   a virtual environment in the build directory, with the listed packages installed into it
#   auto:   the interpreter that CMake found if it imports all packages that the code generation
#           needs; the virtual environment otherwise. Where that cannot be set up (e.g. without network
#           access), the found interpreter stays if it has numpy, which the code generation cannot do
#           without. The packages of the tests go into the virtual environment if there is one; on
#           their own, they do not call for it, since the tests skip what lacks its packages.
# With the virtual environment, Python3_EXECUTABLE names its interpreter for the rest of the build.
#
# This file runs before process_users_input.cmake, which probes the GPU code generators with the
# interpreter; it therefore reads the options it depends on as they come from the command line or
# the cache, with their defaults otherwise.

set(CODEGEN_PYTHON_ENV "auto" CACHE STRING
    "Where the Python packages of the build come from: auto, venv, or system")
set_property(CACHE CODEGEN_PYTHON_ENV PROPERTY STRINGS auto venv system)
if (NOT CODEGEN_PYTHON_ENV MATCHES "^(auto|venv|system)$")
  message(FATAL_ERROR "CODEGEN_PYTHON_ENV is ${CODEGEN_PYTHON_ENV}; it takes auto, venv, or system.")
endif()

set(CODEGEN_VENV_DIR "${PROJECT_BINARY_DIR}/python-venv")
if (CMAKE_HOST_WIN32)
  set(_codegen_venv_python "${CODEGEN_VENV_DIR}/Scripts/python.exe")
else()
  set(_codegen_venv_python "${CODEGEN_VENV_DIR}/bin/python")
endif()

# without its interpreter, the virtual environment is made again, from the one it came from
if ((Python3_EXECUTABLE STREQUAL _codegen_venv_python) AND NOT EXISTS "${_codegen_venv_python}")
  unset(Python3_EXECUTABLE CACHE)
  if (EXISTS "${CODEGEN_PYTHON_BASE}")
    set(Python3_EXECUTABLE "${CODEGEN_PYTHON_BASE}")
  endif()
endif()

# yateto needs Python 3.10
find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)

# the interpreter that the virtual environment comes from; kept apart from Python3_EXECUTABLE, which
# names the environment itself once there is one. An interpreter that is neither of the two was
# chosen anew, e.g. with -DPython3_EXECUTABLE
if ((NOT CODEGEN_PYTHON_BASE) OR NOT ((Python3_EXECUTABLE STREQUAL _codegen_venv_python) OR
                                      (Python3_EXECUTABLE STREQUAL CODEGEN_PYTHON_BASE)))
  set(CODEGEN_PYTHON_BASE "${Python3_EXECUTABLE}" CACHE FILEPATH
      "The Python interpreter that the virtual environment of the build is made from" FORCE)
  mark_as_advanced(CODEGEN_PYTHON_BASE)
endif()

# the requirement files of the build, and the packages that the code generation needs, each with the
# modules that it may have, of which an interpreter with the package imports one
set(_codegen_requirements "${PROJECT_SOURCE_DIR}/codegen/requirements.txt")
set(_codegen_packages "numpy=numpy")
if ((NOT DEFINED GEMM_TOOLS_LIST) OR (GEMM_TOOLS_LIST MATCHES "auto|PSpaMM"))
  # (pspamm up to version 0.3.0)
  list(APPEND _codegen_packages "PSpaMM=pypspamm,pspamm")
endif()
if (DEFINED DEVICE_BACKEND AND NOT DEVICE_BACKEND STREQUAL "none")
  if ((NOT DEFINED DEVICE_CODEGEN) OR (DEVICE_CODEGEN MATCHES "auto"))
    list(APPEND _codegen_requirements "${PROJECT_SOURCE_DIR}/codegen/requirements-gpu.txt")
    list(APPEND _codegen_packages "TensorForge or gemmforge=tensorforge,gemmforge")
  else()
    if (DEVICE_CODEGEN MATCHES "tensorforge")
      list(APPEND _codegen_requirements "${PROJECT_SOURCE_DIR}/codegen/requirements-gpu.txt")
      list(APPEND _codegen_packages "TensorForge=tensorforge")
    endif()
    if (DEVICE_CODEGEN MATCHES "gemmforge")
      list(APPEND _codegen_requirements "${PROJECT_SOURCE_DIR}/codegen/requirements-gemmforge.txt")
      list(APPEND _codegen_packages "gemmforge=gemmforge")
    endif()
  endif()
endif()
if (TESTING)
  list(APPEND _codegen_requirements "${PROJECT_SOURCE_DIR}/tests/requirements.txt")
endif()
string(REPLACE ";" " and " _codegen_requirements_text "${_codegen_requirements}")

# what the virtual environment is made from; a stamp in it holds the same if it is complete
# (in one line, since the cache of CMake takes no more)
set(_codegen_venv_content
    "${CODEGEN_PYTHON_BASE} ${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}")
foreach(file IN LISTS _codegen_requirements)
  file(SHA256 "${file}" hash)
  string(APPEND _codegen_venv_content " ${file} ${hash}")
endforeach()

# the packages of _codegen_packages that the interpreter lacks, as text
function(codegen_python_missing_packages python result)
  execute_process(COMMAND "${python}" -c [==[
import importlib
import sys

# (what the packages may write goes elsewhere)
output, sys.stdout = sys.stdout, sys.stderr
for entry in sys.argv[1:]:
    package, modules = entry.split('=')
    for module in modules.split(','):
        try:
            importlib.import_module(module)
            break
        except Exception:
            pass
    else:
        print(package, file=output)
]==] ${_codegen_packages}
                  RESULT_VARIABLE status OUTPUT_VARIABLE missing ERROR_QUIET
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  if (NOT status EQUAL 0)
    # one of the imports ended the interpreter
    string(REGEX REPLACE "=[^;]*" "" missing "${_codegen_packages}")
  endif()
  string(REGEX REPLACE "[\r\n;]+" ", " missing "${missing}")
  set(${result} "${missing}" PARENT_SCOPE)
endfunction()

# makes the virtual environment and installs the requirements into it, unless it is complete already;
# sets the variable named by result to TRUE on success
function(codegen_python_setup_venv result)
  set(${result} FALSE PARENT_SCOPE)

  set(stamp "${CODEGEN_VENV_DIR}/seissol-requirements.stamp")
  if (EXISTS "${_codegen_venv_python}" AND EXISTS "${stamp}")
    file(READ "${stamp}" previous)
    if (previous STREQUAL _codegen_venv_content)
      set(${result} TRUE PARENT_SCOPE)
      return()
    endif()
  endif()

  set(requirement_args "")
  foreach(file IN LISTS _codegen_requirements)
    list(APPEND requirement_args -r "${file}")
  endforeach()

  find_program(SEISSOL_UV_PROGRAM uv)
  mark_as_advanced(SEISSOL_UV_PROGRAM)
  if (SEISSOL_UV_PROGRAM)
    set(tool "uv")
    set(venv_command "${SEISSOL_UV_PROGRAM}" venv --quiet
                     --python "${CODEGEN_PYTHON_BASE}" "${CODEGEN_VENV_DIR}")
    set(install_command "${SEISSOL_UV_PROGRAM}" pip install --quiet
                        --python "${_codegen_venv_python}" ${requirement_args})
  else()
    set(tool "pip")
    set(venv_command "${CODEGEN_PYTHON_BASE}" -m venv "${CODEGEN_VENV_DIR}")
    # (--no-user: where pip is set up to install for the user, it refuses to work here otherwise)
    set(install_command "${_codegen_venv_python}" -m pip install --quiet --no-user --no-input
                        --disable-pip-version-check --retries 2 ${requirement_args})
  endif()

  message(STATUS "Setting up a virtual environment for the Python of the build in ${CODEGEN_VENV_DIR} (with ${tool}; needs network access)")
  file(REMOVE_RECURSE "${CODEGEN_VENV_DIR}")
  foreach(step venv install)
    execute_process(COMMAND "${CMAKE_COMMAND}" -E env GIT_TERMINAL_PROMPT=0 ${${step}_command}
                    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE output TIMEOUT 1200)
    if (NOT status EQUAL 0)
      string(REPLACE ";" " " command "${${step}_command}")
      message(WARNING "The virtual environment for the Python of the build could not be set up. "
                      "${command} ended with ${status}:\n${output}")
      return()
    endif()
  endforeach()
  file(WRITE "${stamp}" "${_codegen_venv_content}")
  unset(CODEGEN_VENV_FAILED CACHE)
  set(${result} TRUE PARENT_SCOPE)
endfunction()

set(_codegen_python "${CODEGEN_PYTHON_BASE}")
if (CODEGEN_PYTHON_ENV STREQUAL "venv")
  codegen_python_setup_venv(_codegen_venv_ready)
  if (NOT _codegen_venv_ready)
    message(FATAL_ERROR "CODEGEN_PYTHON_ENV=venv needs the virtual environment that could not be set "
                        "up (see above). Without it, install the packages of "
                        "${_codegen_requirements_text} for a Python of yours, and give CMake "
                        "Python3_EXECUTABLE and CODEGEN_PYTHON_ENV=system.")
  endif()
  set(_codegen_python "${_codegen_venv_python}")
else()
  codegen_python_missing_packages("${CODEGEN_PYTHON_BASE}" _codegen_missing)
  if (_codegen_missing AND CODEGEN_PYTHON_ENV STREQUAL "auto")
    if (CODEGEN_VENV_FAILED STREQUAL _codegen_venv_content)
      # not again with every run of CMake: without network access, it can take minutes to fail
      message(STATUS "The virtual environment for the Python of the build could not be set up before; CODEGEN_PYTHON_ENV=venv tries it again")
    else()
      message(STATUS "${CODEGEN_PYTHON_BASE} lacks ${_codegen_missing}")
      codegen_python_setup_venv(_codegen_venv_ready)
      if (_codegen_venv_ready)
        set(_codegen_python "${_codegen_venv_python}")
        set(_codegen_missing "")
      endif()
    endif()
  endif()
  if (_codegen_missing MATCHES "numpy")
    message(FATAL_ERROR "The code generation needs numpy, which ${CODEGEN_PYTHON_BASE} lacks. "
                        "Install the packages of ${_codegen_requirements_text} for it; or give CMake a "
                        "Python that has them (Python3_EXECUTABLE); or let it install them into a "
                        "virtual environment (CODEGEN_PYTHON_ENV=venv, which needs network access).")
  elseif (_codegen_missing)
    message(WARNING "${CODEGEN_PYTHON_BASE} lacks ${_codegen_missing}. The build goes on without, "
                    "which can make SeisSol slower. The packages are listed in "
                    "${_codegen_requirements_text}.")
    if (CODEGEN_PYTHON_ENV STREQUAL "auto")
      set(CODEGEN_VENV_FAILED "${_codegen_venv_content}" CACHE INTERNAL
          "The virtual environment that could not be set up")
    endif()
  endif()
endif()

if (NOT Python3_EXECUTABLE STREQUAL _codegen_python)
  unset(Python3_EXECUTABLE)
  set(Python3_EXECUTABLE "${_codegen_python}" CACHE FILEPATH "Path to the Python interpreter" FORCE)
  find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
endif()
# FindPSpaMM.cmake takes the program next to the interpreter; after a change, it has to look again
if (DEFINED CODEGEN_PYTHON_LAST AND NOT CODEGEN_PYTHON_LAST STREQUAL Python3_EXECUTABLE)
  unset(PSpaMM_PROGRAM CACHE)
endif()
set(CODEGEN_PYTHON_LAST "${Python3_EXECUTABLE}" CACHE INTERNAL
    "The Python interpreter of the build, as the last run of CMake left it")
message(STATUS "Python of the build: ${Python3_EXECUTABLE}")
