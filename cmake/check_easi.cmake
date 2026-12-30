# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# Stops if the easi that has been found computes the functions of !FunctionMap incorrectly, and warns
# about easi before 1.5.0.
#
# easi 1.5.0 to 1.7.0 translate these functions to Lua, and change what some of them compute without
# a word: a - b - c becomes a - (b - c), a / b * c becomes a / (b * c), and an assignment to an input
# has no effect. The parameters of a model are wrong then. easi 1.7.1 repairs the translation; easi
# before 1.5.0, as well as easi 1.5 with IMPALAJIT=ON, uses ImpalaJIT instead, which is not affected.
#
# The version alone does not tell: easi 1.7.1 still calls itself 1.7.0, and 1.5.1 to 1.6.1 call
# themselves 1.5.0. Hence, evaluate such a function with the easi in question.
#
# easi before 1.5.2 has another fault: an !EvalModel that gets only some of the points, e.g. below a
# !GroupFilter, writes past the end of an array. This is no error here, as most models do without,
# and as the images of the CI contain easi 1.4.0.
#
# To be called once the libraries that easi depends on (e.g. ASAGI and MPI) have been found.
function(check_easi)
  if (easi_VERSION VERSION_LESS 1.5.0)
    message(WARNING "easi ${easi_VERSION} writes past the end of an array if an !EvalModel gets only "
                    "some of the points (as below a !GroupFilter). SeisSol may then crash at the "
                    "start, or use wrong parameters. Please install easi 1.7.1 or later, or let "
                    "SeisSol build its own easi with EASI_SOURCE=submodule.")
    return()
  endif()
  if (easi_VERSION VERSION_GREATER 1.7.0)
    return()
  endif()

  # (only a result that is fine is remembered; an easi that is replaced is checked anew)
  set(CANDIDATE "${easi_VERSION} ${easi_DIR}")
  if (EASI_CHECKED STREQUAL CANDIDATE)
    return()
  endif()

  if (CMAKE_CROSSCOMPILING AND NOT CMAKE_CROSSCOMPILING_EMULATOR)
    message(WARNING "Could not check easi ${easi_VERSION} when cross-compiling: easi 1.5.0 to 1.7.0 "
                    "compute some functions in !FunctionMap incorrectly. Make sure to use easi 1.7.1 "
                    "or later.")
    return()
  endif()

  set(SOURCE "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/check_easi.cpp")
  file(WRITE "${SOURCE}" [=[
#include <easi/Component.h>
#include <easi/Query.h>
#include <easi/ResultAdapter.h>
#include <easi/YAMLParser.h>

#include <exception>
#include <iostream>
#include <memory>

struct Result {
  double value{0};
};

int main() {
  try {
    easi::YAMLParser parser(3);
    const std::unique_ptr<easi::Component> model(parser.parse(
        YAML::Load("!FunctionMap\nmap:\n  value: return x - y - z;\n"), {"x", "y", "z"}));

    easi::Query query(1, 3);
    query.group(0) = 0;
    query.x(0, 0) = 10;
    query.x(0, 1) = 3;
    query.x(0, 2) = 2;

    Result result;
    easi::ArrayOfStructsAdapter<Result> adapter(&result);
    adapter.addBindingPoint("value", &Result::value);
    model->evaluate(query, adapter);

    std::cout << "10 - 3 - 2 = " << result.value << std::endl;
    return result.value == 5 ? 0 : 3;
  } catch (const std::exception& error) {
    // an easi without Lua and ImpalaJIT does not know !FunctionMap
    std::cout << error.what() << std::endl;
    return 4;
  }
}
]=])

  unset(EASI_CHECK_RUNS CACHE)
  unset(EASI_CHECK_COMPILES CACHE)
  try_run(EASI_CHECK_RUNS EASI_CHECK_COMPILES
          "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/check_easi" "${SOURCE}"
          LINK_LIBRARIES easi::easi
          COMPILE_OUTPUT_VARIABLE COMPILE_OUTPUT
          RUN_OUTPUT_VARIABLE RUN_OUTPUT)
  string(STRIP "${RUN_OUTPUT}" RUN_OUTPUT)

  if (NOT EASI_CHECK_COMPILES)
    message(WARNING "Could not build the check of easi ${easi_VERSION}:\n${COMPILE_OUTPUT}")
    return()
  endif()

  if (EASI_CHECK_RUNS STREQUAL "3")
    message(FATAL_ERROR "The easi in ${easi_DIR} computes some functions in !FunctionMap incorrectly "
                        "(${RUN_OUTPUT}). SeisSol would silently use wrong parameters. This concerns "
                        "easi 1.5.0 to 1.7.0. Please install easi 1.7.1 or later, or let SeisSol "
                        "build its own easi with EASI_SOURCE=submodule.")
  elseif (EASI_CHECK_RUNS STREQUAL "0")
    message(STATUS "Checking !FunctionMap of easi: ok (${RUN_OUTPUT})")
  elseif (EASI_CHECK_RUNS STREQUAL "4")
    message(STATUS "Checking !FunctionMap of easi: not available (${RUN_OUTPUT})")
  else()
    message(WARNING "Could not run the check of easi ${easi_VERSION} (${EASI_CHECK_RUNS}):\n${RUN_OUTPUT}")
    return()
  endif()
  set(EASI_CHECKED "${CANDIDATE}" CACHE INTERNAL "The easi whose !FunctionMap has been checked")
endfunction()
