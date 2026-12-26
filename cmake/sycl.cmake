# SPDX-FileCopyrightText: 2021 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

if (("${DEVICE_BACKEND}" STREQUAL "hipsycl") OR ("${DEVICE_BACKEND}" STREQUAL "acpp"))

    find_package(Boost REQUIRED COMPONENTS context fiber)
    if (DEVICE_ARCH MATCHES "sm_*")
        if (CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
            set(SYCL_USE_NVHPC_DEFAULT ON)
        else()
            set(SYCL_USE_NVHPC_DEFAULT OFF)
        endif()
        option(SYCL_USE_NVHPC "For Nvidia GPUs, use nvhpc instead of CUDA/nvcc." ${SYCL_USE_NVHPC_DEFAULT})
        if (SYCL_USE_NVHPC)
            # we assume that hipsycl was compiled with nvhpc compiler collection
            # nvc++ takes the plain target (an arch- or family-specific one, e.g. sm_90a, would only
            # matter for code that SeisSol generates with TensorForge for CUDA)
            string(REGEX REPLACE "^sm_([0-9]+)[af]?$" "cc\\1" NVCPP_ARCH ${DEVICE_ARCH})
            set(HIPSYCL_TARGETS "cuda-nvcxx:${NVCPP_ARCH}" CACHE STRING "" FORCE)
            set(ACPP_TARGETS "cuda-nvcxx:${NVCPP_ARCH}" CACHE STRING "" FORCE)
        else()
            set(HIPSYCL_TARGETS "cuda:${DEVICE_ARCH}" CACHE STRING "" FORCE)
            set(ACPP_TARGETS "cuda:${DEVICE_ARCH}" CACHE STRING "" FORCE)
        endif()
    elseif(DEVICE_ARCH MATCHES "gfx*")
        set(HIPSYCL_TARGETS "hip:${DEVICE_ARCH}" CACHE STRING "" FORCE)
        set(ACPP_TARGETS "hip:${DEVICE_ARCH}" CACHE STRING "" FORCE)
    elseif(DEVICE_ARCH STREQUAL "generic")
        set(HIPSYCL_TARGETS "sscp" CACHE STRING "" FORCE)
        set(ACPP_TARGETS "sscp" CACHE STRING "" FORCE)
    else()
        set(HIPSYCL_TARGETS "${DEVICE_BACKEND}:${DEVICE_ARCH}" CACHE STRING "" FORCE)
        set(ACPP_TARGETS "${DEVICE_BACKEND}:${DEVICE_ARCH}" CACHE STRING "" FORCE)
    endif()

    find_package(OpenMP REQUIRED)
    find_package(AdaptiveCpp CONFIG REQUIRED)

    function(make_device_lib NAME FILES)
        add_library(${NAME} ${DEVICE_LIBTYPE} ${FILES})

        if ((DEVICE_ARCH MATCHES "sm_*") AND (NOT SYCL_USE_NVHPC))
            target_compile_options(${NAME} PRIVATE -Wno-unknown-cuda-version)
        endif()

        target_include_directories(${NAME} PUBLIC ${SEISSOL_DEVICE_INCLUDE})

        target_link_libraries(${NAME} PUBLIC ${Boost_LIBRARIES})

        target_link_libraries(${NAME} PRIVATE OpenMP::OpenMP_CXX)
        target_link_libraries(${NAME} PRIVATE ${OpenMP_CXX_FLAGS})

        target_compile_options(${NAME} PRIVATE ${EXTRA_CXX_FLAGS} "-fPIC")

        add_sycl_to_target(TARGET ${NAME} SOURCES ${FILES})
    endfunction()

    target_link_libraries(seissol-common-properties INTERFACE AdaptiveCpp::acpp-rt)
elseif("${DEVICE_BACKEND}" STREQUAL "oneapi")
    find_package(DpcppFlags REQUIRED)

    if ((DPCPP_PREFERRED_DEVICE_TYPE STREQUAL "GPU") AND (NOT DEVICE_ARCH MATCHES "^(sm_|gfx)"))
        # The Intel Graphics Compiler writes divisions in double precision with predicates at times, which depends
        # on its version and on the one of icpx. If one such division follows another one, as in the friction laws,
        # the result can be wrong. With this option, the compiler always branches instead.
        target_link_options(dpcpp::device_flags INTERFACE
            "SHELL:-Xs \"-options \\\"-igc_opts 'VISAOptions=-predicatedfdivsqrt 0'\\\"\"")
    endif()

    function(make_device_lib NAME FILES)
        add_library(${NAME} ${DEVICE_LIBTYPE} ${FILES})
        target_include_directories(${NAME} PUBLIC ${SEISSOL_DEVICE_INCLUDE})
        target_compile_options(${NAME} PRIVATE ${EXTRA_CXX_FLAGS} "-O3")
        target_compile_definitions(${NAME} PRIVATE __DPCPP_COMPILER)
        target_link_libraries(${NAME} PRIVATE dpcpp::device_flags ${GemmTools_LIBRARIES})
    endfunction()
    target_link_libraries(seissol-common-properties INTERFACE dpcpp::interface)
endif()

function(make_device_hostapi_lib NAME FILES)
    # the host side of the device code is SYCL code as well
    make_device_lib(${NAME} "${FILES}")
endfunction()
