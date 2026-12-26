# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

function(get_arch_flags architecture compiler)
    set(HAS_REDZONE OFF PARENT_SCOPE)

    # Westmere cpu architecture
    if ("${HOST_ARCH}" STREQUAL "wsm")
        set(HAS_REDZONE ON PARENT_SCOPE)
        set(CPU_ARCH_FLAGS "-msse3" PARENT_SCOPE)

    # Sandy Bridge cpu architecture
    elseif ("${HOST_ARCH}" STREQUAL "snb")
        set(HAS_REDZONE ON PARENT_SCOPE)
        set(CPU_ARCH_FLAGS "-mavx" PARENT_SCOPE)

    # Haswell cpu architecture
    elseif ("${HOST_ARCH}" STREQUAL "hsw")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-xCORE-AVX2" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-mavx2" "-mfma" PARENT_SCOPE)
        endif()

    # Knights Corner (Xeon Phi)
    elseif ("${HOST_ARCH}" STREQUAL "knc")
        set(HAS_REDZONE ON PARENT_SCOPE)
        set(CPU_ARCH_FLAGS "-mmic" "-fma" PARENT_SCOPE)

    # Knight Landing (Xeon Phi)
    elseif ("${HOST_ARCH}" STREQUAL "knl")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-xMIC-AVX512" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-mavx512f" "-mavx512cd" "-mavx512pf" "-mavx512er" "-mfma" PARENT_SCOPE)
        endif()

    # Skylake cpu architecture
    elseif ("${HOST_ARCH}" STREQUAL "skx")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-xCORE-AVX512" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=skylake-avx512" PARENT_SCOPE)
        endif()

    elseif ("${HOST_ARCH}" STREQUAL "thunderx2t99")
        if (compiler STREQUAL "Intel")

        elseif(compiler MATCHES "GNU|Clang")
	    # Note: mcpu/march/mtune are weird on arm, see:
	    # https://community.arm.com/developer/tools-software/tools/b/tools-software-ides-blog/posts/compiler-flags-across-architectures-march-mtune-and-mcpu
            set(CPU_ARCH_FLAGS "-mcpu=thunderx2t99" PARENT_SCOPE)
        endif()
    # AMD Zen 1 to 4
    elseif ("${HOST_ARCH}" STREQUAL "naples")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-march=core-avx2" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=znver1" "-mtune=znver1" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "rome")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-march=core-avx2" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=znver2" "-mtune=znver2" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "milan")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-march=core-avx2" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=znver3" "-mtune=znver3" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "bergamo")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-xCORE-AVX512" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=znver4" "-mtune=znver4" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "turin")
        set(HAS_REDZONE ON PARENT_SCOPE)
        if (compiler STREQUAL "Intel")
            set(CPU_ARCH_FLAGS "-xCORE-AVX512" "-fma" PARENT_SCOPE)
        elseif(compiler MATCHES "GNU|Clang|IntelLLVM")
            set(CPU_ARCH_FLAGS "-march=znver5" "-mtune=znver5" PARENT_SCOPE)
        endif()

    # IBM power 9
    elseif ("${HOST_ARCH}" STREQUAL "power9")
        if (compiler MATCHES "GNU|Clang")
            set(CPU_ARCH_FLAGS "-mtune=power9" PARENT_SCOPE)
        endif()

    elseif ("${HOST_ARCH}" STREQUAL "a64fx")
        if (compiler STREQUAL "FujitsuClang")
            set(CPU_ARCH_FLAGS "-KSVE " PARENT_SCOPE)
        else()
            set(CPU_ARCH_FLAGS "-mcpu=a64fx" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "neon")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "sve128")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "sve256")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "sve512")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "sve1024")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "sve2048")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv128")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv256")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv512")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv1024")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv2048")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)
    elseif ("${HOST_ARCH}" STREQUAL "rvv4096")
        set(CPU_ARCH_FLAGS "" PARENT_SCOPE)

    elseif ("${HOST_ARCH}" STREQUAL "apple-m1")
        if (compiler MATCHES "GNU")
            set(CPU_ARCH_FLAGS "-march=armv8.4-a -mtune=generic" PARENT_SCOPE)
        endif()

    elseif ("${HOST_ARCH}" STREQUAL "apple-m2")
        if (compiler MATCHES "GNU")
            set(CPU_ARCH_FLAGS "-march=armv8.5-a" "-mtune=generic" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "apple-m3")
        if (compiler MATCHES "GNU")
            set(CPU_ARCH_FLAGS "-march=armv8.6-a" "-mtune=generic" PARENT_SCOPE)
        endif()
    elseif ("${HOST_ARCH}" STREQUAL "apple-m4")
        if (compiler MATCHES "GNU")
            set(CPU_ARCH_FLAGS "-march=armv9.2-a" "-mtune=generic" PARENT_SCOPE)
        endif()
    endif()

    if (compiler MATCHES "NVHPC|PGI")
        #NOTE: PGI-based compiler does not have `-mno-red-zone` flag
        set(HAS_REDZONE OFF PARENT_SCOPE)

        # Without -tp, NVHPC compiles for the CPU the build runs on (it ignores -msse3 and -mavx).
        # px is the smallest target it has, and still uses AVX. Only C and C++ get the option, as
        # nvcc reads it as its option -t; and a -tp among the flags of the build stays as it is.
        set(TARGET_noarch px)
        set(TARGET_wsm px)
        set(TARGET_snb sandybridge)
        set(TARGET_hsw haswell)
        set(TARGET_skx skylake)
        set(TARGET_naples zen)
        set(TARGET_rome zen2)
        set(TARGET_milan zen3)
        set(TARGET_bergamo zen4)
        set(TARGET_turin zen4)
        if (DEFINED TARGET_${HOST_ARCH} AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)$"
            AND NOT CMAKE_CXX_FLAGS MATCHES "-tp")
            set(CPU_ARCH_FLAGS "$<$<COMPILE_LANGUAGE:C,CXX>:-tp=${TARGET_${HOST_ARCH}}>" PARENT_SCOPE)
        endif()
    endif()

endfunction()

# Stops the configuration if the C++ compiler does not target what the host kernels of the build
# need. The kernels of PSpaMM for sve128 to sve2048 are SVE assembly, and for these SeisSol gives
# the compiler no flags, as only the build knows the CPU (e.g. -mcpu=neoverse-v2): a compiler that
# targets plain Armv8 would fail at the first kernel, long after the configuration.
function(check_host_compiler)
    if (HOST_ARCH MATCHES "^sve[0-9]+$" AND GEMM_TOOLS_LIST MATCHES "PSpaMM")
        include(CheckCXXSourceCompiles)
        # anew in every configuration, so that it passes once the build gives the flags
        unset(SEISSOL_COMPILER_TARGETS_SVE CACHE)
        check_cxx_source_compiles([[
#ifndef __ARM_FEATURE_SVE
#error "no SVE"
#endif
int main() { return 0; }
]] SEISSOL_COMPILER_TARGETS_SVE)
        if (NOT SEISSOL_COMPILER_TARGETS_SVE)
            message(FATAL_ERROR
                "HOST_ARCH=${HOST_ARCH}: the C++ compiler (${CMAKE_CXX_COMPILER}) does not target "
                "SVE with the flags of this build, and the host kernels of PSpaMM are SVE assembly. "
                "Give it the CPU, e.g. -DCMAKE_CXX_FLAGS=-mcpu=neoverse-v2 (NVIDIA Grace: "
                "-mcpu=grace) or -march=armv8.2-a+sve, and the same in CMAKE_C_FLAGS.")
        endif()
    endif()
endfunction()
