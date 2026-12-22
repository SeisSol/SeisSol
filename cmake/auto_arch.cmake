# SPDX-FileCopyrightText: 2025 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

function(determine_host_arch arch)
    include(CheckCXXCompilerFlag)
    include(CheckSourceRuns)
    include(CMakePushCheckState)

    set(myarch "noarch")

    cmake_push_check_state(RESET)

    # The checks compile for the CPU of the host with those of the flags for it that the compiler
    # takes: GCC takes none of them on RISC-V, no -mcpu on LoongArch, and none as a cross compiler.
    # The flags of the build (e.g. -march=rv64gcv) apply as well.
    set(native_flags)
    foreach(flag -march=native -mcpu=native -mtune=native)
        string(MAKE_C_IDENTIFIER "SEISSOL_COMPILER_TAKES${flag}" takes_flag)
        check_cxx_compiler_flag(${flag} ${takes_flag})
        if (${takes_flag})
            list(APPEND native_flags ${flag})
        endif()
    endforeach()
    list(JOIN native_flags " " CMAKE_REQUIRED_FLAGS)

    # Windows calls the processors AMD64 and ARM64, macOS arm64
    string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" processor)
    if (processor STREQUAL "amd64")
        set(processor "x86_64")
    elseif (processor STREQUAL "arm64")
        set(processor "aarch64")
    endif()

    if (processor STREQUAL "x86_64")
        check_source_runs(CXX
            "
            int main() {
            #ifdef __AVX__
                return 0;
            #else
                return 1;
            #endif
            }
            "
            HAS_AVX
        )
        check_source_runs(CXX
            "
            int main() {
            #ifdef __AVX2__
                return 0;
            #else
                return 1;
            #endif
            }
            "
            HAS_AVX2
        )
        check_source_runs(CXX
            "
            int main() {
            #ifdef __AVX512F__
                return 0;
            #else
                return 1;
            #endif
            }
            "
            HAS_AVX512
        )

        if (HAS_AVX512)
            set(myarch "avx10-512")
        elseif(HAS_AVX2)
            set(myarch "avx2-256")
        elseif(HAS_AVX)
            set(myarch "snb")
        endif()
    endif()
    if (processor STREQUAL "aarch64")
        set(myarch "neon")

        check_source_runs(CXX
            "
            #ifdef __ARM_FEATURE_SVE
            #include <arm_sve.h>
            int main() {
                return (svcntb() == 16) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_SVE128
        )
        check_source_runs(CXX
            "
            #ifdef __ARM_FEATURE_SVE
            #include <arm_sve.h>
            int main() {
                return (svcntb() == 32) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_SVE256
        )
        check_source_runs(CXX
            "
            #ifdef __ARM_FEATURE_SVE
            #include <arm_sve.h>
            int main() {
                return (svcntb() == 64) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_SVE512
        )

        if (HAS_SVE512)
            set(myarch "sve512")
        elseif(HAS_SVE256)
            set(myarch "sve256")
        elseif(HAS_SVE128)
            set(myarch "sve128")
        endif()
    endif()
    if (processor STREQUAL "riscv64")
        check_source_runs(CXX
            "
            #ifdef __riscv_vector
            #include <riscv_vector.h>
            int main() {
                return (__riscv_vsetvlmax_e8m1() == 16) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_RVV128
        )
        check_source_runs(CXX
            "
            #ifdef __riscv_vector
            #include <riscv_vector.h>
            int main() {
                return (__riscv_vsetvlmax_e8m1() == 32) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_RVV256
        )
        check_source_runs(CXX
            "
            #ifdef __riscv_vector
            #include <riscv_vector.h>
            int main() {
                return (__riscv_vsetvlmax_e8m1() == 64) ? 0 : 1;
            }
            #else
            int main() {
                return 1;
            }
            #endif
            "
            HAS_RVV512
        )

        if (HAS_RVV512)
            set(myarch "rvv512")
        elseif(HAS_RVV256)
            set(myarch "rvv256")
        elseif(HAS_RVV128)
            set(myarch "rvv128")
        endif()
    endif()
    if (processor STREQUAL "loongarch64")
        check_source_runs(CXX
            "
            int main() {
            #ifdef __loongarch_sx
                return 0;
            #else
                return 1;
            #endif
            }
            "
            HAS_LSX
        )
        check_source_runs(CXX
            "
            int main() {
            #ifdef __loongarch_asx
                return 0;
            #else
                return 1;
            #endif
            }
            "
            HAS_LASX
        )

        if (HAS_LASX)
            set(myarch "lasx")
        elseif(HAS_LSX)
            set(myarch "lsx")
        endif()
    endif()

    cmake_pop_check_state()

    set(${arch} "${myarch}" PARENT_SCOPE)
endfunction()

function(determine_nvidia_arch arch)

    # nvptx-arch (LLVM) prints the architecture of every GPU of the system, one per line; the first
    # one counts
    execute_process(COMMAND nvptx-arch OUTPUT_VARIABLE premyarch RESULT_VARIABLE res ERROR_QUIET)
    string(REGEX MATCH "sm_[0-9]+" myarch "${premyarch}")

    if (NOT (res EQUAL "0") OR NOT myarch)

        # nvidia-smi prints the compute capability of every GPU, e.g. 9.0 for sm_90
        execute_process(COMMAND nvidia-smi --query-gpu=compute_cap --format=csv,noheader
            OUTPUT_VARIABLE premyarch RESULT_VARIABLE res ERROR_QUIET)
        set(myarch "")
        if ((res EQUAL "0") AND (premyarch MATCHES "([0-9]+)\\.([0-9]+)"))
            set(myarch "sm_${CMAKE_MATCH_1}${CMAKE_MATCH_2}")
        endif()

    endif()

    if (myarch)
        set(${arch} "${myarch}" PARENT_SCOPE)
    endif()

endfunction()

function(determine_amd_arch arch)

    # amdgpu-arch (LLVM) prints the architecture of every GPU of the system, one per line; ROCm brings
    # it in its llvm/bin, which need not be on the PATH
    set(_ROCM_PATHS)
    foreach (_ROCM_ROOT "$ENV{ROCM_PATH}" "$ENV{HIP_PATH}" "/opt/rocm")
        if (_ROCM_ROOT)
            list(APPEND _ROCM_PATHS "${_ROCM_ROOT}/bin" "${_ROCM_ROOT}/llvm/bin")
        endif()
    endforeach()
    find_program(_AMDGPU_ARCH amdgpu-arch PATHS ${_ROCM_PATHS})
    find_program(_ROCM_AGENT_ENUMERATOR rocm_agent_enumerator PATHS ${_ROCM_PATHS})
    mark_as_advanced(_AMDGPU_ARCH _ROCM_AGENT_ENUMERATOR)

    set(myarchs)
    if (_AMDGPU_ARCH)
        execute_process(COMMAND "${_AMDGPU_ARCH}" OUTPUT_VARIABLE premyarch RESULT_VARIABLE res ERROR_QUIET)
        if (res EQUAL "0")
            string(REGEX MATCHALL "gfx[0-9a-f]+" myarchs "${premyarch}")
        endif()
    endif()
    if (NOT myarchs AND _ROCM_AGENT_ENUMERATOR)
        # (older versions of rocm_agent_enumerator list the CPUs as well, as gfx000)
        execute_process(COMMAND "${_ROCM_AGENT_ENUMERATOR}" OUTPUT_VARIABLE premyarch RESULT_VARIABLE res ERROR_QUIET)
        if (res EQUAL "0")
            string(REGEX MATCHALL "gfx[0-9a-f]+" myarchs "${premyarch}")
            list(REMOVE_ITEM myarchs "gfx000")
        endif()
    endif()

    # the first GPU counts
    if (myarchs)
        list(GET myarchs 0 myarch)
        set(${arch} "${myarch}" PARENT_SCOPE)
    endif()

endfunction()

function(determine_oneapi_arch arch)

    # sycl-ls --verbose describes every device: a GPU of Level Zero shows its IP version (e.g.
    # "Version : 12.60.7" for PVC), the form DEVICE_ARCH prefers; where no IP version shows, the
    # architecture line names the GPU (e.g. "Architecture: intel_gpu_pvc"). The first GPU counts.
    execute_process(COMMAND sycl-ls --verbose OUTPUT_VARIABLE premyarch RESULT_VARIABLE res ERROR_QUIET)

    set(myarch "")
    if (res EQUAL "0")
        if (premyarch MATCHES "Version[ \t]*: ([0-9]+)\\.([0-9]+)\\.([0-9]+)")
            set(myarch "${CMAKE_MATCH_1}_${CMAKE_MATCH_2}_${CMAKE_MATCH_3}")
        elseif (premyarch MATCHES "Architecture:[ \t]*intel_gpu_([0-9a-z_]+)")
            set(myarch "${CMAKE_MATCH_1}")
        endif()
    endif()

    if (myarch)
        set(${arch} "${myarch}" PARENT_SCOPE)
    endif()

endfunction()
