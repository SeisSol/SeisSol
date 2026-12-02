# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# Generated code does only work without red-zone.
if (HAS_REDZONE)
  set_source_files_properties(
      ${CMAKE_BINARY_DIR}/codegen/GeneratedCode/subroutine.cpp PROPERTIES COMPILE_FLAGS -mno-red-zone
  )
endif()

target_compile_options(seissol-kernel-lib PRIVATE -fPIC)

if (SHARED)
  add_library(seissol-lib SHARED)
else()
  add_library(seissol-lib STATIC)
endif()

target_sources(seissol-lib PRIVATE
Simulation/SeisSol.cpp
)
target_link_libraries(seissol-lib PUBLIC seissol-config)

# include necessary kernel files (we can't include all of them right now, because of some undefined kernels + tensors)

if ("${EQUATIONS}" STREQUAL "elastic" OR "${EQUATIONS}" STREQUAL "acoustic" OR "${EQUATIONS}" STREQUAL "anisotropic")
  target_sources(seissol-lib PRIVATE
    WavePropagation/Solver/LinearCK/Local.cpp
    WavePropagation/Solver/LinearCK/Neighbor.cpp
    WavePropagation/Solver/LinearCK/Time.cpp
    )
  target_include_directories(seissol-common-properties INTERFACE Equations/elastic)
  target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_LINEARCK)

elseif ("${EQUATIONS}" STREQUAL "viscoelastic" OR "${EQUATIONS}" STREQUAL "viscoacoustic")
  if (SOLVER STREQUAL "linearckanelastic")
    target_sources(seissol-lib PRIVATE
      WavePropagation/Solver/LinearCKAnelastic/Neighbor.cpp
      WavePropagation/Solver/LinearCKAnelastic/Local.cpp
      WavePropagation/Solver/LinearCKAnelastic/Time.cpp
    )
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_LINEARCKANELASTIC)
  else()
    target_sources(seissol-lib PRIVATE
      WavePropagation/Solver/LinearCK/Local.cpp
      WavePropagation/Solver/LinearCK/Neighbor.cpp
      WavePropagation/Solver/LinearCK/Time.cpp
    )
    target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_LINEARCK)
  endif()
  target_include_directories(seissol-common-properties INTERFACE Equations/viscoelastic)

elseif ("${EQUATIONS}" STREQUAL "damage")
  target_sources(seissol-lib PRIVATE
    Kernels/NonLinearCK/Local.cpp
    Kernels/NonLinearCK/Neighbor.cpp
    Kernels/NonLinearCK/Time.cpp
    )
  target_include_directories(seissol-common-properties INTERFACE Equations/damage)
  target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_NONLINEARCK)

elseif ("${EQUATIONS}" STREQUAL "poroelastic")
  target_sources(seissol-lib PRIVATE
    WavePropagation/Solver/LinearCK/Neighbor.cpp
    WavePropagation/Solver/LinearCK/Local.cpp
    WavePropagation/Solver/STP/Time.cpp
  )
  target_include_directories(seissol-common-properties INTERFACE Equations/poroelastic)
  target_compile_definitions(seissol-common-properties INTERFACE SEISSOL_KERNELS_STP)
endif()


# GPU code
if (WITH_GPU)
  # include cmake files will define seissol-device-lib target
  if ("${DEVICE_BACKEND}" STREQUAL "cuda" OR "${DEVICE_BACKEND}" STREQUAL "hip")
    set(DEVICE_SRC ${DEVICE_SRC}
      ${CMAKE_BINARY_DIR}/codegen/GeneratedCode/gpulike_subroutine.cpp
      Features/Plasticity/Solver/DeviceAux/cudahip/PlasticityAux.cpp
      WavePropagation/Solver/LinearCK/DeviceAux/cudahip/KernelsAux.cpp
      Features/DynamicRupture/Solver/FrictionLaws/GpuImpl/BaseFrictionSolverCudaHip.cpp
      Features/SourceTerm/Solver/PointSourceClusterCudaHip.cpp)
  elseif ("${DEVICE_BACKEND}" STREQUAL "hipsycl" OR "${DEVICE_BACKEND}" STREQUAL "acpp" OR "${DEVICE_BACKEND}" STREQUAL "oneapi")
    set(DEVICE_SRC ${DEVICE_SRC}
          ${CMAKE_BINARY_DIR}/codegen/GeneratedCode/gpulike_subroutine.cpp
          Features/Plasticity/Solver/DeviceAux/sycl/PlasticityAux.cpp
          WavePropagation/Solver/LinearCK/DeviceAux/sycl/KernelsAux.cpp
          Features/DynamicRupture/Solver/FrictionLaws/GpuImpl/BaseFrictionSolverSycl.cpp
          Features/SourceTerm/Solver/PointSourceClusterSycl.cpp)
  endif()

  make_device_lib(seissol-device-lib "${DEVICE_SRC}")

  target_link_libraries(seissol-device-lib PRIVATE seissol-common-properties)

  target_compile_options(seissol-device-lib PRIVATE -fPIC)
  target_include_directories(seissol-lib PRIVATE ${DEVICE_INCLUDE_DIRS})

  if (USE_DEVICE_EXPERIMENTAL_EXPLICIT_KERNELS)
    target_compile_definitions(seissol-device-lib PRIVATE DEVICE_EXPERIMENTAL_EXPLICIT_KERNELS)
  endif()
endif()
