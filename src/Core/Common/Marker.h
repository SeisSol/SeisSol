// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_MARKER_H_
#define SEISSOL_SRC_CORE_COMMON_MARKER_H_

// host/device function markers

#if defined(__CUDACC__) || defined(__HIP__)
#define SEISSOL_DEVICE __device__
#define SEISSOL_HOST __host__
#else
#define SEISSOL_DEVICE
#define SEISSOL_HOST
#endif
#define SEISSOL_HOSTDEVICE SEISSOL_DEVICE SEISSOL_HOST

// For loops that are to be vectorized, which a call that remains in them prevents: a function that
// is inlined into every caller, however large, and one that everything it calls is inlined into.
#if defined(__GNUC__) || defined(__clang__)
#define SEISSOL_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define SEISSOL_ALWAYS_INLINE inline
#endif
#if (defined(__GNUC__) || defined(__clang__)) && !defined(__CUDACC__) && !defined(__HIP__)
#define SEISSOL_FLATTEN __attribute__((flatten))
#else
#define SEISSOL_FLATTEN
#endif

// unused for CPU-only builds
#ifdef ACL_DEVICE
#define SEISSOL_GPU_PARAM
#else
#define SEISSOL_GPU_PARAM [[maybe_unused]]
#endif

#endif // SEISSOL_SRC_CORE_COMMON_MARKER_H_
