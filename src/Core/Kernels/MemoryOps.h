// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_KERNELS_MEMORYOPS_H_
#define SEISSOL_SRC_CORE_KERNELS_MEMORYOPS_H_

#include "Alignment.h"

#ifdef __AVX512F__

#include <immintrin.h>

#define DMO_ALIGNMENT 64
#define DMO_INCREMENT64 8
#define DMO_STREAM64(IN, OUT) _mm512_stream_pd(OUT, _mm512_load_pd(IN));

#define DMO_INCREMENT32 16
#define DMO_STREAM32(IN, OUT) _mm512_stream_ps(OUT, _mm512_load_ps(IN));

#elif defined(__MIC__)

#include <immintrin.h>

#define DMO_ALIGNMENT 64
#define DMO_INCREMENT64 8
#define DMO_STREAM64(IN, OUT) _mm512_storenrngo_pd(OUT, _mm512_load_pd(IN));

#define DMO_INCREMENT32 16
#define DMO_STREAM32(IN, OUT) _mm512_storenrngo_ps(OUT, _mm512_load_ps(IN));

#elif defined(__AVX__)

#include <immintrin.h>

#define DMO_ALIGNMENT 32
#define DMO_INCREMENT64 4
#define DMO_STREAM64(IN, OUT) _mm256_stream_pd(OUT, _mm256_load_pd(IN));

#define DMO_INCREMENT32 8
#define DMO_STREAM32(IN, OUT) _mm256_stream_ps(OUT, _mm256_load_ps(IN));

#elif defined(__SSE3__)

#include <immintrin.h>

#define DMO_ALIGNMENT 16
#define DMO_INCREMENT64 2
#define DMO_STREAM64(IN, OUT) _mm_stream_pd(OUT, _mm_load_pd(IN));

#define DMO_INCREMENT32 4
#define DMO_STREAM32(IN, OUT) _mm_stream_ps(OUT, _mm_load_ps(IN));

#elif defined(__ARM_FEATURE_SVE)

#include <arm_sve.h>

#define DMO_ALIGNMENT 1
#define DMO_INCREMENT64 svcntd()
#define DMO_STREAM64(IN, OUT) svstnt1_f64(svptrue_b64(), OUT, svld1_f64(svptrue_b64(), IN));

#define DMO_INCREMENT32 svcntw()
#define DMO_STREAM32(IN, OUT) svstnt1_f32(svptrue_b32(), OUT, svld1_f32(svptrue_b32(), IN));

#elif defined(__aarch64__)
// cf. https://stackoverflow.com/a/61248308

#define DMO_ALIGNMENT 1
#define DMO_INCREMENT64 2
#define DMO_STREAM64(IN, OUT)                                                                      \
  uint64_t v1 = *(reinterpret_cast<const uint64_t*>(IN));                                          \
  uint64_t v2 = *(reinterpret_cast<const uint64_t*>(IN) + 1);                                      \
  asm volatile(                                                                                    \
      "stnp %[IN1],%[IN2],[%[OUTaddr]]" ::[IN1] "r"(v1), [IN2] "r"(v2), [OUTaddr] "r"(OUT)         \
      :);

#define DMO_INCREMENT32 4
#define DMO_STREAM32(IN, OUT)                                                                      \
  uint64_t v1 = *(reinterpret_cast<const uint64_t*>(IN));                                          \
  uint64_t v2 = *(reinterpret_cast<const uint64_t*>(IN) + 1);                                      \
  asm volatile(                                                                                    \
      "stnp %[IN1],%[IN2],[%[OUTaddr]]" ::[IN1] "r"(v1), [IN2] "r"(v2), [OUTaddr] "r"(OUT)         \
      :);

#else

#define DMO_ALIGNMENT 1
#define DMO_INCREMENT64 1
#define DMO_STREAM64(IN, OUT) *(OUT) = *(IN);
#define DMO_INCREMENT32 1
#define DMO_STREAM32(IN, OUT) *(OUT) = *(IN);

#endif

#include <algorithm>
#include <cassert>

namespace seissol::kernels {

/**
 * Whether the non-temporal stores of the instruction set can be used: their addresses have to be
 * aligned to DMO_ALIGNMENT, but the buffers are only guaranteed to be aligned to the memory
 * alignment, and tensors packed into one buffer to the vector size -- which is lower than the
 * width of the vector registers e.g. for fused simulations (see process_users_input.cmake).
 */
constexpr bool StreamStoreAligned = std::min(Alignment, Vectorsize) >= DMO_ALIGNMENT;

/** Copies x to y, with a non-temporal hint for the stores where StreamStoreAligned allows it.
 *
 * Then, both have to be aligned to DMO_ALIGNMENT bytes, and get copied in whole vector registers
 * (of DMO_INCREMENT32 or DMO_INCREMENT64 reals).
 *
 * @param numberOfReals The size of x and y, a multiple of the size of such a register.
 * @param x Where to copy from.
 * @param y Where to copy to.
 */
template <typename T>
inline void streamstore(std::size_t numberOfReals, const T* x, T* y);

template <>
inline void streamstore<float>(std::size_t numberOfReals, const float* x, float* y) {
  if constexpr (StreamStoreAligned) {
    assert(numberOfReals % DMO_INCREMENT32 == 0);

    for (std::size_t i = 0; i < numberOfReals; i += DMO_INCREMENT32) {
      DMO_STREAM32(&x[i], &y[i])
    }
  } else {
    std::copy_n(x, numberOfReals, y);
  }
}

template <>
inline void streamstore<double>(std::size_t numberOfReals, const double* x, double* y) {
  if constexpr (StreamStoreAligned) {
    assert(numberOfReals % DMO_INCREMENT64 == 0);

    for (std::size_t i = 0; i < numberOfReals; i += DMO_INCREMENT64) {
      DMO_STREAM64(&x[i], &y[i])
    }
  } else {
    std::copy_n(x, numberOfReals, y);
  }
}
} // namespace seissol::kernels

#endif // SEISSOL_SRC_CORE_KERNELS_MEMORYOPS_H_
