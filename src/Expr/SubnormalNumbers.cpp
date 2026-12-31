// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/SubnormalNumbers.h"

#include <cstdint>

#ifdef __x86_64__
#include <xmmintrin.h>
#endif

namespace seissol::expr {

namespace {

#ifdef __x86_64__
// results (FTZ) and operands (DAZ) below the smallest normal number are zero
constexpr std::uint64_t Flushing = 0x8000U | 0x0040U;

std::uint64_t mode() { return _mm_getcsr(); }

void setMode(std::uint64_t mode) { _mm_setcsr(static_cast<unsigned int>(mode)); }
#elif defined(__aarch64__)
// FZ, for both
constexpr std::uint64_t Flushing = std::uint64_t{1} << 24U;

std::uint64_t mode() {
  std::uint64_t value = 0;
  asm volatile("mrs %0, fpcr" : "=r"(value));
  return value;
}

void setMode(std::uint64_t mode) { asm volatile("msr fpcr, %0" : : "r"(mode)); }
#else
// a processor that has no such mode, or none known here (interpreterFault() then finds it)
constexpr std::uint64_t Flushing = 0;

std::uint64_t mode() { return 0; }

void setMode(std::uint64_t /*mode*/) {}
#endif

} // namespace

// Not inline: a compiler does not know that the mode is part of what the operations around the
// change of it compute, but it does keep the values they read from memory behind a call.

SubnormalNumbers::SubnormalNumbers() {
  const std::uint64_t now = mode();
  flushing_ = now & Flushing;
  if (flushing_ != 0) {
    setMode(now & ~Flushing);
  }
}

SubnormalNumbers::~SubnormalNumbers() {
  if (flushing_ != 0) {
    setMode(mode() | flushing_);
  }
}

} // namespace seissol::expr
