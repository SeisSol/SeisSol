// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_MATHS_H_
#define SEISSOL_SRC_EXPR_MATHS_H_

// The functions of the maths library that the pointwise operations call (SEISSOL_EXPR_PW_LIST in
// Interp.h).
//
// The libraries round them differently: which of the two numbers next to the exact value comes out
// is left to them. Hence the interpreter and the kernels compiled for the processor call them at
// the same addresses, those in `functions`. A kernel is compiled when SeisSol runs, by a compiler
// that may bring another library than the one SeisSol is linked to (icpx has its own), or that may
// compute a call in another way (GCC and Clang make a quotient of pow(x, -1)): its text declares a
// pointer for each function it calls, and whoever loads it sets the pointers (RtcCpu.cpp).
//
// The other functions of the operations -- the square root, the fused multiply-add, the remainder,
// the absolute value and the roundings to whole numbers -- have one right result, which every
// library and every processor gives. A device has functions of its own.

/// The functions, each as the operation of the expression graph (Fn) that calls it and its name in
/// C, that of the version for double.
#define SEISSOL_EXPR_MATHS_LIST(UNARY, BINARY)                                                     \
  UNARY(Exp, exp)                                                                                  \
  UNARY(Log, log)                                                                                  \
  UNARY(Log2, log2)                                                                                \
  UNARY(Log10, log10)                                                                              \
  UNARY(Sin, sin)                                                                                  \
  UNARY(Cos, cos)                                                                                  \
  UNARY(Tan, tan)                                                                                  \
  UNARY(Asin, asin)                                                                                \
  UNARY(Acos, acos)                                                                                \
  UNARY(Atan, atan)                                                                                \
  UNARY(Sinh, sinh)                                                                                \
  UNARY(Cosh, cosh)                                                                                \
  UNARY(Tanh, tanh)                                                                                \
  UNARY(Asinh, asinh)                                                                              \
  UNARY(Acosh, acosh)                                                                              \
  UNARY(Atanh, atanh)                                                                              \
  UNARY(Erf, erf)                                                                                  \
  BINARY(Pow, pow)                                                                                 \
  BINARY(Atan2, atan2)

namespace seissol::expr::maths {

template <typename T>
using Unary = T (*)(T);
template <typename T>
using Binary = T (*)(T, T);

/// The functions of the maths library SeisSol is linked to, under their names in C.
struct Functions {
#define SEISSOL_EXPR_MATHS_UNARY(FN, NAME)                                                         \
  Unary<double> NAME;                                                                              \
  Unary<float> NAME##f;
#define SEISSOL_EXPR_MATHS_BINARY(FN, NAME)                                                        \
  Binary<double> NAME;                                                                             \
  Binary<float> NAME##f;
  SEISSOL_EXPR_MATHS_LIST(SEISSOL_EXPR_MATHS_UNARY, SEISSOL_EXPR_MATHS_BINARY)
#undef SEISSOL_EXPR_MATHS_UNARY
#undef SEISSOL_EXPR_MATHS_BINARY
};

/// Defined in a source file of its own, for no compiler to replace a call through it.
extern const Functions functions;

#define SEISSOL_EXPR_MATHS_UNARY(FN, NAME)                                                         \
  inline double NAME(double x) { return functions.NAME(x); }                                       \
  inline float NAME(float x) { return functions.NAME##f(x); }
#define SEISSOL_EXPR_MATHS_BINARY(FN, NAME)                                                        \
  inline double NAME(double x, double y) { return functions.NAME(x, y); }                          \
  inline float NAME(float x, float y) { return functions.NAME##f(x, y); }
SEISSOL_EXPR_MATHS_LIST(SEISSOL_EXPR_MATHS_UNARY, SEISSOL_EXPR_MATHS_BINARY)
#undef SEISSOL_EXPR_MATHS_UNARY
#undef SEISSOL_EXPR_MATHS_BINARY

} // namespace seissol::expr::maths

#endif // SEISSOL_SRC_EXPR_MATHS_H_
