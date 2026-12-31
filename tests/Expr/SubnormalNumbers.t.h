// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The scripts keep the numbers below the smallest normal one also in a program that takes them for
// zero (Expr/SubnormalNumbers.h).

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Interp.h"
#include "Expr/Program.h"
#include "Expr/SubnormalNumbers.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "TestHelper.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#ifdef __x86_64__
#include <xmmintrin.h>
#endif

namespace seissol::expr::test::subnormal {

#ifdef __x86_64__
constexpr bool CanFlush = true;
constexpr std::uint64_t Flushing = 0x8040;

inline std::uint64_t mode() { return _mm_getcsr(); }
inline void setMode(std::uint64_t mode) { _mm_setcsr(static_cast<unsigned int>(mode)); }
#elif defined(__aarch64__)
constexpr bool CanFlush = true;
constexpr std::uint64_t Flushing = std::uint64_t{1} << 24U;

inline std::uint64_t mode() {
  std::uint64_t mode = 0;
  asm volatile("mrs %0, fpcr" : "=r"(mode));
  return mode;
}
inline void setMode(std::uint64_t mode) { asm volatile("msr fpcr, %0" : : "r"(mode)); }
#else
constexpr bool CanFlush = false;
constexpr std::uint64_t Flushing = 0;

inline std::uint64_t mode() { return 0; }
inline void setMode(std::uint64_t /*mode*/) {}
#endif

/// Takes the subnormal numbers for zero in all threads, as a program that is linked with
/// -ffast-math does, or, with `flushing` false, keeps them in all; for as long as it lives.
class FlushingProgram {
  public:
  explicit FlushingProgram(bool flushing = true) : before_((mode() & Flushing) != 0) {
    set(flushing);
  }
  ~FlushingProgram() { set(before_); }
  FlushingProgram(const FlushingProgram&) = delete;
  FlushingProgram(FlushingProgram&&) = delete;
  FlushingProgram& operator=(const FlushingProgram&) = delete;
  FlushingProgram& operator=(FlushingProgram&&) = delete;

  private:
  static void set(bool flushing) {
    const auto change = [flushing] { setMode(flushing ? mode() | Flushing : mode() & ~Flushing); };
    // this thread outside of the region: LLVM's OpenMP restores its mode at the end of one
    change();
#pragma omp parallel
    change();
  }

  bool before_;
};

/// The bits of half of the smallest normal number, as this thread computes it: a comparison of the
/// number would take it for zero as well.
inline std::uint64_t halfOfLeast() {
  const volatile double least = std::numeric_limits<double>::min();
  const volatile double half = least * 0.5;
  const double value = half;
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}
constexpr std::uint64_t Half = std::uint64_t{1} << 51U;

TEST_SUITE("expr subnormal numbers") {
  TEST_CASE("the subnormal numbers are kept as long as it is asked for, and no longer") {
    if (!CanFlush) {
      return;
    }
    const FlushingProgram program;
    const std::uint64_t before = halfOfLeast();
    std::uint64_t within = 0;
    std::uint64_t nested = 0;
    std::uint64_t afterNested = 0;
    {
      const SubnormalNumbers subnormal;
      within = halfOfLeast();
      {
        const SubnormalNumbers another;
        nested = halfOfLeast();
      }
      afterNested = halfOfLeast();
    }
    const std::uint64_t after = halfOfLeast();
    CHECK(before == 0);
    CHECK(within == Half);
    CHECK(nested == Half);
    CHECK(afterNested == Half);
    CHECK(after == 0);
  }

  TEST_CASE("a program that takes them for zero evaluates a script as any other does") {
    // what the test itself computes and compares, whatever the program of the tests does
    const FlushingProgram keeping(false);
    // a state, a product and a quotient that are subnormal, and an operand that is
    const char* const script = "in x, y, small\nstate last = 0.0\nnext last = last + x * y\n"
                               "out before = last + x * y\nout product = x * y\n"
                               "out quotient = x / (1.0 / y)\nout operand = small * 1e30\n";
    constexpr std::size_t Points = 300;
    for (const bool single : {false, true}) {
      CAPTURE(single);
      const Program program = checks::typed(script, single ? ComputeType::F32 : ComputeType::F64);
      std::vector<double> x(Points);
      std::vector<double> small(Points);
      for (std::size_t p = 0; p < Points; ++p) {
        // 2^-126 and 2^-1022 are the smallest normal numbers
        const double factor = 1.0 + static_cast<double>(p) / Points;
        x[p] = (single ? 0x1p-70 : 0x1p-540) * factor;
        small[p] = (single ? 0x1p-130 : 0x1p-1030) * factor;
      }
      const std::vector<double> y(Points, single ? 0x1p-66 : 0x1p-500);
      reader::datafield::GridStore store;
      std::vector<std::vector<double>> expected;
      for (const bool flushing : {false, CanFlush}) {
        CAPTURE(flushing);
        for (const checks::Target& target : checks::hosts()) {
          CAPTURE(static_cast<int>(target.kind));
          CAPTURE(static_cast<int>(target.shape));
          checks::Evaluation evaluation(program, {x, y, small}, target, store);
          if (!evaluation.available()) {
            continue;
          }
          {
            const FlushingProgram other(flushing);
            // on this thread, and over the threads
            evaluation.run();
            evaluation.run(0, Points, true);
          }
          std::vector<std::vector<double>> given;
          given.reserve(program.outputs().size());
          for (std::size_t o = 0; o < program.outputs().size(); ++o) {
            given.push_back(evaluation.output(o));
          }
          if (expected.empty()) {
            expected = given;
          }
          std::size_t differing = 0;
          std::size_t zeros = 0;
          for (std::size_t o = 0; o < given.size(); ++o) {
            for (std::size_t p = 0; p < Points; ++p) {
              differing += unit_test::bitwiseEqual(given[o][p], expected[o][p]) ? 0 : 1;
              zeros += given[o][p] == 0.0 ? 1 : 0;
            }
          }
          CHECK(differing == 0);
          CHECK(zeros == 0);
        }
      }
    }
  }

  TEST_CASE("a device may give zero for a number below the smallest normal one, for no other") {
    const FlushingProgram keeping(false);
    constexpr std::size_t Points = 64;
    for (const bool single : {false, true}) {
      CAPTURE(single);
      const Program program =
          checks::typed("in x\nout u = 0.25 * x\n", single ? ComputeType::F32 : ComputeType::F64);
      const double least = single ? static_cast<double>(std::numeric_limits<float>::min())
                                  : std::numeric_limits<double>::min();
      CallPool pool;
      std::vector<double> x(Points);
      std::vector<double> given(Points);
      for (std::size_t p = 0; p < Points; ++p) {
        pool.points.push_back(p);
        pool.identities.push_back(p);
        // up to twice the smallest normal number, of either sign
        const double u = least * static_cast<double>(2 * p + 1) / Points;
        x[p] = 4.0 * (p % 3 == 0 ? -u : u);
        given[p] = u < least ? 0.0 : 0.25 * x[p];
      }
      reader::datafield::GridStore store;
      const auto deviating = [&] {
        const auto found =
            compareValues(program, store, pool, x, given, BackendKind::RtcCuda, false);
        REQUIRE(found.has_value());
        return found->deviating;
      };
      CHECK(deviating() == 0);
      {
        const FlushingProgram other(CanFlush);
        CHECK(deviating() == 0);
      }
      given[Points - 1] = 0.0;
      CHECK(deviating() == 1);
    }
  }

  TEST_CASE("the self-test of the interpreter passes in a program that takes them for zero") {
    const FlushingProgram program;
    CHECK(interpreterFault().empty());
  }
}

} // namespace seissol::expr::test::subnormal
