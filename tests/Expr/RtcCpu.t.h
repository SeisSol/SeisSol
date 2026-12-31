// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Bits.h"
#include "Common/Concat.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Codegen.h"
#include "Expr/Lower.h"
#include "Expr/RtcCpu.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test {

namespace rtccputest {

namespace df = reader::datafield;
using reader::scripting::DataTable;
using reader::scripting::Direction;

/// Deliberately not "nice" values. Zero, both signed zeros, the subnormal end
/// and the overflow end are where an emitted expression and an interpreted one
/// stop agreeing -- a ladder of 0.5, 1.0, 2.0 would pass for almost any bug.
const std::vector<double> Ladder = {
    -1e6, -1e3, -7.5, -1.0, -1e-3, -0.0, 0.0, 1e-3, 0.5, 1.0, 2.0, 3.7, 1e3, 1e6};

/// Evaluate `source` on both backends and return true when every output is
/// bitwise equal. `compiled` reports whether the RTC backend was actually used;
/// on a machine with no usable C++ compiler it falls back, and a test that
/// silently passed on the interpreter twice would be worthless.
inline bool agreesBitwise(const std::string& source, bool& compiled) {
  const Program program = compileSderivModule(source);
  const std::size_t numPoints = Ladder.size();

  std::vector<double> x(numPoints);
  std::vector<double> y(numPoints);
  std::vector<double> z(numPoints);
  std::vector<double> t(numPoints);
  for (std::size_t i = 0; i < numPoints; ++i) {
    x[i] = Ladder[i];
    y[i] = Ladder[(i + 3) % numPoints];
    z[i] = Ladder[(i + 7) % numPoints];
    t[i] = Ladder[(i + 5) % numPoints];
  }

  const std::size_t outputs = program.outputs().size();
  std::vector<double> interpreted(outputs * numPoints, -1.0);
  std::vector<double> emitted(outputs * numPoints, -1.0);

  const auto evaluate = [&](std::vector<double>& out, BackendKind preferred) {
    DataTable table(numPoints);
    table.bindViewConst<double>("x", Direction::In, x.data());
    table.bindViewConst<double>("y", Direction::In, y.data());
    table.bindViewConst<double>("z", Direction::In, z.data());
    table.bindViewConst<double>("t", Direction::In, t.data());
    for (std::size_t i = 0; i < outputs; ++i) {
      table.bindView<double>(program.outputs()[i].name, Direction::Out, &out[i * numPoints]);
    }
    Binding binding = Binding::bind(program, table);
    df::GridStore store;
    BackendOptions options;
    options.preferred = preferred;
    const auto kernel = makeKernel(program, binding, store, options);
    kernel->precompute(table);
    kernel->run(table);
    return kernel->kind();
  };

  evaluate(interpreted, BackendKind::Interpreter);
  compiled = evaluate(emitted, BackendKind::RtcCpu) == BackendKind::RtcCpu;

  // memcmp rather than ==, so NaN counts as equal to NaN and -0.0 does NOT
  // count as equal to 0.0. Both distinctions matter: a sign-of-zero difference
  // is a real divergence that == would hide.
  return std::memcmp(interpreted.data(), emitted.data(), interpreted.size() * sizeof(double)) == 0;
}

} // namespace rtccputest

using namespace rtccputest;

TEST_SUITE("ExprRtcCpu") {

  // These need no compiler and so run everywhere.

  TEST_CASE("the emitted source turns transients into locals, not slots") {
    const Program program = compileSderivModule("in x, y\nout def u = sqrt(x*x + y*y)\n");
    const std::string source = emitCpuSource(program, lower(program));

    CHECK(source.find("seissol_expr_run") != std::string::npos);
    CHECK(source.find("for (unsigned long l = 0") != std::string::npos);
    // The whole reason this is faster than the interpreter: the values live in
    // locals the vectoriser can see through, not in a scratch array.
    CHECK(source.find("double s0") != std::string::npos);
    CHECK(source.find("std::sqrt") != std::string::npos);
  }

  TEST_CASE("substitution is token aware") {
    // maths::exp contains an `x`. A plain string replace of the operand
    // placeholder would corrupt the function name into something that still
    // compiles for some operand names and computes nonsense.
    const Program program = compileSderivModule("in x\nout def u = exp(x)\n");
    const std::string source = emitCpuSource(program, lower(program));
    CHECK(source.find("maths::exp(s") != std::string::npos);
  }

  TEST_CASE("a kernel calls the maths functions of the interpreter, by the pointers it declares") {
    const Program program = compileSderivModule("in x, y\nout def u = exp(x) + atan2(x, y)\n");
    const std::string source = emitCpuSource(program, lower(program));
    // for both types of each it calls, and for no other
    for (const char* pointer : {"double (*seissol_expr_exp)(double)",
                                "float (*seissol_expr_expf)(float)",
                                "double (*seissol_expr_atan2)(double, double)",
                                "float (*seissol_expr_atan2f)(float, float)"}) {
      CAPTURE(pointer);
      CHECK(source.find(pointer) != std::string::npos);
    }
    CHECK(source.find("(*seissol_expr_log)") == std::string::npos);
    CHECK(source.find("std::exp") == std::string::npos);
  }

  TEST_CASE("a power gives the same bits on every host backend, and a square is the product") {
    // GCC and Clang compute pow(x, 2) as x * x and pow(x, -1) as 1 / x, which are not the bits of
    // the maths library at one value in a thousand
    constexpr std::size_t Points = 20000;
    std::vector<double> x(Points);
    for (std::size_t i = 0; i < Points; ++i) {
      x[i] = 0.1 + 8.9 * std::fmod(0.6180339887498949 * static_cast<double>(i), 1.0);
    }
    for (const ComputeType type : {ComputeType::F64, ComputeType::F32}) {
      CAPTURE(type == ComputeType::F64);
      Program program = compileSderivModule("in x\nout square = x ** 2\nout inverse = x ** -1\n"
                                            "out cube = x ** 3\nout product = x * x\n");
      program.setComputeType(type);
      const std::size_t outputs = program.outputs().size();
      std::vector<std::vector<double>> given;
      for (const checks::Target& target : checks::hosts()) {
        CAPTURE(static_cast<int>(target.kind));
        CAPTURE(static_cast<int>(target.shape));
        df::GridStore store;
        checks::Evaluation evaluation(program, {x}, target, store);
        if (!evaluation.available()) {
          continue;
        }
        CHECK(evaluation.run().empty());
        std::vector<double> values;
        for (std::size_t o = 0; o < outputs; ++o) {
          const auto& column = evaluation.output(o);
          values.insert(values.end(), column.begin(), column.end());
        }
        CHECK(std::equal(
            values.begin(), values.begin() + Points, values.begin() + (outputs - 1) * Points));
        given.push_back(std::move(values));
        CHECK(given.back() == given.front());
      }
    }
  }

  TEST_CASE("constants keep every bit") {
    // %.17g, not std::to_string: the latter truncates at six decimals, which
    // would quietly emit a different program than the one that was lowered.
    const Program program = compileSderivModule("in x\nout def u = x * 0.1234567890123456789\n");
    const std::string source = emitCpuSource(program, lower(program));
    CHECK(source.find("0.12345678901234568") != std::string::npos);
  }

  TEST_CASE("the first call of a compiled kernel is compared with the interpreter") {
    // x * y + z, at x = 1 + 2^-27, y = 1 - 2^-27, z = -1: rounded on its own, the product is 1 and
    // the sum 0; contracted into a fused multiply-add, the sum is -2^-54
    const Program program = compileSderivModule("in x, y, z\nout def u = x * y + z\n");
    std::vector<double> x = {1.0 + std::ldexp(1.0, -27), 2.0};
    std::vector<double> y = {1.0 - std::ldexp(1.0, -27), 3.0};
    std::vector<double> z = {-1.0, 1.0};
    std::vector<double> u(2, 0.0);
    reader::scripting::DataTable table(2);
    table.bindViewConst<double>("x", reader::scripting::Direction::In, x.data());
    table.bindViewConst<double>("y", reader::scripting::Direction::In, y.data());
    table.bindViewConst<double>("z", reader::scripting::Direction::In, z.data());
    table.bindView<double>("u", reader::scripting::Direction::Out, u.data());
    auto binding = Binding::bind(program, table);
    df::GridStore store;
    BackendOptions options;
    options.quiet = true;
    options.preferred = BackendKind::RtcCpu;

    // with the flags of SeisSol, the same bits, which the check finds at its first call
    {
      const auto kernel = makeKernel(program, binding, store, options);
      if (kernel->kind() != BackendKind::RtcCpu) {
        WARN_MESSAGE(false, "no usable C++ compiler; the compiled CPU backend was not run");
        return;
      }
      kernel->precompute(table);
      kernel->run(table);
      const auto comparison = compareWithInterpreter(program, binding, store, &table, nullptr);
      REQUIRE(comparison.has_value());
      CHECK(comparison.value().points.size() == 2);
      CHECK(comparison.value().deviating == 0);
      CHECK(u[0] == 0.0);
      REQUIRE(comparison.value().inputs.size() == 6);
      CHECK(comparison.value().interpreter[1] == 7.0);
    }

    // a kernel compiled with contraction deviates, and the check says where; compilers for x86 have
    // to be told that the processor has the instruction
#ifdef __x86_64__
    const std::string flags = "-O2 -ffp-contract=fast -march=native";
#else
    const std::string flags = "-O2 -ffp-contract=fast";
#endif
    {
      const unit_test::ScopedEnvironment contracting("SEISSOL_EXPR_CXXFLAGS", flags);
      const unit_test::ScopedEnvironment warning("SEISSOL_EXPR_CHECK", "warn");
      const auto contracted = makeKernel(program, binding, store, options);
      contracted->precompute(table);
      contracted->run(table);
    }
    const auto comparison = compareWithInterpreter(program, binding, store, &table, nullptr);
    REQUIRE(comparison.has_value());
    if (u[0] == 0.0) {
      WARN_MESSAGE(false, "the compiler did not contract; the check had nothing to find");
      return;
    }
    CHECK(comparison.value().deviating == 1);
    CHECK(comparison.value().worst.find("`u` at point 0") != std::string::npos);

    // against the perturbed reference, as a GPU is checked, whose evaluations contract as well, the
    // contraction is within the tolerance; a value beyond it is not
    const auto tolerant = compareWithInterpreter(program, binding, store, &table, nullptr, true);
    REQUIRE(tolerant.has_value());
    CHECK(tolerant.value().perturbed);
    CHECK(tolerant.value().deviating == 0);
    CHECK(tolerant.value().tolerance[0] == std::ldexp(1.0, -53));
    CHECK(tolerant.value().worstRatio == 0.5);
    CHECK(tolerant.value().unstable.empty());
    u[0] = 1e-10;
    const auto beyond = compareWithInterpreter(program, binding, store, &table, nullptr, true);
    REQUIRE(beyond.has_value());
    CHECK(beyond.value().deviating == 1);
    CHECK(beyond.value().worstRatio > 1.0);
  }

  TEST_CASE("values read back from a device are compared with the perturbed reference") {
    // a GPU contracts x * y + z: within the tolerance; a value further off is not
    const Program program = compileSderivModule("in x, y, z\nout def u = x * y + z\n");
    CallPool pool;
    pool.points = {3, 7};
    pool.identities = {3, 7};
    // x of both points, then y, then z
    const std::vector<double> inputs = {
        1.0 + std::ldexp(1.0, -27), 2.0, 1.0 - std::ldexp(1.0, -27), 3.0, -1.0, 1.0};
    df::GridStore store;
    const auto contracted = compareValues(
        program, store, pool, inputs, {-std::ldexp(1.0, -54), 7.0}, BackendKind::RtcCuda, false);
    REQUIRE(contracted.has_value());
    CHECK(contracted.value().deviating == 0);
    CHECK(contracted.value().interpreter == std::vector<double>{0.0, 7.0});
    const auto off =
        compareValues(program, store, pool, inputs, {0.0, 7.5}, BackendKind::RtcCuda, false);
    REQUIRE(off.has_value());
    CHECK(off.value().deviating == 1);
    CHECK(off.value().worst.find("`u` at point 7") != std::string::npos);
    // of a kernel that computes as written, the contraction deviates
    const auto exact = compareValues(
        program, store, pool, inputs, {-std::ldexp(1.0, -54), 7.0}, BackendKind::RtcCuda, true);
    REQUIRE(exact.has_value());
    CHECK(exact.value().deviating == 1);
  }

  TEST_CASE("values that a device stores in binary32 are compared as stored") {
    const Program program = compileSderivModule("in x\nout def u = x / 3.0\n");
    CallPool pool;
    pool.points = {3, 7};
    pool.identities = {3, 7};
    const std::vector<double> inputs = {1.0, 2.0};
    df::GridStore store;
    const auto compared = [&](double first, double second, bool narrow) {
      const std::vector<reader::scripting::DataType> stored(narrow ? 1 : 0,
                                                            reader::scripting::DataType::F32);
      const auto found = compareValues(
          program, store, pool, inputs, {first, second}, BackendKind::RtcCuda, false, stored);
      REQUIRE(found.has_value());
      // recorded as computed
      CHECK(found->interpreter == std::vector<double>{1.0 / 3.0, 2.0 / 3.0});
      return *found;
    };
    const auto rounded = [](double value, int up) {
      auto single = static_cast<float>(value);
      for (int i = 0; i < up; ++i) {
        single = std::nextafter(single, 10.0F);
      }
      return static_cast<double>(single);
    };
    CHECK(compared(1.0 / 3.0, 2.0 / 3.0, false).deviating == 0);
    CHECK(compared(rounded(1.0 / 3.0, 0), rounded(2.0 / 3.0, 0), false).deviating == 2);
    CHECK(compared(rounded(1.0 / 3.0, 0), rounded(2.0 / 3.0, 0), true).deviating == 0);
    // two values that differ by hardly anything may round apart, by one step of binary32
    CHECK(compared(rounded(1.0 / 3.0, 1), rounded(2.0 / 3.0, 0), true).deviating == 0);
    CHECK(compared(rounded(1.0 / 3.0, 2), rounded(2.0 / 3.0, 0), true).deviating == 1);

    // a zero of the other sign is no deviation
    const auto zero = compareValues(compileSderivModule("in x\nout def u = x - x\n"),
                                    store,
                                    pool,
                                    inputs,
                                    {-0.0, 0.0},
                                    BackendKind::RtcCuda,
                                    false);
    REQUIRE(zero.has_value());
    CHECK(zero.value().deviating == 0);
    CHECK(zero.value().worstRatio == 0.0);
  }

  TEST_CASE("a division through OpenCL is not rounded correctly in binary32, and may deviate so") {
    Program program = loadCore("#!sderiv 1\nin x, y\nout u = x / y\nout v = sqrt(x)\n", "");
    program.setComputeType(ComputeType::F32);
    constexpr std::size_t Points = 64;
    CallPool pool;
    std::vector<double> inputs(2 * Points);
    std::vector<double> values(2 * Points);
    // each off by 2 ulp, one up, one down
    const auto off = [](float value, float toward) {
      return static_cast<double>(std::nextafter(std::nextafter(value, toward), toward));
    };
    for (std::size_t k = 0; k < Points; ++k) {
      pool.points.push_back(k);
      pool.identities.push_back(k);
      const float x = 1.0F + static_cast<float>(k) / 7.0F;
      const float y = 3.0F + static_cast<float>(k % 5);
      inputs[k] = x;
      inputs[Points + k] = y;
      values[k] = off(x / y, 100.0F);
      values[Points + k] = off(std::sqrt(x), 0.0F);
    }
    df::GridStore store;
    const auto deviating = [&](BackendKind kind, bool strict) {
      const auto found = compareValues(program, store, pool, inputs, values, kind, strict);
      REQUIRE(found.has_value());
      return found->deviating;
    };
    CHECK(deviating(BackendKind::RtcOpenCl, false) == 0);
    CHECK(deviating(BackendKind::RtcOpenCl, true) == 2 * Points);
    CHECK(deviating(BackendKind::RtcCuda, false) == 2 * Points);
  }

  TEST_CASE("a function through OpenCL may be off in binary32 by what OpenCL C allows it") {
    // pow by 16 ulp, sin by 4 as with any other library; each value is off by 12
    constexpr std::size_t Points = 64;
    const auto deviating = [&](ComputeType type, BackendKind kind, bool strict) {
      Program program = loadCore("#!sderiv 1\nin x, y\nout u = pow(x, y)\nout v = sin(x)\n", "");
      program.setComputeType(type);
      CallPool pool;
      std::vector<double> inputs(2 * Points);
      std::vector<double> values(2 * Points);
      const auto off = [&](double value) {
        for (int step = 0; step < 12; ++step) {
          value = type == ComputeType::F32
                      ? static_cast<double>(std::nextafter(static_cast<float>(value), 100.0F))
                      : std::nextafter(value, 100.0);
        }
        return value;
      };
      for (std::size_t k = 0; k < Points; ++k) {
        pool.points.push_back(k);
        pool.identities.push_back(k);
        const double x = 0.25 + static_cast<double>(k) / 128.0;
        const double y = 2.5 + static_cast<double>(k % 5);
        inputs[k] = x;
        inputs[Points + k] = y;
        const auto x32 = static_cast<float>(x);
        const auto y32 = static_cast<float>(y);
        const bool single = type == ComputeType::F32;
        values[k] = off(single ? std::pow(x32, y32) : std::pow(x, y));
        values[Points + k] = off(single ? std::sin(x32) : std::sin(x));
      }
      df::GridStore store;
      const auto found = compareValues(program, store, pool, inputs, values, kind, strict);
      REQUIRE(found.has_value());
      return found->deviating;
    };
    CHECK(deviating(ComputeType::F32, BackendKind::RtcOpenCl, false) == Points);
    CHECK(deviating(ComputeType::F32, BackendKind::RtcOpenCl, true) == Points);
    CHECK(deviating(ComputeType::F32, BackendKind::RtcCuda, false) == 2 * Points);
    CHECK(deviating(ComputeType::F64, BackendKind::RtcOpenCl, false) == 2 * Points);
  }

  TEST_CASE("a program with a grid lookup compiles and samples as the interpreter does") {
    // written out (expandLookups()): the compiled kernel reads the grid through its descriptor, in
    // both shapes, at points inside the grid and far beyond it
    const Program program = compileSderivModule(
        "in x, y, z\n"
        "dataset m (kind = \"asagi\", path = \"ramp.nc\", components = (\"a\", \"b\"), "
        "interpolation "
        "= \"linear\")\n"
        "out def u = m.b(x, y, z) * 0.5 + m.a(z, x, y)\nout def v = m.a(x, y, z)\n");
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    for (std::size_t i = 0; i < Ladder.size(); ++i) {
      x.push_back(Ladder[i]);
      y.push_back(3.25 + 0.37 * static_cast<double>(i));
      z.push_back(7.0 - 0.61 * static_cast<double>(i));
    }
    const std::size_t numPoints = x.size();
    const auto evaluate = [&](BackendKind backend, KernelShape shape, std::vector<double>& out) {
      out.assign(2 * numPoints, -1.0);
      DataTable table(numPoints);
      table.bindViewConst<double>("x", Direction::In, x.data());
      table.bindViewConst<double>("y", Direction::In, y.data());
      table.bindViewConst<double>("z", Direction::In, z.data());
      table.bindView<double>("u", Direction::Out, out.data());
      table.bindView<double>("v", Direction::Out, out.data() + numPoints);
      Binding binding = Binding::bind(program, table);
      df::GridStore store;
      const std::size_t id = store.intern(program.grids()[0]);
      store.injectForTesting(id, std::make_unique<LinearRampGrid>());
      BackendOptions options;
      options.preferred = backend;
      options.shape = shape;
      options.quiet = true;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      kernel->run(table);
      return kernel->kind();
    };
    std::vector<double> interpreted;
    evaluate(BackendKind::Interpreter, KernelShape::Auto, interpreted);
    for (std::size_t p = 0; p < numPoints; ++p) {
      // a ramp, which linear interpolation reproduces where the point is inside
      const auto inside = [](double c) { return c >= 0.0 && c <= 7.0; };
      if (inside(x[p]) && inside(y[p]) && inside(z[p])) {
        CHECK(interpreted[numPoints + p] ==
              doctest::Approx(LinearRampGrid::valueAt(x[p], y[p], z[p])).epsilon(1e-12));
      }
    }
    for (const auto shape : {KernelShape::Point, KernelShape::Tile}) {
      CAPTURE(static_cast<int>(shape));
      std::vector<double> compiled;
      if (evaluate(BackendKind::RtcCpu, shape, compiled) != BackendKind::RtcCpu) {
        WARN_MESSAGE(false, "no usable C++ compiler; the RTC backend fell back");
        return;
      }
      CHECK(std::memcmp(interpreted.data(), compiled.data(), interpreted.size() * sizeof(double)) ==
            0);
    }
  }

  // These need a working C++ compiler. Where there is none the backend falls
  // back and the case reports that rather than passing vacuously.

  TEST_CASE("the compiled kernel is bitwise identical to the interpreter") {
    bool compiled = false;
    const std::vector<std::pair<const char*, const char*>> programs = {
        {"arithmetic and powers", "in x, y, z, t\nout def u = (x*y - z)/(t*t + 1.0) + x**3.0\n"},
        {"roots, exp and logs",
         "in x\n"
         "def a = abs(x) + 1.0\nout def u = sqrt(a) + exp(0.0-a) + log(a) + log2(a) + log10(a)\n"},
        {"trigonometry", "in x, y, z, t\nout def u = sin(x)+cos(y)+tan(z)+atan(t)+atan2(x,y)\n"},
        {"hyperbolics", "in x, y, z, t\nout def u = sinh(x/1e3)+cosh(y/1e3)+tanh(z)+erf(t)\n"},
        {"rounding and sign",
         "in x, y, z, t\nout def u = floor(x)+ceil(y)+round(z)+sign(t)+abs(x)\n"},
        {"min, max, mod", "in x, y, z, t\nout def u = min(x,y)+max(z,t)+mod(x, 3.0)\n"},
        {"comparisons and select",
         "in x, y, z, t\n"
         "out def u = select(land(lt(x,y), ge(z,t)), x, y) + select(lnot(eq(x,y)), 1.0, 2.0)\n"},
        {"several outputs",
         "in x, y, z, t\n"
         "def a = x*x+y*y\nout def u = a\nout def v = a-z\nout def w = a*t\n"},
        {"a shared subexpression",
         "in x\ndef a = sqrt(abs(x))\nout def u = a+a*a\nout def v = a*a*a\n"},
        {"a negative zero and the infinities as constants",
         "in x, y\n"
         "out def u = x * -0.0\nout def v = select(lt(x, y), inf, -inf) + y\n"},
        {"percentiles",
         "in x, y, z, t\n"
         "out def u = median(x, y, z, t) + percentile(30, [x, y, z, t, 2.0 * x])\n"
         "out def v = percentile(min(abs(x), 10.0) * 10.0, y, z, -z, 0.0, -0.0)\n"},
    };

    for (const auto& program : programs) {
      // (a structured binding cannot be captured where OpenMP is enabled)
      const char* const label = program.first;
      const char* const source = program.second;
      CAPTURE(label);
      const bool same = agreesBitwise(source, compiled);
      if (!compiled) {
        WARN_MESSAGE(compiled, "no usable C++ compiler; the RTC backend fell back");
        break;
      }
      CHECK(same);
    }
  }

  TEST_CASE("min and max give the number, and of two equal values the first") {
    // C leaves open which zero fmax(0, -0) is, and compilers differ there: the values here do not
    // depend on the one that compiled the interpreter or the kernel
    constexpr double Inf = std::numeric_limits<double>::infinity();
    constexpr double Nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> values = {0.0, -0.0, 1.5, -2.5, Inf, -Inf, Nan};
    const std::size_t numPoints = values.size() * values.size();
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> expected(2 * numPoints);
    for (const double first : values) {
      for (const double second : values) {
        const std::size_t p = x.size();
        const bool onlyFirst = std::isnan(second);
        expected[p] = std::isnan(first) || (!onlyFirst && second < first) ? second : first;
        expected[numPoints + p] =
            std::isnan(first) || (!onlyFirst && first < second) ? second : first;
        x.push_back(first);
        y.push_back(second);
      }
    }
    for (const auto computeType : {ComputeType::F64, ComputeType::F32}) {
      Program program =
          loadCore("#!sderiv 1\nin x, y\nout least = min(x, y)\nout most = max(x, y)\n", "");
      program.setComputeType(computeType);
      for (const auto shape : {KernelShape::Auto, KernelShape::Point, KernelShape::Tile}) {
        CAPTURE(static_cast<int>(computeType));
        CAPTURE(static_cast<int>(shape));
        std::vector<double> given(2 * numPoints, 7.0);
        DataTable table(numPoints);
        table.bindViewConst<double>("x", Direction::In, x.data());
        table.bindViewConst<double>("y", Direction::In, y.data());
        table.bindView<double>("least", Direction::Out, given.data());
        table.bindView<double>("most", Direction::Out, given.data() + numPoints);
        Binding binding = Binding::bind(program, table);
        df::GridStore store;
        BackendOptions options;
        // the interpreter, then the kernel in both shapes
        options.preferred =
            shape == KernelShape::Auto ? BackendKind::Interpreter : BackendKind::RtcCpu;
        options.shape = shape;
        options.quiet = true;
        const auto kernel = makeKernel(program, binding, store, options);
        if (kernel->kind() != options.preferred) {
          WARN_MESSAGE(false, "no usable C++ compiler; the compiled CPU backend was not run");
          return;
        }
        kernel->precompute(table);
        kernel->run(table);
        for (std::size_t k = 0; k < given.size(); ++k) {
          CAPTURE(x[k % numPoints]);
          CAPTURE(y[k % numPoints]);
          CAPTURE(given[k]);
          CHECK((unit_test::bitwiseEqual(given[k], expected[k]) ||
                 (std::isnan(given[k]) && std::isnan(expected[k]))));
        }
      }
    }
  }

  TEST_CASE("run(KernelArgs) and run(table) agree on the compiled backend too") {
    const Program program = compileSderivModule(
        "in x, y, z\n"
        "def a = x*x + y*y\nout def u = a + z\nout def v = a - z\nout def w = a*z\n");
    constexpr std::size_t Nodes = 9;

    std::vector<double> face(3 * Nodes);
    std::vector<double> out(3 * Nodes, -1.0);
    for (std::size_t i = 0; i < face.size(); ++i) {
      face[i] = 0.1 * static_cast<double>(i + 1);
    }

    DataTable table(Nodes);
    table.bindViewConst<double>("x", Direction::In, face.data(), 3, 0);
    table.bindViewConst<double>("y", Direction::In, face.data(), 3, 1);
    table.bindViewConst<double>("z", Direction::In, face.data(), 3, 2);
    table.bindView<double>("u", Direction::Out, out.data(), 3, 0);
    table.bindView<double>("v", Direction::Out, out.data(), 3, 1);
    table.bindView<double>("w", Direction::Out, out.data(), 3, 2);

    Binding binding = Binding::bind(program, table);
    df::GridStore store;
    BackendOptions options;
    options.preferred = BackendKind::RtcCpu;
    const auto kernel = makeKernel(program, binding, store, options);
    kernel->precompute(table);
    kernel->run(table);
    const std::vector<double> reference = out;

    KernelArgs args{};
    const void* inputs[3] = {face.data(), face.data(), face.data()};
    const std::array<void*, 3> outputs = {out.data(), out.data(), out.data()};
    args.inputs = inputs;
    args.inputCount = 3;
    args.outputs = outputs.data();
    args.outputCount = 3;

    // One point per call: the shape EasiBoundary::query needs, and it must not
    // be a second numerical path.
    std::ranges::fill(out, -1.0);
    for (std::size_t n = 0; n < Nodes; ++n) {
      args.first = n;
      args.count = 1;
      kernel->run(args);
    }
    for (std::size_t i = 0; i < out.size(); ++i) {
      CHECK(out[i] == reference[i]);
    }
  }

  TEST_CASE("two kernels for one program share the compiled artifact") {
    const Program program = compileSderivModule("in x\nout def u = x * 17.0 + 1.0\n");
    std::vector<double> x = {1.0, 2.0};
    std::vector<double> out(2, 0.0);

    DataTable table(2);
    table.bindViewConst<double>("x", Direction::In, x.data());
    table.bindView<double>("u", Direction::Out, out.data());

    df::GridStore store;
    BackendOptions options;
    options.preferred = BackendKind::RtcCpu;

    Binding first = Binding::bind(program, table);
    const auto a = makeKernel(program, first, store, options);
    const std::size_t afterFirst = rtcCpuCacheSize();

    Binding second = Binding::bind(program, table);
    const auto b = makeKernel(program, second, store, options);
    // Same program, same options, same flags: compiling it twice would be pure
    // waste, and the fingerprint exists to notice.
    CHECK(rtcCpuCacheSize() == afterFirst);
    CHECK(a->kind() == b->kind());
  }

  TEST_CASE("a deep program takes the shape of a tile, with the bits of the interpreter") {
    // Newton iterations, unrolled: a chain of dependent operations, one of them through the maths
    // library, which keeps the loop over the points from being vectorized
    std::string source = "in x, y\ndef v0 = 1.0 + x * x\ndef w0 = 0.5\n";
    constexpr int Steps = 12;
    for (int i = 1; i <= Steps; ++i) {
      const auto previous = std::to_string(i - 1);
      const auto current = std::to_string(i);
      source += concat({"def v",
                        current,
                        " = v",
                        previous,
                        " - (v",
                        previous,
                        " * v",
                        previous,
                        " * v",
                        previous,
                        " - 2.0 - y) / (3.0 * v",
                        previous,
                        " * v",
                        previous,
                        " + 1.0)\n"});
      source += concat({"def w",
                        current,
                        " = w",
                        previous,
                        " - (w",
                        previous,
                        " + sinh(w",
                        previous,
                        ") - x) / (1.0 + cosh(w",
                        previous,
                        "))\n"});
    }
    source +=
        "out def u = v" + std::to_string(Steps) + "\nout def w = w" + std::to_string(Steps) + "\n";
    const Program program = compileSderivModule(source);
    const auto lowered = lower(program);
    REQUIRE(codegen::criticalPath(lowered.run(), lowered.operands()) >= TileDepth);
    CHECK(emitCpuSource(program, lowered).find("#pragma omp simd") != std::string::npos);
    const Program shallow = compileSderivModule("in x, y\nout def u = x * y + 1.0\n");
    CHECK(emitCpuSource(shallow, lower(shallow)).find("#pragma omp simd") == std::string::npos);

    // more points than a block, and not a multiple of one
    constexpr std::size_t NumPoints = 1000;
    std::vector<double> x(NumPoints);
    std::vector<double> y(NumPoints);
    for (std::size_t i = 0; i < NumPoints; ++i) {
      x[i] = Ladder[i % Ladder.size()] * 1e-3 + 0.25 * static_cast<double>(i % 7);
      y[i] = 0.1 * static_cast<double>(i % 13) - 0.5;
    }
    const auto evaluate = [&](BackendKind preferred, KernelShape shape, BackendKind& kind) {
      std::vector<double> out(2 * NumPoints, -1.0);
      DataTable table(NumPoints);
      table.bindViewConst<double>("x", Direction::In, x.data());
      table.bindViewConst<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::Out, out.data());
      table.bindView<double>("w", Direction::Out, out.data() + NumPoints);
      Binding binding = Binding::bind(program, table);
      df::GridStore store;
      BackendOptions options;
      options.preferred = preferred;
      options.shape = shape;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      kernel->run(table);
      kind = kernel->kind();
      return out;
    };
    BackendKind kind = BackendKind::Interpreter;
    const auto interpreted = evaluate(BackendKind::Interpreter, KernelShape::Auto, kind);
    const auto tiled = evaluate(BackendKind::RtcCpu, KernelShape::Tile, kind);
    if (kind != BackendKind::RtcCpu) {
      WARN_MESSAGE(false, "no usable host compiler; the shape of a tile was not compiled");
      return;
    }
    const auto pointwise = evaluate(BackendKind::RtcCpu, KernelShape::Point, kind);
    REQUIRE(kind == BackendKind::RtcCpu);
    for (std::size_t i = 0; i < interpreted.size(); ++i) {
      CAPTURE(i);
      CHECK(sameBits(tiled[i], interpreted[i]));
      CHECK(sameBits(pointwise[i], interpreted[i]));
    }
  }

  TEST_CASE("a percentile computes the bits of the interpreter, one point after the other and in "
            "tiles") {
    const Program program =
        compileSderivModule("in x, y\n"
                            "out def u = percentile(min(abs(x), 3.0) * 30.0, [y, x * y, 0.5, -y, "
                            "x, y * y, -0.0, 0.0])\n"
                            "out def w = median([x + y * k for k in range(9)])\n");
    constexpr std::size_t NumPoints = 333;
    std::vector<double> x(NumPoints);
    std::vector<double> y(NumPoints);
    for (std::size_t i = 0; i < NumPoints; ++i) {
      x[i] = Ladder[i % Ladder.size()];
      y[i] = 0.5 * static_cast<double>(i % 9) - 2.0;
    }
    const auto evaluate = [&](BackendKind preferred, KernelShape shape, BackendKind& kind) {
      std::vector<double> out(2 * NumPoints, -1.0);
      DataTable table(NumPoints);
      table.bindViewConst<double>("x", Direction::In, x.data());
      table.bindViewConst<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::Out, out.data());
      table.bindView<double>("w", Direction::Out, out.data() + NumPoints);
      Binding binding = Binding::bind(program, table);
      df::GridStore store;
      BackendOptions options;
      options.preferred = preferred;
      options.shape = shape;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      kernel->run(table);
      kind = kernel->kind();
      return out;
    };
    BackendKind kind = BackendKind::Interpreter;
    const auto interpreted = evaluate(BackendKind::Interpreter, KernelShape::Auto, kind);
    for (const auto shape : {KernelShape::Point, KernelShape::Tile}) {
      CAPTURE(static_cast<int>(shape));
      const auto compiled = evaluate(BackendKind::RtcCpu, shape, kind);
      if (kind != BackendKind::RtcCpu) {
        WARN_MESSAGE(false, "no usable host compiler; the percentile was not compiled");
        return;
      }
      CHECK(unit_test::bitwiseEqual(interpreted.data(), compiled.data(), interpreted.size()));
    }
  }

} // TEST_SUITE

} // namespace seissol::expr::test
