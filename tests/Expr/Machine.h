// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_TESTS_EXPR_MACHINE_H_
#define SEISSOL_TESTS_EXPR_MACHINE_H_

// A backend as the tests of the intervals (Interval.t.h), of the analysis (Bounds.t.h) and of the
// proofs (Proofs.t.h) imagine one: it computes as any of them may, within what Arithmetic says.

#include <doctest.h>

#include "Expr/Interp.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Types.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test {

/// The range that every library keeps to.
inline Interval rangeOf(Fn fn) {
  switch (fn) {
  case Fn::Sin:
  case Fn::Cos:
  case Fn::Tanh:
  case Fn::Erf:
    return Interval::number(-1.0, 1.0);
  case Fn::Exp:
  case Fn::Acosh:
  case Fn::Acos:
    return Interval::number(0.0, Interval::Infinity);
  case Fn::Cosh:
    return Interval::number(1.0, Interval::Infinity);
  default:
    return Interval::number(-Interval::Infinity, Interval::Infinity);
  }
}

/// `value` as a backend may give it: moved by up to `ulps`, with its sign.
template <typename T>
T moved(Fn fn, T value, int ulps) {
  const Interval range = rangeOf(fn);
  T result = value;
  for (int step = 0; step < std::abs(ulps); ++step) {
    const T toward =
        ulps > 0 ? std::numeric_limits<T>::infinity() : -std::numeric_limits<T>::infinity();
    const T next = std::nextafter(result, toward);
    if (!range.holds(static_cast<double>(next)) || (next < 0) != (value < 0) || next == 0 ||
        std::isinf(value) || value == 0) {
      break;
    }
    result = next;
  }
  return result;
}

template <typename T>
T flushed(T value) {
  return std::abs(value) < std::numeric_limits<T>::min() ? T(0) : value;
}

/// Computes a program that has its types for one point as some backend may: with the functions of
/// a maths library a few units off, products contracted into sums or not, and results too small to
/// be normal numbers flushed to zero.
class Machine {
  public:
  Machine(const Program& program, const Arithmetic& arithmetic, std::uint64_t seed)
      : arena_(program.arena()), arithmetic_(arithmetic), random_(seed), nodes_(nodesRead(program)),
        types_(arena_.size()), values_(arena_.size(), 0.0) {
    for (const NodeId id : nodes_) {
      types_[static_cast<std::size_t>(id)] = resolve(arena_[id].type, program.computeType());
    }
  }

  /// Per node its value, for the inputs and the states `given`.
  const std::vector<double>& at(const std::map<std::string, double>& given) {
    flushes_ = random_() % 4 == 0;
    exact_ = random_() % 4 == 0;
    for (const NodeId id : nodes_) {
      const auto at = static_cast<std::size_t>(id);
      values_[at] =
          types_[at] == ComputeType::F32 ? compute<float>(id, given) : compute<double>(id, given);
    }
    return values_;
  }

  private:
  template <typename T>
  double compute(NodeId id, const std::map<std::string, double>& given) {
    const Node& node = arena_[id];
    T value = 0;
    switch (node.kind) {
    case Kind::Const:
      value = static_cast<T>(node.value);
      break;
    case Kind::Field:
      value = static_cast<T>(given.at(arena_.channelName(node.ch)));
      break;
    case Kind::Cast:
      value = static_cast<T>(values_[static_cast<std::size_t>(node.a)]);
      break;
    case Kind::PW:
      value = operation<T>(node);
      break;
    default:
      FAIL("no operation of the tests");
    }
    return static_cast<double>(flushes_ && sizeof(T) == 4 ? flushed(value) : value);
  }

  template <typename T>
  [[nodiscard]] T operand(NodeId id) const {
    return static_cast<T>(values_[static_cast<std::size_t>(id)]);
  }

  template <typename T>
  T operation(const Node& node) {
    // a product that is read twice is no part of a sum
    if (arithmetic_.contracts && !exact_ && (node.fn == Fn::Add || node.fn == Fn::Sub) &&
        node.a != node.b) {
      const bool left = random_() % 2 == 0;
      NodeId product = left ? node.a : node.b;
      bool negative = !left && node.fn == Fn::Sub;
      while (arena_[product].kind == Kind::PW && arena_[product].fn == Fn::Neg) {
        product = arena_[product].a;
        negative = !negative;
      }
      if (const Node& factors = arena_[product];
          factors.kind == Kind::PW && factors.fn == Fn::Mul && !factors.strict && !node.strict) {
        const T other = left ? (node.fn == Fn::Sub ? -operand<T>(node.b) : operand<T>(node.b))
                             : operand<T>(node.a);
        const T a = operand<T>(factors.a);
        return std::fma(negative ? -a : a, operand<T>(factors.b), other);
      }
    }
    std::array<T, 3> args{};
    const std::array<NodeId, 3> kids{node.a, node.b, node.c};
    for (std::size_t k = 0; std::cmp_less(k, arity(node.fn)); ++k) {
      args[k] = operand<T>(kids[k]);
    }
    const T value = applyPw<T>(node.fn, args.data());
    const bool quotient = node.fn == Fn::Div || node.fn == Fn::Rcp || node.fn == Fn::Sqrt;
    constexpr ComputeType Type = sizeof(T) == 4 ? ComputeType::F32 : ComputeType::F64;
    const int ulps = isElementary(node.fn)        ? arithmetic_.ulpsOf(node.fn, Type)
                     : quotient && sizeof(T) == 4 ? arithmetic_.quotientUlps
                                                  : 0;
    // (the power with the exponent 2 is a product)
    if (ulps == 0 || exact_ || (node.fn == Fn::Pow && args[1] == T(2))) {
      return value;
    }
    return moved(
        node.fn, value, static_cast<int>(random_() % (2 * static_cast<unsigned>(ulps) + 1)) - ulps);
  }

  const Arena& arena_;
  Arithmetic arithmetic_;
  std::mt19937_64 random_;
  std::vector<NodeId> nodes_;
  std::vector<ComputeType> types_;
  std::vector<double> values_;
  bool flushes_{false};
  bool exact_{false};
};

} // namespace seissol::expr::test

#endif // SEISSOL_TESTS_EXPR_MACHINE_H_
