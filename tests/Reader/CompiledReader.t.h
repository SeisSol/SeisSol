// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Expr/SderivFrontend.h"
#include "Reader/Scripting/CompiledReader.h"
#include "Reader/Scripting/DataReader.h"
#include "Reader/Scripting/DataTable.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace seissol::unit_test::compiled_reader {

namespace sc = reader::scripting;

constexpr double NoNumber = std::numeric_limits<double>::quiet_NaN();
constexpr double Infinite = std::numeric_limits<double>::infinity();

/// A reader that gives `a` at every point the same value.
class Constant : public sc::DataReader {
  public:
  explicit Constant(double value) : value_(value) {}
  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return outputs_; }
  void prepare(const sc::DataTable& /*table*/) override {}
  void call(const sc::DataTable& table) override {
    for (const auto& entry : table.dataEntries()) {
      for (std::size_t p = 0; entry.name == "a" && p < table.numPoints(); ++p) {
        entry.setValueAs(p, value_);
      }
    }
  }

  private:
  double value_;
  std::vector<std::string> inputs_;
  std::vector<std::string> outputs_{"a"};
};

TEST_CASE("compiled reader: how far two evaluations of a value are apart" *
          doctest::test_suite("reader")) {
  CHECK(sc::relativeDeviation(3.0, 3.0) == 0.0);
  CHECK(sc::relativeDeviation(NoNumber, NoNumber) == 0.0);
  CHECK(sc::relativeDeviation(-Infinite, -Infinite) == 0.0);
  // relative to the larger one, and absolute below 1
  CHECK(sc::relativeDeviation(200.0, 100.0) == doctest::Approx(0.5));
  CHECK(sc::relativeDeviation(0.0, 0.25) == doctest::Approx(0.25));
  for (const double other : {NoNumber, Infinite, -Infinite}) {
    CAPTURE(other);
    CHECK(sc::relativeDeviation(1.0, other) == Infinite);
    CHECK(sc::relativeDeviation(other, 1.0) == Infinite);
  }
  CHECK(sc::relativeDeviation(Infinite, -Infinite) == Infinite);
  CHECK(sc::relativeDeviation(Infinite, NoNumber) == Infinite);
}

TEST_CASE("compiled reader: the reader it is compared with replaces a program that differs" *
          doctest::test_suite("reader")) {
  // also where only one of the two gives a number
  for (const double value : {2.0, 2.5, NoNumber}) {
    CAPTURE(value);
    sc::CompiledReader reader(expr::compileSderivModule("in x\nout a = 2 + 0 * x\n"),
                              std::make_unique<Constant>(value));
    std::vector<double> x(100, 1.0);
    std::vector<double> a(100, 0.0);
    sc::DataTable table(x.size());
    table.bindView<double>("x", sc::Direction::In, x.data());
    table.bindView<double>("a", sc::Direction::Out, a.data());
    reader.call(table);
    CHECK(reader.usingFallback() == (value != 2.0));
    CHECK(sc::relativeDeviation(a.back(), value) == 0.0);
  }
}

} // namespace seissol::unit_test::compiled_reader
