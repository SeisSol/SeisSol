// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace seissol::expr::test {

namespace bindingtest {

using reader::scripting::DataTable;
using reader::scripting::Direction;

// Input order is the frontend's first-use order, not alphabetical, and
// Opcode::LoadInput addresses the gathered tile by exactly that index. Tests
// that want a particular channel therefore look it up rather than assuming a
// position -- assuming one would make these tests pass for the wrong reason if
// the order ever changed.
inline std::size_t inputIndex(const Program& program, const std::string& name) {
  for (std::size_t i = 0; i < program.inputs().size(); ++i) {
    if (program.inputs()[i].name == name) {
      return i;
    }
  }
  FAIL("the program does not read " << name);
  return 0;
}

} // namespace bindingtest

using namespace bindingtest;

TEST_SUITE("ExprBinding") {

  TEST_CASE("gather converts every column type into the compute tile") {
    const Program program = compileSderivModule("in x, y, group\nout u = x * 2.0 + y + group\n");
    constexpr std::size_t NumPoints = 5;

    std::vector<float> x = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    std::vector<double> y = {10.0, 20.0, 30.0, 40.0, 50.0};
    std::vector<std::int32_t> group = {7, 7, 7, 7, 7};
    std::vector<double> out(NumPoints, -1.0);

    DataTable table(NumPoints);
    table.bindView<float>("x", Direction::In, x.data());
    table.bindView<double>("y", Direction::In, y.data());
    table.bindView<std::int32_t>("group", Direction::In, group.data());
    table.bindView<double>("u", Direction::Out, out.data());

    const Binding binding = Binding::bind(program, table);
    REQUIRE(binding.numPoints() == NumPoints);
    REQUIRE(binding.inputs().size() == program.inputs().size());

    std::vector<double> tile(program.inputs().size() * NumPoints, 0.0);
    binding.gather(table, 0, NumPoints, tile.data());

    const std::size_t xi = inputIndex(program, "x");
    const std::size_t yi = inputIndex(program, "y");
    const std::size_t gi = inputIndex(program, "group");
    for (std::size_t lane = 0; lane < NumPoints; ++lane) {
      CHECK(tile[xi * NumPoints + lane] == doctest::Approx(x[lane]));
      CHECK(tile[yi * NumPoints + lane] == doctest::Approx(y[lane]));
      CHECK(tile[gi * NumPoints + lane] == doctest::Approx(group[lane]));
    }

    std::vector<double> result(NumPoints);
    for (std::size_t lane = 0; lane < NumPoints; ++lane) {
      result[lane] = 100.0 + static_cast<double>(lane);
    }
    binding.scatter(table, 0, NumPoints, result.data());
    CHECK(out[0] == doctest::Approx(100.0));
    CHECK(out[4] == doctest::Approx(104.0));
  }

  TEST_CASE("the f32 compute path gathers, scatters and allocates state") {
    Program program = compileSderivModule("in x\nout u = x + 1.0\n");
    program.setComputeType(ComputeType::F32);
    constexpr std::size_t NumPoints = 4;

    std::vector<double> x = {1.5, 2.5, 3.5, 4.5};
    std::vector<float> out(NumPoints, -1.0F);

    DataTable table(NumPoints);
    table.bindView<double>("x", Direction::In, x.data());
    table.bindView<float>("u", Direction::Out, out.data());

    Binding binding = Binding::bind(program, table);

    std::vector<float> tile(program.inputs().size() * NumPoints, 0.0F);
    binding.gather(table, 0, NumPoints, tile.data());
    const std::size_t xi = inputIndex(program, "x");
    CHECK(tile[xi * NumPoints + 0] == 1.5F);
    CHECK(tile[xi * NumPoints + 3] == 4.5F);

    const std::vector<float> result = {9.0F, 8.0F, 7.0F, 6.0F};
    binding.scatter(table, 0, NumPoints, result.data());
    CHECK(out[0] == 9.0F);
    CHECK(out[3] == 6.0F);

    binding.allocatePersistent(program, 3);
    CHECK(binding.persistentSlotCount() == 3);
    REQUIRE(binding.persistentF32() != nullptr);
  }

  TEST_CASE("an unsorted group column is partitioned and permuted") {
    const Program program = compileSderivModule("in x, group\nout u = x + group\n");
    constexpr std::size_t NumPoints = 6;

    std::vector<double> x = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<std::int32_t> group = {2, 1, 2, 1, 3, 1};
    std::vector<double> out(NumPoints, -1.0);

    DataTable table(NumPoints);
    table.bindView<double>("x", Direction::In, x.data());
    table.bindView<std::int32_t>("group", Direction::In, group.data());
    table.bindView<double>("u", Direction::Out, out.data());

    const Binding binding = Binding::bind(program, table);
    REQUIRE(binding.groupRanges().size() == 3);
    REQUIRE(binding.permutation().size() == NumPoints);

    for (const auto& range : binding.groupRanges()) {
      for (std::size_t k = range.begin; k < range.end; ++k) {
        CHECK(group[binding.permutation()[k]] == range.group);
      }
    }

    // The round trip is the property that matters: a kernel working in permuted
    // space must land its results back on the points the consumer handed in.
    const std::size_t xi = inputIndex(program, "x");
    std::vector<double> tile(program.inputs().size() * NumPoints, 0.0);
    binding.gather(table, 0, NumPoints, tile.data());

    std::vector<double> result(NumPoints);
    for (std::size_t lane = 0; lane < NumPoints; ++lane) {
      result[lane] = tile[xi * NumPoints + lane] * 10.0;
    }
    binding.scatter(table, 0, NumPoints, result.data());
    for (std::size_t p = 0; p < NumPoints; ++p) {
      CHECK(out[p] == doctest::Approx(x[p] * 10.0));
    }
  }

  TEST_CASE("an already-grouped point set keeps its order") {
    const Program program = compileSderivModule("in x, group\nout u = x + group\n");
    constexpr std::size_t NumPoints = 4;

    std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
    std::vector<std::int32_t> group = {1, 1, 5, 5};
    std::vector<double> out(NumPoints, 0.0);

    DataTable table(NumPoints);
    table.bindView<double>("x", Direction::In, x.data());
    table.bindView<std::int32_t>("group", Direction::In, group.data());
    table.bindView<double>("u", Direction::Out, out.data());

    const Binding binding = Binding::bind(program, table);
    CHECK(binding.groupRanges().size() == 2);
    // An identity permutation is dropped rather than stored: keeping it would
    // cost an indirection per lane in every gather for no reordering.
    CHECK(binding.permutation().empty());
  }

  TEST_CASE("a program without a group input is not partitioned") {
    const Program program = compileSderivModule("in x\nout u = x + 1.0\n");
    std::vector<double> x = {1.0, 2.0};
    std::vector<double> out(2, 0.0);

    DataTable table(2);
    table.bindView<double>("x", Direction::In, x.data());
    table.bindView<double>("u", Direction::Out, out.data());

    const Binding binding = Binding::bind(program, table);
    CHECK(binding.groupRanges().empty());
    CHECK(binding.permutation().empty());
  }

  TEST_CASE("bind rejects tables it cannot resolve unambiguously") {
    const Program program = compileSderivModule("in x, y\nout u = x + y\n");
    std::vector<double> x = {1.0};
    std::vector<double> y = {2.0};
    std::vector<double> out = {0.0};

    SUBCASE("a required input has no column") {
      DataTable table(1);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("u", Direction::Out, out.data());
      CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
    }

    SUBCASE("a column name appears twice") {
      DataTable table(1);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::Out, out.data());
      CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
    }

    SUBCASE("an output is bound to an In-only column") {
      DataTable table(1);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::In, out.data());
      CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
    }

    // Direction and writability are separate questions: a const view can carry
    // InOut and still have no setter, which would be a null std::function call
    // at the first tile rather than a diagnostic.
    SUBCASE("an output is bound to a read-only view") {
      DataTable table(1);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("y", Direction::In, y.data());
      table.bindViewConst<double>("u", Direction::InOut, out.data());
      CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
    }

    SUBCASE("the point set is empty") {
      DataTable table(0);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::Out, out.data());
      CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
    }

    // Explicitly NOT an error: the consumer may offer more than the program
    // reads, and Binding.h says so.
    SUBCASE("an extra column is accepted") {
      DataTable table(1);
      table.bindView<double>("x", Direction::In, x.data());
      table.bindView<double>("y", Direction::In, y.data());
      table.bindView<double>("u", Direction::Out, out.data());
      table.bindView<double>("unused", Direction::In, x.data());
      CHECK_NOTHROW(Binding::bind(program, table));
    }
  }

  TEST_CASE("a batch-computed column is asked for whole runs, also under a permutation") {
    const Program program = compileSderivModule("in x, group\nout u = x + group\n");
    constexpr std::size_t NumPoints = 8;

    // two groups, interleaved in pairs: the permutation then consists of runs of two
    const std::vector<std::int32_t> group = {1, 1, 2, 2, 1, 1, 2, 2};
    std::vector<double> out(NumPoints, -1.0);
    std::vector<std::size_t> runLengths;

    DataTable table(NumPoints);
    table.bindComputedBatch<double>(
        "x", [&runLengths](std::size_t first, std::size_t count, double* values) {
          runLengths.push_back(count);
          for (std::size_t i = 0; i < count; ++i) {
            values[i] = 10.0 * static_cast<double>(first + i);
          }
        });
    table.bindViewConst<std::int32_t>("group", Direction::In, group.data());
    table.bindView<double>("u", Direction::Out, out.data());

    const Binding binding = Binding::bind(program, table);
    REQUIRE(binding.permutation().size() == NumPoints);
    CHECK_FALSE(binding.addressable());

    const std::size_t xi = inputIndex(program, "x");
    std::vector<double> tile(program.inputs().size() * NumPoints, 0.0);
    binding.gather(table, 0, NumPoints, tile.data());

    for (std::size_t lane = 0; lane < NumPoints; ++lane) {
      CHECK(tile[xi * NumPoints + lane] == 10.0 * static_cast<double>(binding.permutation()[lane]));
    }
    // four runs of two points each, rather than eight single-point calls
    CHECK(runLengths == std::vector<std::size_t>{2, 2, 2, 2});

    // the per-point accessor is the same function with a count of one
    CHECK(table.dataEntries()[0].getValue<double>(5) == 50.0);
  }

  TEST_CASE("a batch-computed column can be evaluated per call without the table") {
    // the host backends gather it through the binding's copy of the range accessor
    const Program program = compileSderivModule("in x\nout u = x * 2.0\n");
    constexpr std::size_t NumPoints = 10;
    std::vector<double> out(NumPoints, -1.0);
    DataTable table(NumPoints);
    table.bindComputedBatch<double>("x", [](std::size_t first, std::size_t count, double* values) {
      for (std::size_t i = 0; i < count; ++i) {
        values[i] = static_cast<double>(first + i);
      }
    });
    table.bindView<double>("u", Direction::Out, out.data());
    Binding binding = Binding::bind(program, table);
    CHECK_FALSE(binding.addressable());
    CHECK(binding.hostAddressable());

    for (const auto backend : {BackendKind::Interpreter, BackendKind::RtcCpu}) {
      CAPTURE(name(backend));
      std::ranges::fill(out, -1.0);
      reader::datafield::GridStore store;
      BackendOptions options;
      options.preferred = backend;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      KernelArgs args{};
      args.first = 3;
      args.count = 4;
      kernel->run(args);
      for (std::size_t p = 0; p < NumPoints; ++p) {
        CHECK(out[p] == (p >= 3 && p < 7 ? 2.0 * static_cast<double>(p) : -1.0));
      }
    }
  }

  TEST_CASE("a column per cell reads the element of its cell, also through a cell index") {
    const Program program = compileSderivModule("in x, j\nout u = x * j\n");
    constexpr std::size_t PointsPerCell = 3;
    constexpr std::size_t NumPoints = 4 * PointsPerCell;

    std::vector<double> x(NumPoints);
    for (std::size_t p = 0; p < NumPoints; ++p) {
      x[p] = 1.0 + static_cast<double>(p);
    }
    // two values per cell in memory; the column reads the second one
    const std::vector<double> perCell = {0.0, 10.0, 0.0, 20.0, 0.0, 30.0, 0.0, 40.0, 0.0, 50.0};
    const std::vector<std::uint32_t> cellIndex = {4, 0, 2, 1};
    std::vector<double> out(NumPoints, -1.0);

    for (const bool indexed : {false, true}) {
      CAPTURE(indexed);
      DataTable table(NumPoints);
      table.bindViewConst<double>("x", Direction::In, x.data());
      table.bindCellView<double>(
          "j", perCell.data(), PointsPerCell, 2, 1, indexed ? cellIndex.data() : nullptr);
      table.bindView<double>("u", Direction::Out, out.data());

      const Binding binding = Binding::bind(program, table);
      CHECK(binding.addressable());
      const std::size_t ji = inputIndex(program, "j");
      std::vector<double> tile(program.inputs().size() * NumPoints, 0.0);
      binding.gather(table, 0, NumPoints, tile.data());
      std::vector<double> viaViews(program.inputs().size() * NumPoints, 0.0);
      binding.gatherFrom(nullptr, 0, 0, NumPoints, viaViews.data());
      for (std::size_t p = 0; p < NumPoints; ++p) {
        const std::size_t cell = indexed ? cellIndex[p / PointsPerCell] : p / PointsPerCell;
        CHECK(tile[ji * NumPoints + p] == perCell[2 * cell + 1]);
        CHECK(viaViews[ji * NumPoints + p] == perCell[2 * cell + 1]);
      }
    }
  }

  TEST_CASE("an output cannot be bound per cell") {
    // several points would write the same element
    const Program program = compileSderivModule("in x\nout u = x\n");
    std::vector<double> x(4);
    std::vector<double> out(2);
    DataTable table(4);
    table.bindViewConst<double>("x", Direction::In, x.data());
    table.bindCellView<double>("u", out.data(), 2);
    CHECK_THROWS_AS(Binding::bind(program, table), std::invalid_argument);
  }

  TEST_CASE("a column per point of a cell is read and written in the layout of the cells") {
    // three points per cell, the cells eight values apart, the points of a cell two apart -- a
    // column of a tensor of a face per cell, for one
    const Program program = compileSderivModule("in x, j\nout u = 2.0 * x + j\n");
    constexpr std::size_t PointsPerCell = 3;
    constexpr std::size_t Cells = 3;
    constexpr std::size_t NumPoints = Cells * PointsPerCell;
    constexpr std::size_t CellStride = 8;
    constexpr std::size_t PointStride = 2;
    constexpr std::size_t Offset = 1;
    std::vector<double> x(4 * CellStride);
    for (std::size_t i = 0; i < x.size(); ++i) {
      x[i] = static_cast<double>(i);
    }
    const std::vector<double> j = {100.0, 200.0, 300.0, 400.0};
    const std::vector<std::uint32_t> cellIndex = {2, 0, 3};

    for (const bool viaViews : {false, true}) {
      CAPTURE(viaViews);
      std::vector<double> out(Cells * CellStride, -1.0);
      DataTable table(NumPoints);
      table.bindCellPointViewConst<double>(
          "x", x.data(), PointsPerCell, CellStride, PointStride, Offset, cellIndex.data());
      table.bindCellView<double>("j", j.data(), PointsPerCell, 1, 0, cellIndex.data());
      table.bindCellPointView<double>(
          "u", Direction::Out, out.data(), PointsPerCell, CellStride, PointStride, Offset);
      const Binding binding = Binding::bind(program, table);
      CHECK(binding.addressable());

      std::vector<double> tile(program.inputs().size() * NumPoints, 0.0);
      if (viaViews) {
        binding.gatherFrom(nullptr, 0, 0, NumPoints, tile.data());
      } else {
        binding.gather(table, 0, NumPoints, tile.data());
      }
      const std::size_t xi = inputIndex(program, "x");
      for (std::size_t p = 0; p < NumPoints; ++p) {
        const std::size_t cell = cellIndex[p / PointsPerCell];
        CHECK(tile[xi * NumPoints + p] ==
              x[cell * CellStride + (p % PointsPerCell) * PointStride + Offset]);
      }
      // a range of the column holds what its points do
      const auto& column = table.dataEntries().front();
      std::vector<double> range(NumPoints - 2);
      column.getValues<double>(2, range.size(), range.data());
      for (std::size_t p = 0; p < range.size(); ++p) {
        CHECK(range[p] == column.getValue<double>(p + 2));
      }

      std::vector<double> values(NumPoints);
      for (std::size_t p = 0; p < NumPoints; ++p) {
        values[p] = 0.5 + static_cast<double>(p);
      }
      if (viaViews) {
        binding.scatterTo(nullptr, 0, 0, NumPoints, values.data());
      } else {
        binding.scatter(table, 0, NumPoints, values.data());
      }
      // the points of cell c are at its elements c * 8 + 1, + 3, + 5; all else is untouched
      for (std::size_t i = 0; i < out.size(); ++i) {
        const std::size_t cell = i / CellStride;
        const std::size_t within = i % CellStride;
        const bool written = within >= Offset && (within - Offset) % PointStride == 0 &&
                             (within - Offset) / PointStride < PointsPerCell;
        const std::size_t point = cell * PointsPerCell + (within - Offset) / PointStride;
        CHECK(out[i] == (written ? values[point] : -1.0));
      }
    }
  }

} // TEST_SUITE

} // namespace seissol::expr::test
