// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Concat.h"
#include "Common/NumberText.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Core.h"
#include "Expr/Interp.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/InlineGrid.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <unistd.h>
#include <vector>

#ifdef USE_EASI
#include "Reader/Scripting/EasiReader.h"
#endif

#ifdef USE_NETCDF
#include <netcdf.h>
#endif

namespace seissol::expr::test {

namespace layerstest {

/// Three layers of rho and mu at the depths 1000, 2000 and 3000, as easi's layered model has them;
/// one grid per interpolation.
const char* const LayeredModel =
    "#!sderiv 1\nin z\n"
    "dataset m (kind = \"inline\", components = (\"rho\", \"mu\"), knots = ((1000, 2000, 3000)), "
    "values = ((2600, 10), (2700, 20), (3000, 40)), interpolation = \"linear\", boundary = "
    "\"clamp\")\n"
    "dataset p (kind = \"inline\", components = (\"rho\", \"mu\"), knots = ((1000, 2000, 3000)), "
    "values = ((2600, 10), (2700, 20), (3000, 40)), interpolation = \"previous\", boundary = "
    "\"clamp\")\n"
    "dataset n (kind = \"inline\", components = (\"rho\", \"mu\"), knots = ((1000, 2000, 3000)), "
    "values = ((2600, 10), (2700, 20), (3000, 40)), interpolation = \"next\", boundary = "
    "\"clamp\")\n"
    "dataset q (kind = \"inline\", components = (\"rho\", \"mu\"), knots = ((1000, 2000, 3000)), "
    "values = ((2600, 10), (2700, 20), (3000, 40)), interpolation = \"nearest\", boundary = "
    "\"clamp\")\n"
    "def t0 = m.rho(z)\ndef t1 = p.rho(z)\ndef t2 = n.rho(z)\ndef t3 = q.rho(z)\ndef t4 = m.mu(z)\n"
    "out linear = t0\nout lower = t1\nout upper = t2\nout nearest = t3\nout mu = t4\n";

/// The outputs of `program` at the points of `columns`, one per input of the program in its order,
/// [output][point], on `backend`; the backend that ran in `used`. `grid`, where given, is the grid
/// of the program's first grid.
inline std::vector<double> evaluateAt(const Program& program,
                                      const std::vector<std::vector<double>>& columns,
                                      BackendKind backend = BackendKind::Interpreter,
                                      BackendKind* used = nullptr,
                                      std::unique_ptr<reader::datafield::Grid> grid = nullptr) {
  REQUIRE(columns.size() == program.inputs().size());
  const std::size_t count = columns.front().size();
  reader::scripting::DataTable table(count);
  for (std::size_t i = 0; i < columns.size(); ++i) {
    table.bindViewConst<double>(
        program.inputs()[i].name, reader::scripting::Direction::In, columns[i].data());
  }
  std::vector<double> out(program.outputs().size() * count, -1.0);
  for (std::size_t o = 0; o < program.outputs().size(); ++o) {
    table.bindView<double>(
        program.outputs()[o].name, reader::scripting::Direction::Out, out.data() + o * count);
  }
  auto binding = Binding::bind(program, table);
  reader::datafield::GridStore store;
  if (grid != nullptr) {
    store.injectForTesting(store.intern(program.grids()[0]), std::move(grid));
  }
  BackendOptions options;
  options.quiet = true;
  options.preferred = backend;
  const auto kernel = makeKernel(program, binding, store, options);
  kernel->precompute(table);
  kernel->run(table);
  if (used != nullptr) {
    *used = kernel->kind();
  }
  return out;
}

/// The outputs of `program`, of the one input z, at the points of `z`.
inline std::vector<double> evaluate(const Program& program,
                                    const std::vector<double>& z,
                                    BackendKind backend = BackendKind::Interpreter,
                                    BackendKind* used = nullptr) {
  return evaluateAt(program, {z}, backend, used);
}

inline bool bitwiseEqual(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

} // namespace layerstest

using namespace layerstest;

TEST_SUITE("expr layers") {
  TEST_CASE("layers interpolate linearly, and step as easi's lower and upper") {
    const Program program = loadCore(LayeredModel, "");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> z = {500, 1000, 1500, 2000, 2500, 3000, 3500, nan, 1499, 1501};
    const auto out = evaluate(program, z);
    const std::size_t n = z.size();
    const auto at = [&](std::size_t output, std::size_t point) { return out[output * n + point]; };
    // linear: the value of a knot on it, constant beyond the ends, NaN at the first knot
    const std::vector<double> linear = {
        2600, 2600, 2650, 2700, 2850, 3000, 3000, 2600, 2649.9, 2650.1};
    // previous (easi's lower): a point on a knot belongs to the layer above it
    const std::vector<double> previous = {
        2600, 2600, 2600, 2600, 2700, 2700, 3000, 2600, 2600, 2600};
    // next (easi's upper)
    const std::vector<double> next = {2600, 2600, 2700, 2700, 3000, 3000, 3000, 2600, 2700, 2700};
    // nearest: half up
    const std::vector<double> nearest = {
        2600, 2600, 2700, 2700, 3000, 3000, 3000, 2600, 2600, 2700};
    for (std::size_t k = 0; k < n; ++k) {
      CAPTURE(z[k]);
      CHECK(at(0, k) == doctest::Approx(linear[k]).epsilon(1e-15));
      CHECK(at(1, k) == previous[k]);
      CHECK(at(2, k) == next[k]);
      CHECK(at(3, k) == nearest[k]);
    }
    // on a knot exactly the value of the knot
    CHECK(at(0, 1) == 2600.0);
    CHECK(at(0, 3) == 2700.0);
    CHECK(at(0, 5) == 3000.0);
    CHECK(at(4, 3) == 20.0);
  }

  TEST_CASE("the compiled kernel samples layers bit for bit as the interpreter does") {
    const Program program = loadCore(LayeredModel, "");
    std::vector<double> z;
    for (int i = -50; i < 450; ++i) {
      z.push_back(10.0 * i);
    }
    z.push_back(std::numeric_limits<double>::quiet_NaN());
    z.push_back(std::numeric_limits<double>::infinity());
    z.push_back(-std::numeric_limits<double>::infinity());
    z.push_back(std::nextafter(2000.0, 0.0));
    z.push_back(std::nextafter(2000.0, 3000.0));
    const auto interpreted = evaluate(program, z);
    BackendKind used = BackendKind::Interpreter;
    const auto compiled = evaluate(program, z, BackendKind::RtcCpu, &used);
    if (used != BackendKind::RtcCpu) {
      WARN_MESSAGE(false, "no usable C++ compiler; the compiled CPU kernel was not executed");
      return;
    }
    CHECK(bitwiseEqual(interpreted, compiled));
  }

  TEST_CASE("a grid of two axes of knots, each with an interpolation of its own") {
    const Program program = loadCore(
        "#!sderiv 1\nin x, z\n"
        "dataset g (kind = \"inline\", components = (\"v\"), knots = ((0, 1, 3), (10, 20)), values "
        "= "
        "(((0), (1), (3)), ((100), (101), (103))), interpolation = (\"linear\", \"previous\"), "
        "boundary = "
        "\"clamp\")\n"
        "def t0 = g.v(x, z)\nout v = t0\n",
        "");
    const auto valueAt = [&](double x, double z) {
      reader::scripting::DataTable table(1);
      table.bindViewConst<double>("x", reader::scripting::Direction::In, &x);
      table.bindViewConst<double>("z", reader::scripting::Direction::In, &z);
      double out = -1.0;
      table.bindView<double>("v", reader::scripting::Direction::Out, &out);
      auto binding = Binding::bind(program, table);
      reader::datafield::GridStore store;
      BackendOptions options;
      options.quiet = true;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      kernel->run(table);
      return out;
    };
    // linear along x between the knots 1 and 3; z steps: up to 20 the layer of 10
    CHECK(valueAt(2.0, 15.0) == 2.0);
    CHECK(valueAt(2.0, 20.0) == 2.0);
    CHECK(valueAt(2.0, 25.0) == 102.0);
    CHECK(valueAt(0.5, 25.0) == 100.5);
    CHECK(valueAt(-1.0, 5.0) == 0.0);
  }

  TEST_CASE("cubic between knots has their values and the slopes of parabolas") {
    // knots at distances from 1/8 to 9, and values that no polynomial of third degree has; and a
    // parabola, which the scheme reproduces but in the first cell and the last one
    const std::vector<double> knots = {-14, -7, -4, -3, -1, 0, 0.125, 5, 14, 15.5};
    std::vector<double> rho;
    std::vector<double> square;
    for (const double at : knots) {
      rho.push_back(2600 + 300 * std::sin(at) + at * at * at);
      square.push_back(3 * at * at - 2 * at + 1);
    }
    std::string places;
    std::string values;
    for (std::size_t k = 0; k < knots.size(); ++k) {
      const std::string next = k == 0 ? "" : ", ";
      places += next + hexText(knots[k]);
      values += next + "(" + hexText(rho[k]) + ", " + hexText(square[k]) + ")";
    }
    const auto programOf = [&](const std::string& interpolation) {
      return loadCore("#!sderiv 1\nin z\ndataset m (kind = \"inline\", components = (\"rho\", "
                      "\"square\"), knots = ((" +
                          places + ")), values = (" + values + "), interpolation = \"" +
                          interpolation +
                          "\", boundary = \"clamp\")\ndef t0 = m.rho(z)\ndef t1 = m.square(z)\n"
                          "out rho = t0\nout square = t1\n",
                      "");
    };
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> z = {std::numeric_limits<double>::quiet_NaN(), inf, -inf, -20, 20};
    for (std::size_t k = 0; k < knots.size(); ++k) {
      z.insert(z.end(), {knots[k], std::nextafter(knots[k], inf), std::nextafter(knots[k], -inf)});
      if (k + 1 < knots.size()) {
        const double middle = 0.5 * (knots[k] + knots[k + 1]);
        z.insert(z.end(), {middle, std::nextafter(middle, inf), std::nextafter(middle, -inf)});
        for (int i = 1; i < 16; ++i) {
          z.push_back(knots[k] + (knots[k + 1] - knots[k]) * i / 16);
        }
      }
    }
    const std::size_t last = knots.size() - 1;
    // the cell a point is in, and its place there
    const auto cellOf = [&](double at) {
      std::size_t k = 0;
      while (k + 1 < last && knots[k + 1] <= at) {
        ++k;
      }
      return k;
    };
    const auto cubicAt = [&](const std::vector<double>& f, double at) {
      if (!(at > knots[0])) {
        return f[0];
      }
      if (at >= knots[last]) {
        return f[last];
      }
      const std::size_t k = cellOf(at);
      const double cell = knots[k + 1] - knots[k];
      const double s = (at - knots[k]) / cell;
      if (k == 0 || k + 1 == last) {
        return (1 - s) * f[k] + s * f[k + 1];
      }
      // of the parabola through three knots at the middle one
      const auto slope = [&](std::size_t i) {
        const double below = knots[i] - knots[i - 1];
        const double above = knots[i + 1] - knots[i];
        return ((f[i] - f[i - 1]) / below * above + (f[i + 1] - f[i]) / above * below) /
               (below + above);
      };
      return (1 + 2 * s) * (1 - s) * (1 - s) * f[k] + s * s * (3 - 2 * s) * f[k + 1] +
             s * (1 - s) * (1 - s) * cell * slope(k) - s * s * (1 - s) * cell * slope(k + 1);
    };
    const Program cubic = programOf("cubic");
    const auto out = evaluate(cubic, z);
    const std::size_t n = z.size();
    for (std::size_t k = 0; k < n; ++k) {
      CAPTURE(z[k]);
      CHECK(std::abs(out[k] - cubicAt(rho, z[k])) <= 1e-10);
      CHECK(std::abs(out[n + k] - cubicAt(square, z[k])) <= 1e-10);
      if (z[k] >= knots[1] && z[k] <= knots[last - 1]) {
        CHECK(out[n + k] == doctest::Approx(3 * z[k] * z[k] - 2 * z[k] + 1).epsilon(1e-12));
      }
      for (std::size_t i = 0; i < knots.size(); ++i) {
        if (z[k] == knots[i]) {
          CHECK(out[k] == rho[i]);
        }
      }
    }

    // the nearest knot: from the middle between two on the upper one
    const Program nearest = programOf("nearest");
    const auto steps = evaluate(nearest, z);
    for (std::size_t k = 0; k < n; ++k) {
      CAPTURE(z[k]);
      const std::size_t i = cellOf(z[k]);
      const bool upper = z[k] >= 0.5 * (knots[i] + knots[i + 1]);
      CHECK(steps[k] == rho[upper ? i + 1 : i]);
    }

    BackendKind used = BackendKind::Interpreter;
    const auto compiled = evaluate(cubic, z, BackendKind::RtcCpu, &used);
    if (used != BackendKind::RtcCpu) {
      WARN_MESSAGE(false, "no usable C++ compiler; the compiled CPU kernel was not executed");
      return;
    }
    CHECK(bitwiseEqual(out, compiled));
    CHECK(bitwiseEqual(steps, evaluate(nearest, z, BackendKind::RtcCpu)));
  }

  TEST_CASE("few knots interpolate linearly where a cubic needs four") {
    for (const std::string knots : {"(1, 4)", "(1, 2, 4)"}) {
      const std::string values = knots == "(1, 4)" ? "((10), (40))" : "((10), (20), (40))";
      const Program program = loadCore(
          concat({"#!sderiv 1\nin z\ndataset m (kind = \"inline\", components = (\"a\"), knots = (",
                  knots,
                  "), values = ",
                  values,
                  ", interpolation = \"cubic\", boundary = \"clamp\")\n",
                  "def t0 = m.a(z)\nout a = t0\n"}),
          "");
      CHECK(evaluate(program, {0, 1, 1.5, 2, 3, 4, 5}) ==
            std::vector<double>{10, 10, 15, 20, 30, 40, 40});
    }
    // one knot is all there is
    const Program one = loadCore(
        "#!sderiv 1\nin z\ndataset m (kind = \"inline\", components = (\"a\"), knots = ((3)), "
        "values = ((7)), interpolation = \"cubic\", boundary = \"clamp\")\n"
        "def t0 = m.a(z)\nout a = t0\n",
        "");
    CHECK(evaluate(one, {0, 3, 5}) == std::vector<double>{7, 7, 7});
  }

  TEST_CASE("an inline grid reads back from the normal form, of the same fingerprint") {
    const Program program = loadCore(LayeredModel, "");
    const std::string printed = printCore(program);
    CAPTURE(printed);
    CHECK(printed.find("dataset p (kind = \"inline\",\n"
                       "           components = (\"rho\", \"mu\"),\n"
                       "           knots = ((1000, 2000, 3000)),\n"
                       "           values = ((2600, 10),\n"
                       "                     (2700, 20),\n"
                       "                     (3000, 40)),\n"
                       "           interpolation = \"previous\", boundary = \"clamp\")\n") !=
          std::string::npos);
    const Program again = loadCore(printed, "");
    CHECK(again.fingerprint() == program.fingerprint());
    CHECK(printCore(again) == printed);
    // other values are another program
    std::string other = LayeredModel;
    other.replace(other.find("2700, 20"), 8, "2701, 20");
    CHECK(loadCore(other, "").fingerprint() != program.fingerprint());
  }

  TEST_CASE("a grid that does not form one is an error where it is declared") {
    const auto failure = [](const std::string& grid) {
      try {
        static_cast<void>(
            loadCore("#!sderiv 1\nin z\n" + grid + "\ndef t0 = m.a(z)\nout a = t0\n", ""));
      } catch (const CoreError& error) {
        return std::string(error.what());
      }
      return std::string();
    };
    CHECK(failure("dataset m (kind = \"inline\", components = (\"a\"), knots = ((2, 1)), values = "
                  "((0), (1)), interpolation = \"linear\", boundary = \"clamp\")")
              .find("do not increase strictly") != std::string::npos);
    CHECK(failure("dataset m (kind = \"inline\", components = (\"a\"), knots = ((1, 2)), values = "
                  "((0), (1), (2)), interpolation = \"linear\", boundary = \"clamp\")")
              .find("expected the 2 nodes along axis 0, not 3") != std::string::npos);
    CHECK(failure("dataset m (kind = \"inline\", components = (\"a\"), knots = ((1, 2)), values = "
                  "((0), (1)), interpolation = (\"linear\", \"next\"), boundary = \"clamp\")")
              .find("2 interpolations") != std::string::npos);
    CHECK(failure("dataset m (kind = \"inline\", path = \"a.nc\", components = (\"a\"), knots = "
                  "((1, 2)), values = ((0), (1)), interpolation = \"linear\", boundary = "
                  "\"clamp\")")
              .find("a dataset of the kind \"inline\" has no attribute `path`") !=
          std::string::npos);
  }

#ifdef USE_EASI
  TEST_CASE("layers step at the knots as easi's layered model does") {
    // the same layers through easi, lower and upper, at the knots and between them
    const std::string path = "seissol-test-layers-" + std::to_string(::getpid()) + ".yaml";
    const std::vector<double> z = {500, 1000, 1500, 2000, 2500, 3000, 3500, 1999.75, 2000.25};
    const Program program = loadCore(LayeredModel, "");
    const auto ours = evaluate(program, z);
    for (const auto& [interpolation, column] : std::vector<std::pair<std::string, std::size_t>>{
             {"lower", 1}, {"upper", 2}, {"linear", 0}}) {
      CAPTURE(interpolation);
      {
        std::ofstream file(path);
        file << "!LayeredModel\nmap: !AffineMap\n  matrix:\n    depth: [0.0, 0.0, 1.0]\n"
                "  translation:\n    depth: 0\ninterpolation: "
             << interpolation
             << "\nparameters: [rho, mu]\nnodes:\n  1000: [2600, 10]\n  2000: [2700, 20]\n"
                "  3000: [3000, 40]\n";
      }
      reader::scripting::EasiReader reader(path, {"x", "y", "z"});
      std::vector<double> zeros(z.size(), 0.0);
      std::vector<double> rho(z.size(), -1.0);
      std::vector<double> mu(z.size(), -1.0);
      reader::scripting::DataTable table(z.size());
      table.bindViewConst<double>("x", reader::scripting::Direction::In, zeros.data());
      table.bindViewConst<double>("y", reader::scripting::Direction::In, zeros.data());
      table.bindViewConst<double>("z", reader::scripting::Direction::In, z.data());
      table.bindView<double>("rho", reader::scripting::Direction::Out, rho.data());
      table.bindView<double>("mu", reader::scripting::Direction::Out, mu.data());
      reader.prepare(table);
      reader.call(table);
      for (std::size_t k = 0; k < z.size(); ++k) {
        CAPTURE(z[k]);
        const double value = ours[column * z.size() + k];
        if (interpolation == "linear") {
          // easi as slope and intercept per layer: a few ulp apart
          CHECK(value == doctest::Approx(rho[k]).epsilon(1e-14));
        } else {
          CHECK(value == rho[k]);
        }
      }
    }
    static_cast<void>(std::remove(path.c_str()));
  }
#endif

  TEST_CASE("a uniform axis steps as an axis of knots does") {
    // the ramp i + 10 j + 100 k over 8 nodes per axis, from 0 in steps of 1: previous along x,
    // next along y, linear along z
    const Program program = loadCore(
        "#!sderiv 1\nin x, y, z\n"
        "dataset m (kind = \"asagi\", path = \"ramp.nc\", variable = \"data\", components = "
        "(\"a\", \"b\"), "
        "interpolation = (\"previous\", \"next\", \"linear\"), boundary = \"clamp\")\n"
        "def t0 = m.a(x, y, z)\nout a = t0\n",
        "");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> x = {1.5, 2.0, 0.0, -3.0, 7.0, 6.5, nan, 9.0};
    const std::vector<double> y = {1.0, 1.5, 0.0, 9.0, 7.0, 0.5, nan, 0.0};
    const std::vector<double> z = {0.25, 3.0, 0.0, 7.5, 1.0, 2.0, 0.0, 0.0};
    // x: the last node below it; y: the first at it or above it
    const std::vector<double> expected = {36, 321, 0, 770, 176, 216, 0, 7};
    const auto out = evaluateAt(
        program, {x, y, z}, BackendKind::Interpreter, nullptr, std::make_unique<LinearRampGrid>());
    for (std::size_t k = 0; k < x.size(); ++k) {
      CAPTURE(k);
      CHECK(out[k] == expected[k]);
    }
    BackendKind used = BackendKind::Interpreter;
    const auto compiled = evaluateAt(
        program, {x, y, z}, BackendKind::RtcCpu, &used, std::make_unique<LinearRampGrid>());
    if (used == BackendKind::RtcCpu) {
      CHECK(bitwiseEqual(out, compiled));
    }
  }

#ifdef USE_NETCDF
  TEST_CASE("a file whose axis is declared knots samples it as an inline grid of its data") {
    // rho(depth, x) over depths that are not uniform and x = 0, 1 and 2; declared knots, the file
    // samples bit for bit as the same data inline does, whichever way its axes are
    const std::string path = "seissol-test-layers-" + std::to_string(::getpid()) + ".nc";
    const std::vector<double> depths = {0.0, 100.0, 1000.0, 1300.0, 5000.0};
    const std::vector<double> xs = {0.0, 1.0, 2.0};
    // depth-major in the file: rho(depth, x)
    const auto rhoAt = [](std::size_t k, std::size_t i) {
      return 2000.0 + 500.0 * static_cast<double>(k) + 100.0 * static_cast<double>(i * i + k * i);
    };
    const auto write = [&](bool down) {
      int file = 0;
      REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
      int dims[2] = {};
      REQUIRE(nc_def_dim(file, "depth", depths.size(), &dims[0]) == NC_NOERR);
      REQUIRE(nc_def_dim(file, "x", xs.size(), &dims[1]) == NC_NOERR);
      int depth = 0;
      int x = 0;
      int values = 0;
      REQUIRE(nc_def_var(file, "depth", NC_DOUBLE, 1, &dims[0], &depth) == NC_NOERR);
      REQUIRE(nc_def_var(file, "x", NC_DOUBLE, 1, &dims[1], &x) == NC_NOERR);
      REQUIRE(nc_def_var(file, "rho", NC_DOUBLE, 2, dims, &values) == NC_NOERR);
      REQUIRE(nc_enddef(file) == NC_NOERR);
      auto depthsInFile = depths;
      auto xsInFile = xs;
      std::vector<double> rho;
      for (std::size_t k = 0; k < depths.size(); ++k) {
        for (std::size_t i = 0; i < xs.size(); ++i) {
          rho.push_back(down ? rhoAt(depths.size() - 1 - k, xs.size() - 1 - i) : rhoAt(k, i));
        }
      }
      if (down) {
        std::ranges::reverse(depthsInFile);
        std::ranges::reverse(xsInFile);
      }
      REQUIRE(nc_put_var_double(file, depth, depthsInFile.data()) == NC_NOERR);
      REQUIRE(nc_put_var_double(file, x, xsInFile.data()) == NC_NOERR);
      REQUIRE(nc_put_var_double(file, values, rho.data()) == NC_NOERR);
      REQUIRE(nc_close(file) == NC_NOERR);
    };
    // the grid axes in the opposite order of the dimensions of the file: x, then depth
    std::string values;
    for (std::size_t k = 0; k < depths.size(); ++k) {
      values += k == 0 ? "(" : ", (";
      for (std::size_t i = 0; i < xs.size(); ++i) {
        values += (i == 0 ? "(" : ", (") + std::to_string(rhoAt(k, i)) + ")";
      }
      values += ')';
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> x = {0.5, 0.25, 0.0, 1.0, 0.75, -1.0, 2.0, nan, 0.5, 1.5, 1.25};
    const std::vector<double> z = {
        50.0, 100.0, 550.0, 1000.0, 2000.0, -5.0, 100.5, 0.0, nan, 1150.0, 6000.0};
    for (const std::string along : {"previous", "next", "nearest", "linear", "cubic"}) {
      CAPTURE(along);
      const std::string schemes =
          R"(interpolation = ("linear", ")" + along + "\"), boundary = \"clamp\")\n";
      const Program inlined = loadCore(
          concat({"#!sderiv 1\nin x, z\ndataset m (kind = \"inline\", components = (\"rho\"), ",
                  "knots = ((0, 1, 2), (0, 100, 1000, 1300, 5000)), values = (",
                  values,
                  "), ",
                  schemes,
                  "def t0 = m.rho(x, z)\nout rho = t0\n"}),
          "");
      const auto expected = evaluateAt(inlined, {x, z});
      if (along == "previous") {
        // the layer above, a point on a knot in the layer above it
        CHECK(expected[0] == 0.5 * (rhoAt(0, 0) + rhoAt(0, 1)));
        CHECK(expected[1] == 0.75 * rhoAt(0, 0) + 0.25 * rhoAt(0, 1));
        CHECK(expected[2] == rhoAt(1, 0));
        CHECK(expected[3] == rhoAt(1, 1));
      }
      const Program fromFile =
          loadCore(concat({"#!sderiv 1\nin x, z\ndataset m (kind = \"asagi\", path = \"",
                           path,
                           "\", variable = \"rho\", components = (\"rho\"), axes = ",
                           "(\"uniform\", \"knots\"), ",
                           schemes,
                           "def t0 = m.rho(x, z)\nout rho = t0\n"}),
                   "");
      for (const bool down : {false, true}) {
        CAPTURE(down);
        write(down);
        const auto interpreted = evaluateAt(fromFile, {x, z});
        CHECK(bitwiseEqual(interpreted, expected));
        BackendKind used = BackendKind::Interpreter;
        const auto compiled = evaluateAt(fromFile, {x, z}, BackendKind::RtcCpu, &used);
        if (used == BackendKind::RtcCpu) {
          CHECK(bitwiseEqual(compiled, expected));
        }
      }
    }
    static_cast<void>(std::remove(path.c_str()));
  }
#endif

  TEST_CASE("a table samples as the inline grid of its rows") {
    // rho(x, depth) over x = 0 and 1 and the depths 0, 100 and 1000, its rows in another order
    const std::string path = "seissol-test-layers-" + std::to_string(::getpid()) + ".csv";
    std::ofstream(path) << "# rho over x and depth\n"
                           "depth, x, rho, note\n"
                           "1000, 1, 3300, 6\n"
                           "0, 0, 2000, 1\n"
                           "100, 1, 2650, 4\n"
                           "0, 1, 2100, 2\n"
                           "1000, 0, 2900, 5\n"
                           "100, 0, 2500, 3\n";
    const std::string schemes =
        "interpolation = (\"linear\", \"previous\"), boundary = \"clamp\")\n";
    const Program table =
        loadCore("#!sderiv 1\nin x, z\ndataset m (kind = \"table\", path = \"" + path +
                     R"(", components = ("rho"), coordinates = ("x", "depth"), )" + schemes +
                     "def t0 = m.rho(x, z)\nout rho = t0\n",
                 "");
    const Program inlined = loadCore(
        "#!sderiv 1\nin x, z\ndataset m (kind = \"inline\", components = (\"rho\"), knots = ((0, "
        "1), "
        "(0, 100, 1000)), values = (((2000), (2100)), ((2500), (2650)), ((2900), (3300))), " +
            schemes + "def t0 = m.rho(x, z)\nout rho = t0\n",
        "");
    // the data of an inline grid is part of its program, that of a table is not
    CHECK(table.fingerprint() != inlined.fingerprint());
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> x = {0.5, 0.25, 0.0, 1.0, 0.75, -1.0, 2.0, nan, 0.5};
    const std::vector<double> z = {50.0, 100.0, 550.0, 1000.0, 2000.0, -5.0, 100.5, 0.0, nan};
    const auto expected = evaluateAt(inlined, {x, z});
    CHECK(expected[0] == 2050.0);
    const auto interpreted = evaluateAt(table, {x, z});
    CHECK(bitwiseEqual(interpreted, expected));
    BackendKind used = BackendKind::Interpreter;
    const auto compiled = evaluateAt(table, {x, z}, BackendKind::RtcCpu, &used);
    if (used == BackendKind::RtcCpu) {
      CHECK(bitwiseEqual(compiled, expected));
    }
    // the normal form of a table: its coordinates after its components
    const std::string printed = printCore(table);
    CAPTURE(printed);
    CHECK(printed.find("dataset m (kind = \"table\", path = \"" + path +
                       "\",\n           components = (\"rho\"),\n           coordinates = (\"x\", "
                       "\"depth\"),\n           interpolation = (\"linear\", \"previous\"), "
                       "boundary = \"clamp\")\n") != std::string::npos);
    CHECK(printCore(loadCore(printed, "")) == printed);
    static_cast<void>(std::remove(path.c_str()));
  }

  TEST_CASE("a record names an inline grid, and its axes of knots, and replays it") {
    const Program program = loadCore(
        "#!sderiv 1\nin z\n"
        "dataset m (kind = \"inline\", components = (\"rho\", \"mu\"), knots = ((1000, 2000, "
        "3000)), values = ((2600, 10), (2700, 20), (3000, 40)), interpolation = "
        "\"linear\", boundary = "
        "\"clamp\")\n"
        "def t0 = m.rho(z)\nout rho = t0\n",
        "");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> z = {500, 1000, 1500, 2000, 2500, 3000, 3500, nan};
    std::vector<double> rho(z.size(), 0.0);
    reader::scripting::DataTable table(z.size());
    table.bindViewConst<double>("z", reader::scripting::Direction::In, z.data());
    table.bindView<double>("rho", reader::scripting::Direction::Out, rho.data());
    auto binding = Binding::bind(program, table);
    reader::datafield::GridStore store;
    BackendOptions options;
    options.quiet = true;
    const auto kernel = makeKernel(program, binding, store, options);
    kernel->precompute(table);
    kernel->run(table);
    const auto comparison = compareWithInterpreter(program, binding, store, &table, nullptr);
    REQUIRE(comparison.has_value());
    const std::string text =
        printRecord(recordOf(program, "interpreter", comparison.value(), {}, 0));
    CAPTURE(text);
    CHECK(text.find("grid m = inline, components \"rho\" \"mu\"\n") != std::string::npos);
    CHECK(text.find("grid m axis 0 = knots, min 1000, max 3000, nodes 3\n") != std::string::npos);
    // below, above, NaN
    CHECK(text.find("clamped m = 1 1 1 of 8 points\n") != std::string::npos);
    const Record read = parseRecord(text);
    REQUIRE(read.grids.size() == 1);
    CHECK(read.grids[0] == comparison.value().grids.at(0));
    CHECK(read.grids[0].inlined);
    CHECK(read.grids[0].axes.at(0).knots);
    CHECK(printRecord(read) == text);
    // the grid is in the program of the record
    reader::datafield::GridStore again;
    const Replay replay = replayRecord(read, again);
    CHECK(replay.points > 0);
    CHECK(replay.differing == 0);
  }

  TEST_CASE("an axis of knots that fails reports the points beyond its knots") {
    // two axes of knots: x clamps, z fails; a point beyond the knots of z, or NaN there, is
    // reported, one beyond those of x is not
    const Program program = loadCore(
        "#!sderiv 1\nin x, z\n"
        "dataset g (kind = \"inline\", components = (\"v\"), knots = ((0, 1, 3), (10, 20)), values "
        "= "
        "(((0), (1), (3)), ((100), (101), (103))), interpolation = (\"linear\", \"next\"), "
        "boundary = "
        "(\"clamp\", \"fail\"))\n"
        "def t0 = g.v(x, z)\nout v = t0\n",
        "");
    REQUIRE(program.grids().size() == 1);
    const auto& desc = program.grids()[0];
    REQUIRE(desc.data != nullptr);

    class Reporter final : public GridArrays {
  public:
      explicit Reporter(const reader::datafield::GridDesc& desc) : grid_(desc.data, 1) {}
      [[nodiscard]] const reader::datafield::ArrayView& array(GridId /*grid*/) const override {
        return *grid_.arrayView();
      }
      void report(GridId /*grid*/, CheckKind kind) const override { reports.push_back(kind); }
      mutable std::vector<CheckKind> reports;

  private:
      reader::datafield::InlineGrid grid_;
    };

    const LoweredProgram lowered = lower(program);
    std::vector<CheckKind> reports;
    const auto sample = [&](double x, double z) {
      const Reporter grids(desc);
      const std::vector<double> inputs = {x, z};
      std::vector<double> outputs(1, 0.0);
      ArrayTileIo<double> io(inputs, outputs, 1, 2, 1);
      TileInterpreter<double> interp(program, lowered, &grids, InterpreterOptions{});
      std::vector<double> persistent(
          std::max<std::size_t>(static_cast<std::size_t>(lowered.persistentSlotCount()), 1), 0.0);
      interp.run(io, 1, persistent.data());
      reports = grids.reports;
      return outputs[0];
    };
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // within the knots, on them, and beyond those of x
    CHECK(sample(2.0, 15.0) == 102.0);
    CHECK(reports.empty());
    CHECK(sample(2.0, 10.0) == 2.0);
    CHECK(reports.empty());
    CHECK(sample(2.0, 20.0) == 102.0);
    CHECK(reports.empty());
    CHECK(sample(-5.0, 15.0) == 100.0);
    CHECK(reports.empty());
    CHECK(sample(nan, 15.0) == 100.0);
    CHECK(reports.empty());
    // beyond those of z, or NaN there
    for (const double z : {9.999, 20.001, nan, -std::numeric_limits<double>::infinity()}) {
      CAPTURE(z);
      sample(2.0, z);
      const bool outside = reports == std::vector<CheckKind>{CheckKind::Outside};
      CHECK(outside);
    }
  }
}

} // namespace seissol::expr::test
