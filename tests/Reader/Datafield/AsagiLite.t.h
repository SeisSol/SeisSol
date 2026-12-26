// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Interval.h"
#include "Expr/Proofs.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/AsagiLite.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/GridFactory.h"
#include "TestHelper.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mpi.h>
#include <netcdf.h>
#include <optional>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

namespace seissol::unit_test {

namespace {

namespace df = reader::datafield;

/// A NetCDF file of z(t, x) = t + 10 x at t = 0, 1, ... and x = 0, 1: linear in both, which linear
/// interpolation reproduces. Time is the slowest dimension of the file, as AsagiLiteGrid wants it,
/// so the last axis of the grid. Removed at the end of the scope.
class LinearInTime {
  public:
  explicit LinearInTime(std::size_t slices)
      : path_("seissol-test-asagilite-" + std::to_string(::getpid()) + ".nc") {
    int file = 0;
    REQUIRE(nc_create(path_.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    int dims[2] = {};
    REQUIRE(nc_def_dim(file, "t", slices, &dims[0]) == NC_NOERR);
    REQUIRE(nc_def_dim(file, "x", 2, &dims[1]) == NC_NOERR);
    int times = 0;
    int points = 0;
    int values = 0;
    REQUIRE(nc_def_var(file, "t", NC_DOUBLE, 1, &dims[0], &times) == NC_NOERR);
    REQUIRE(nc_def_var(file, "x", NC_DOUBLE, 1, &dims[1], &points) == NC_NOERR);
    REQUIRE(nc_def_var(file, "z", NC_DOUBLE, 2, dims, &values) == NC_NOERR);
    REQUIRE(nc_enddef(file) == NC_NOERR);
    std::vector<double> t(slices);
    std::vector<double> z(slices * 2);
    for (std::size_t i = 0; i < slices; ++i) {
      t[i] = static_cast<double>(i);
      z[i * 2] = static_cast<double>(i);
      z[i * 2 + 1] = static_cast<double>(i) + 10.0;
    }
    const std::vector<double> x = {0.0, 1.0};
    REQUIRE(nc_put_var_double(file, times, t.data()) == NC_NOERR);
    REQUIRE(nc_put_var_double(file, points, x.data()) == NC_NOERR);
    REQUIRE(nc_put_var_double(file, values, z.data()) == NC_NOERR);
    REQUIRE(nc_close(file) == NC_NOERR);
  }
  ~LinearInTime() { std::remove(path_.c_str()); }
  LinearInTime(const LinearInTime&) = delete;
  LinearInTime& operator=(const LinearInTime&) = delete;
  LinearInTime(LinearInTime&&) = delete;
  LinearInTime& operator=(LinearInTime&&) = delete;

  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  std::string path_;
};

} // namespace

TEST_CASE("Datafield AsagiLite: a sliding window serves the times until the next update") {
  // The update module advances the window at most (W - w - 2) cells apart
  // (GridStore::suggestedSyncInterval()); every time up to the next update samples at full
  // accuracy, and never a slice clamped onto the end of the window.
  constexpr std::size_t Slices = 40;
  constexpr std::size_t Resident = 6;
  const LinearInTime file(Slices);
  df::AsagiLiteGrid grid;
  REQUIRE(grid.open(file.path(), "z", df::Interpolation::Linear, df::BoundaryMode::Clamp, 1) ==
          df::AsagiLiteGrid::Error::Success);
  REQUIRE(grid.resizeWindow(Resident) == df::AsagiLiteGrid::Error::Success);
  REQUIRE(grid.arrayView() != nullptr);

  const double interval = static_cast<double>(Resident - 2 - 2);
  std::uint64_t revision = grid.revision();
  for (double update = 0.0; update + interval <= static_cast<double>(Slices - 1);
       update += interval) {
    CAPTURE(update);
    REQUIRE(grid.advanceTo(update) == df::AsagiLiteGrid::Error::Success);
    if (update > 0.0) {
      // a window that moved is a new array for a copy of it
      CHECK(grid.revision() != revision);
    }
    revision = grid.revision();
    // the view counts the slices of the file around the window (at t = 0, 1, ...), against which a
    // written-out lookup checks that the window serves a time; the other axes are all resident
    const df::ArrayView* view = grid.arrayView();
    REQUIRE(view != nullptr);
    CHECK(static_cast<double>(view->before[1]) == view->min[1]);
    CHECK(view->before[1] + view->num[1] + view->after[1] == Slices);
    CHECK(view->before[0] == 0);
    CHECK(view->after[0] == 0);
    for (double time = update; time <= update + interval; time += 0.25) {
      CAPTURE(time);
      const double point[2] = {0.5, time};
      double value = 0;
      grid.sample(point, &value);
      CHECK(value == time + 5.0);
    }
  }
  // an update that stays in its cell reads nothing, and the copies stay current
  REQUIRE(grid.advanceTo(2.0) == df::AsagiLiteGrid::Error::Success);
  revision = grid.revision();
  REQUIRE(grid.advanceTo(2.5) == df::AsagiLiteGrid::Error::Success);
  CHECK(grid.revision() == revision);
}

TEST_CASE("Datafield AsagiLite: a store moves the window of a file it holds in part") {
  // The geometry of the grid is that of its window; the store sizes the window, and asks for
  // synchronization points, by the slices of the file (Grid::timeSlices()).
  const LinearInTime file(12);
  df::GridDesc desc;
  desc.path = file.path();
  desc.variable = "z";
  desc.interpolation = df::Interpolation::Linear;
  desc.timeAxis = 1;
  for (const std::size_t resident : {6, 12, 20}) {
    CAPTURE(resident);
    df::GridStore store;
    store.setResidentSlices(resident);
    const std::size_t id = store.intern(desc);
    store.load();
    CHECK(store.timeSlicesOf(id) == 12);
    CHECK(store.residentSlicesFor(id) == std::min<std::size_t>(resident, 12));
    const auto interval = store.suggestedSyncInterval();
    if (resident < 12) {
      // (W - w - 2) cells of the file's time step of 1
      REQUIRE(interval.has_value());
      CHECK(*interval == doctest::Approx(static_cast<double>(resident - 2 - 2)));
    } else {
      // the whole file is resident, and the window never moves
      CHECK_FALSE(interval.has_value());
    }
    store.finish();
  }
}

TEST_CASE("Datafield AsagiLite: the grids of a store sample on after the end of the run") {
  // The end of the simulation closes the files (GridStore::finish()); what samples the grids after
  // it -- the analysis of the initial condition evaluates its script -- still finds them, and
  // loading again finds nothing to do.
  const LinearInTime file(12);
  df::GridStore store;
  store.setResidentSlices(4);
  df::GridDesc desc;
  desc.path = file.path();
  desc.variable = "z";
  desc.interpolation = df::Interpolation::Linear;
  desc.timeAxis = 1;
  const std::size_t id = store.intern(desc);
  store.load();
  store.update(2.0);
  store.finish();
  CHECK_NOTHROW(store.load());
  const double point[2] = {1.0, 2.5};
  double value = 0;
  store.get(id).sample(point, &value);
  CHECK(value == 2.5 + 10.0);
}

TEST_CASE("Datafield AsagiLite: a process alone loads a grid without a communicator") {
  // a tool reads its grids without having started MPI: whatever the variables for the ranks of a
  // run say, there is none to share with
  const LinearInTime file(12);
  for (const char* on : {"0", "1"}) {
    CAPTURE(on);
    const ScopedEnvironment broadcast("ASAGI_LITE_BCAST", on);
    const ScopedEnvironment shared("ASAGI_LITE_USE_SHMEM", on);
    df::AsagiLiteGrid grid;
    grid.setComm(MPI_COMM_NULL);
    REQUIRE(
        grid.open(
            file.path(), "z", df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt) ==
        df::AsagiLiteGrid::Error::Success);
    REQUIRE(grid.arrayView() != nullptr);
    CHECK(grid.arrayView()->num[1] == 12);
    for (const double time : {0.0, 2.5, 11.0}) {
      const double point[2] = {0.5, time};
      double value = 0;
      grid.sample(point, &value);
      CHECK(value == time + 5.0);
    }
  }
}

TEST_CASE("Datafield AsagiLite: how many values a file has, without reading them") {
  const LinearInTime file(12);
  CHECK(df::asagiValuesOf(file.path(), "z") == std::optional<std::size_t>(24));
  CHECK(df::asagiValuesOf(file.path(), "t") == std::optional<std::size_t>(12));
  CHECK_FALSE(df::asagiValuesOf(file.path(), "other").has_value());
  CHECK_FALSE(df::asagiValuesOf(file.path() + ".missing", "z").has_value());

  df::GridDesc desc;
  desc.path = file.path();
  desc.variable = "z";
  CHECK(df::fileValuesOf(desc) == std::optional<std::size_t>(24));
  // a text file does not say how long it is
  desc.kind = df::GridKind::Table;
  CHECK_FALSE(df::fileValuesOf(desc).has_value());

  // every component of a compound counts
  const std::string path = "seissol-test-asagilite-count-" + std::to_string(::getpid()) + ".nc";
  struct Pair {
    float rho;
    float mu;
  };
  int out = 0;
  int pair = 0;
  int dim = 0;
  int data = 0;
  REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &out) == NC_NOERR);
  REQUIRE(nc_def_compound(out, sizeof(Pair), "pair", &pair) == NC_NOERR);
  REQUIRE(nc_insert_compound(out, pair, "rho", offsetof(Pair, rho), NC_FLOAT) == NC_NOERR);
  REQUIRE(nc_insert_compound(out, pair, "mu", offsetof(Pair, mu), NC_FLOAT) == NC_NOERR);
  REQUIRE(nc_def_dim(out, "x", 5, &dim) == NC_NOERR);
  REQUIRE(nc_def_var(out, "data", pair, 1, &dim, &data) == NC_NOERR);
  REQUIRE(nc_close(out) == NC_NOERR);
  CHECK(df::asagiValuesOf(path, "data") == std::optional<std::size_t>(10));
  std::remove(path.c_str());
}

TEST_CASE("Datafield AsagiLite: a store hashes the files, unless nothing records them") {
  const ScopedEnvironment hashes("SEISSOL_EXPR_GRID_HASH", std::nullopt);
  const LinearInTime file(12);
  df::GridDesc desc;
  desc.path = file.path();
  desc.variable = "z";
  df::GridStore store;
  const std::size_t id = store.intern(desc);
  store.load();
  CHECK(store.fileHash(id).size() == 64);

  df::GridStore without;
  without.setHashing(false);
  const std::size_t other = without.intern(desc);
  without.load();
  CHECK(without.fileHash(other).empty());
  CHECK(without.get(other).arrayView() != nullptr);
}

TEST_CASE("Datafield AsagiLite: the grids of a program that a proof may rely on") {
  const LinearInTime file(12);
  const auto declaration =
      [](const std::string& name, const std::string& path, const std::string& rest) {
        return "dataset " + name + " (kind = \"asagi\", path = \"" + path +
               "\", components = (\"v\"), interpolation = \"linear\"" + rest + ")\n";
      };
  const std::string missing = file.path() + ".missing";
  const auto program = expr::compileSderivModule(
      declaration("a", file.path(), "") + declaration("b", file.path(), ", time = 1") +
      declaration("c", missing, "") +
      "dataset d (kind = \"inline\", components = (\"v\"), knots = ((0, 1)),\n"
      "           values = ((3), (4)), interpolation = \"linear\")\n"
      "in x, y, t\n"
      "check d.v(x) > 2, \"more than two\"\n"
      "check a.v(x, y) >= 0, \"none below zero\"\n"
      "check b.v(x, t) >= 0, \"none below zero at any time\"\n"
      "out q = c.v(x, y)\n");
  REQUIRE(program.grids().size() == 4);
  // in the order in which the program looks them up
  const auto at = [&](const std::string& name) {
    for (std::size_t g = 0; g < program.grids().size(); ++g) {
      if (program.grids()[g].name == name) {
        return g;
      }
    }
    return program.grids().size();
  };

  df::GridStore store;
  const auto known = expr::loadKnownGrids(program, store, 24);
  REQUIRE(known.arrays.size() == 4);
  REQUIRE(known.unknown.size() == 4);
  CHECK(known.unknown[at("a")].empty());
  CHECK(known.unknown[at("b")] == "it is time-dependent");
  CHECK(known.unknown[at("c")] == "its file does not exist");
  CHECK(known.unknown[at("d")].empty());
  CHECK_FALSE(known.complete());
  const auto view = known.view();
  for (std::size_t g = 0; g < 4; ++g) {
    CHECK((view(static_cast<expr::GridId>(g)) != nullptr) == known.unknown[g].empty());
  }
  // only what is known proves something
  expr::Domain domain;
  domain.inputs["t"] = {expr::Interval::number(0, 1)};
  domain.grid = view;
  const auto proofs = expr::prove(program, domain);
  REQUIRE(proofs.checks.size() == 3);
  CHECK(proofs.checks[0].verdict == expr::Verdict::Proven);
  CHECK(proofs.checks[1].verdict == expr::Verdict::Proven);
  CHECK(proofs.checks[2].verdict == expr::Verdict::Open);

  // a grid of more values than allowed is not read
  df::GridStore small;
  const auto fewer = expr::loadKnownGrids(program, small, 23);
  CHECK(fewer.unknown[at("a")] == "it has 24 values");
  CHECK(fewer.unknown[at("d")].empty());
  CHECK(small.size() == 1);

  // all known: a program without such grids, and one without any
  df::GridStore none;
  const auto empty = expr::loadKnownGrids(expr::compileSderivModule("in x\nout q = x\n"), none, 0);
  CHECK(empty.complete());
  CHECK(none.size() == 0);
}

TEST_CASE("Datafield AsagiLite: the dimensions of the file and the attributes of their axes") {
  const std::string path = "seissol-test-asagilite-axes-" + std::to_string(::getpid()) + ".nc";
  int file = 0;
  REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
  int dims[2] = {};
  REQUIRE(nc_def_dim(file, "depth", 3, &dims[0]) == NC_NOERR);
  REQUIRE(nc_def_dim(file, "x", 2, &dims[1]) == NC_NOERR);
  int depth = 0;
  int x = 0;
  int values = 0;
  REQUIRE(nc_def_var(file, "depth", NC_DOUBLE, 1, &dims[0], &depth) == NC_NOERR);
  REQUIRE(nc_def_var(file, "x", NC_DOUBLE, 1, &dims[1], &x) == NC_NOERR);
  REQUIRE(nc_def_var(file, "rho", NC_DOUBLE, 2, dims, &values) == NC_NOERR);
  // text of a fixed length, and a string of a variable length
  REQUIRE(nc_put_att_text(file, x, "units", 1, "m") == NC_NOERR);
  REQUIRE(nc_put_att_text(file, x, "standard_name", 23, "projection_x_coordinate") == NC_NOERR);
  REQUIRE(nc_put_att_text(file, depth, "units", 2, "km") == NC_NOERR);
  const char* positive = "down";
  REQUIRE(nc_put_att_string(file, depth, "positive", 1, &positive) == NC_NOERR);
  REQUIRE(nc_enddef(file) == NC_NOERR);
  const std::vector<double> depths = {0.0, 1.0, 2.0};
  const std::vector<double> xs = {0.0, 1.0};
  const std::vector<double> rho(6, 2.0);
  REQUIRE(nc_put_var_double(file, depth, depths.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, x, xs.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, values, rho.data()) == NC_NOERR);
  REQUIRE(nc_close(file) == NC_NOERR);

  df::AsagiLiteGrid grid;
  REQUIRE(
      grid.open(path, "rho", df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt) ==
      df::AsagiLiteGrid::Error::Success);
  // in the order of the axes of the grid, the opposite of the dimensions of the file
  const auto axes = grid.axisInfo();
  std::remove(path.c_str());
  REQUIRE(axes.size() == 2);
  CHECK(axes[0].dimension == "x");
  CHECK(axes[0].units == "m");
  CHECK(axes[0].standardName == "projection_x_coordinate");
  CHECK(axes[0].positive.empty());
  CHECK(axes[1].dimension == "depth");
  CHECK(axes[1].units == "km");
  CHECK(axes[1].positive == "down");
  CHECK(axes[1].standardName.empty());
}

TEST_CASE("Datafield AsagiLite: a compound names its components, which a declaration reads by "
          "position") {
  const std::string path = "seissol-test-asagilite-members-" + std::to_string(::getpid()) + ".nc";
  struct Material {
    float rho;
    float mu;
    float lambda;
  };
  int file = 0;
  REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
  int material = 0;
  REQUIRE(nc_def_compound(file, sizeof(Material), "material", &material) == NC_NOERR);
  REQUIRE(nc_insert_compound(file, material, "rho", offsetof(Material, rho), NC_FLOAT) == NC_NOERR);
  REQUIRE(nc_insert_compound(file, material, "mu", offsetof(Material, mu), NC_FLOAT) == NC_NOERR);
  REQUIRE(nc_insert_compound(file, material, "lambda", offsetof(Material, lambda), NC_FLOAT) ==
          NC_NOERR);
  int dim = 0;
  REQUIRE(nc_def_dim(file, "x", 2, &dim) == NC_NOERR);
  int x = 0;
  int data = 0;
  REQUIRE(nc_def_var(file, "x", NC_FLOAT, 1, &dim, &x) == NC_NOERR);
  REQUIRE(nc_def_var(file, "data", material, 1, &dim, &data) == NC_NOERR);
  REQUIRE(nc_enddef(file) == NC_NOERR);
  const std::vector<float> xs = {0.0F, 1.0F};
  const std::vector<Material> values = {{2600.0F, 1.0F, 2.0F}, {2700.0F, 3.0F, 4.0F}};
  REQUIRE(nc_put_var_float(file, x, xs.data()) == NC_NOERR);
  REQUIRE(nc_put_var(file, data, values.data()) == NC_NOERR);
  REQUIRE(nc_close(file) == NC_NOERR);

  df::AsagiLiteGrid grid;
  REQUIRE(
      grid.open(path, "data", df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt) ==
      df::AsagiLiteGrid::Error::Success);
  std::remove(path.c_str());
  const auto names = grid.componentNamesInFile();
  REQUIRE(names == std::vector<std::string>{"rho", "mu", "lambda"});

  // the same names: nothing to warn of; another order, other names, fewer of them: a warning
  CHECK(df::componentNamesWarning({"rho", "mu", "lambda"}, names).empty());
  CHECK(df::componentNamesWarning({"rho", "lambda", "mu"}, names) ==
        "the program reads the components of the file by position, as (rho, lambda, mu), which "
        "the file names (rho, mu, lambda): the same names in another order");
  CHECK(df::componentNamesWarning({"density", "shear", "lame"}, names) ==
        "the program reads the components of the file by position, as (density, shear, lame), "
        "which the file names (rho, mu, lambda)");
  CHECK(df::componentNamesWarning({"rho", "mu"}, names) ==
        "the program reads the first 2 of the components (rho, mu, lambda) of the file");
  // a file of numbers names none
  CHECK(df::componentNamesWarning({"rho"}, {}).empty());
}

TEST_CASE("Datafield AsagiLite: an axis declared knots reads its coordinates whole") {
  // rho(depth, x) over the depths 0, 100 and 1000, which are not uniform, and x = 0 and 1; and
  // up(down, x) over an axis that decreases
  const std::string path = "seissol-test-asagilite-knots-" + std::to_string(::getpid()) + ".nc";
  int file = 0;
  REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
  int dims[3] = {};
  REQUIRE(nc_def_dim(file, "depth", 3, &dims[0]) == NC_NOERR);
  REQUIRE(nc_def_dim(file, "x", 2, &dims[1]) == NC_NOERR);
  REQUIRE(nc_def_dim(file, "down", 3, &dims[2]) == NC_NOERR);
  int depth = 0;
  int x = 0;
  int down = 0;
  int rho = 0;
  int up = 0;
  REQUIRE(nc_def_var(file, "depth", NC_DOUBLE, 1, &dims[0], &depth) == NC_NOERR);
  REQUIRE(nc_def_var(file, "x", NC_DOUBLE, 1, &dims[1], &x) == NC_NOERR);
  REQUIRE(nc_def_var(file, "down", NC_DOUBLE, 1, &dims[2], &down) == NC_NOERR);
  REQUIRE(nc_def_var(file, "rho", NC_DOUBLE, 2, dims, &rho) == NC_NOERR);
  const int upDims[2] = {dims[2], dims[1]};
  REQUIRE(nc_def_var(file, "up", NC_DOUBLE, 2, upDims, &up) == NC_NOERR);
  REQUIRE(nc_enddef(file) == NC_NOERR);
  const std::vector<double> depths = {0.0, 100.0, 1000.0};
  const std::vector<double> xs = {0.0, 1.0};
  const std::vector<double> downs = {3.0, 2.0, 1.0};
  const std::vector<double> values = {2000.0, 2100.0, 2500.0, 2650.0, 2900.0, 3300.0};
  REQUIRE(nc_put_var_double(file, depth, depths.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, x, xs.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, down, downs.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, rho, values.data()) == NC_NOERR);
  REQUIRE(nc_put_var_double(file, up, values.data()) == NC_NOERR);
  REQUIRE(nc_close(file) == NC_NOERR);

  using df::AxisKind;
  const auto open =
      [&](df::AsagiLiteGrid& grid, const std::string& variable, const std::vector<AxisKind>& axes) {
        return grid.open(
            path, variable, df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt, axes);
      };
  {
    // the grid axes in the opposite order of the dimensions of the file: x, then depth
    df::AsagiLiteGrid grid;
    REQUIRE(open(grid, "rho", {AxisKind::Uniform, AxisKind::Knots}) ==
            df::AsagiLiteGrid::Error::Success);
    const df::ArrayView* view = grid.arrayView();
    REQUIRE(view != nullptr);
    CHECK(view->knots[0] == nullptr);
    REQUIRE(view->knots[1] != nullptr);
    REQUIRE(view->inverseSpacings[1] != nullptr);
    CHECK(view->num[1] == 3);
    CHECK(view->knots[1][0] == 0.0);
    CHECK(view->knots[1][1] == 100.0);
    CHECK(view->knots[1][2] == 1000.0);
    CHECK(view->inverseSpacings[1][0] == 1.0 / 100.0);
    CHECK(view->inverseSpacings[1][1] == 1.0 / 900.0);
    CHECK(view->min[1] == 0.0);
    // knots have no one spacing: the mean
    df::GridGeometry geometry;
    grid.geometry(geometry);
    CHECK(geometry.delta[1] == 500.0);
    CHECK(geometry.delta[0] == 1.0);
    // only the written-out lookup searches knots
    const double point[2] = {0.5, 50.0};
    double out = 0.0;
    CHECK_THROWS_AS(grid.sample(point, &out), std::invalid_argument);
  }
  {
    // undeclared, the axis is uniform, by the mean spacing between its ends (as ASAGI has it)
    df::AsagiLiteGrid grid;
    REQUIRE(open(grid, "rho", {}) == df::AsagiLiteGrid::Error::Success);
    CHECK(grid.arrayView()->knots[1] == nullptr);
    CHECK(grid.arrayView()->deltaInv[1] == 1.0 / 500.0);
  }
  {
    // declarations of another number of axes than the file has, and knots that decrease
    df::AsagiLiteGrid grid;
    CHECK(open(grid, "rho", {AxisKind::Knots}) == df::AsagiLiteGrid::Error::BadKnots);
    CHECK(open(grid, "up", {AxisKind::Uniform, AxisKind::Knots}) ==
          df::AsagiLiteGrid::Error::BadKnots);
    CHECK(open(grid, "up", {AxisKind::Knots, AxisKind::Uniform}) ==
          df::AsagiLiteGrid::Error::Success);
  }
  std::remove(path.c_str());
}

} // namespace seissol::unit_test
