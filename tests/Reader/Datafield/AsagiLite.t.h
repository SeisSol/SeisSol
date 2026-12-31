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
#include "Reader/Datafield/GridFile.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <ios>
#include <iterator>
#include <limits>
#include <mpi.h>
#include <netcdf.h>
#include <optional>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

namespace seissol::unit_test {

namespace asagilitetest {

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
  ~LinearInTime() { static_cast<void>(std::remove(path_.c_str())); }
  LinearInTime(const LinearInTime&) = delete;
  LinearInTime& operator=(const LinearInTime&) = delete;
  LinearInTime(LinearInTime&&) = delete;
  LinearInTime& operator=(LinearInTime&&) = delete;

  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  std::string path_;
};

/// A dimension of a file: its name, and where its nodes are, which the file says or not.
struct FileAxis {
  std::string name;
  std::vector<double> nodes;
  bool given{true};
};

/// A NetCDF file of the variable `variable` over the dimensions `axes`, the slowest first, with the
/// values `values`: the nodes in the order of the file, the components of a node side by side.
/// More than one component are the members of a compound. Removed at the end of the scope.
class GridFile {
  public:
  GridFile(const std::string& variable,
           const std::vector<FileAxis>& axes,
           const std::vector<double>& values,
           bool singlePrecision = false)
      : path_("seissol-test-asagilite-grid-" + std::to_string(::getpid()) + ".nc") {
    int file = 0;
    REQUIRE(nc_create(path_.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    std::vector<int> dims(axes.size());
    std::size_t nodes = 1;
    for (std::size_t d = 0; d < axes.size(); ++d) {
      REQUIRE(nc_def_dim(file, axes[d].name.c_str(), axes[d].nodes.size(), &dims[d]) == NC_NOERR);
      nodes *= axes[d].nodes.size();
    }
    const std::size_t components = values.size() / nodes;
    const nc_type element = singlePrecision ? NC_FLOAT : NC_DOUBLE;
    const std::size_t size = singlePrecision ? sizeof(float) : sizeof(double);
    nc_type type = element;
    if (components > 1) {
      REQUIRE(nc_def_compound(file, components * size, "node", &type) == NC_NOERR);
      for (std::size_t c = 0; c < components; ++c) {
        const std::string member = "c" + std::to_string(c);
        REQUIRE(nc_insert_compound(file, type, member.c_str(), c * size, element) == NC_NOERR);
      }
    }
    std::vector<int> coordinates(axes.size());
    for (std::size_t d = 0; d < axes.size(); ++d) {
      if (axes[d].given) {
        REQUIRE(nc_def_var(file, axes[d].name.c_str(), NC_DOUBLE, 1, &dims[d], &coordinates[d]) ==
                NC_NOERR);
      }
    }
    int data = 0;
    REQUIRE(nc_def_var(
                file, variable.c_str(), type, static_cast<int>(axes.size()), dims.data(), &data) ==
            NC_NOERR);
    REQUIRE(nc_enddef(file) == NC_NOERR);
    for (std::size_t d = 0; d < axes.size(); ++d) {
      if (axes[d].given) {
        REQUIRE(nc_put_var_double(file, coordinates[d], axes[d].nodes.data()) == NC_NOERR);
      }
    }
    std::vector<float> singles(values.size());
    std::ranges::transform(
        values, singles.begin(), [](double value) { return static_cast<float>(value); });
    REQUIRE(nc_put_var(file,
                       data,
                       singlePrecision ? static_cast<const void*>(singles.data())
                                       : static_cast<const void*>(values.data())) == NC_NOERR);
    REQUIRE(nc_close(file) == NC_NOERR);
  }
  ~GridFile() { static_cast<void>(std::remove(path_.c_str())); }
  GridFile(const GridFile&) = delete;
  GridFile& operator=(const GridFile&) = delete;
  GridFile(GridFile&&) = delete;
  GridFile& operator=(GridFile&&) = delete;

  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  std::string path_;
};

/// The values of the nodes of `view`, axis 0 fastest, the components of a node side by side.
inline std::vector<double> valuesOf(const df::ArrayView& view) {
  std::vector<double> values;
  std::array<unsigned, df::MaxGridDimensions> at{};
  unsigned d = 0;
  while (d < view.dimensions) {
    std::size_t node = 0;
    for (unsigned k = 0; k < view.dimensions; ++k) {
      node += at[k] * view.stride[k];
    }
    for (unsigned c = 0; c < view.components; ++c) {
      const std::size_t place = node + c * view.componentStride;
      values.push_back(view.type == df::ElementType::Float
                           ? static_cast<double>(static_cast<const float*>(view.data)[place])
                           : static_cast<const double*>(view.data)[place]);
    }
    for (d = 0; d < view.dimensions && ++at[d] == view.num[d]; ++d) {
      at[d] = 0;
    }
  }
  return values;
}

} // namespace asagilitetest

using namespace asagilitetest;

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

  constexpr std::size_t Interval = Resident - 2 - 2;
  std::uint64_t revision = grid.revision();
  for (std::size_t slice = 0; slice + Interval < Slices; slice += Interval) {
    const auto update = static_cast<double>(slice);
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
    for (std::size_t quarter = 0; quarter <= 4 * Interval; ++quarter) {
      const double time = update + 0.25 * static_cast<double>(quarter);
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
      CHECK(interval.value() == doctest::Approx(static_cast<double>(resident - 2 - 2)));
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
  static_cast<void>(std::remove(path.c_str()));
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
        return "dataset " + name + R"( (kind = "asagi", path = ")" + path +
               R"(", components = ("v"), interpolation = "linear")" + rest + ")\n";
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
  static_cast<void>(std::remove(path.c_str()));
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
  const std::vector<Material> values = {{.rho = 2600.0F, .mu = 1.0F, .lambda = 2.0F},
                                        {.rho = 2700.0F, .mu = 3.0F, .lambda = 4.0F}};
  REQUIRE(nc_put_var_float(file, x, xs.data()) == NC_NOERR);
  REQUIRE(nc_put_var(file, data, values.data()) == NC_NOERR);
  REQUIRE(nc_close(file) == NC_NOERR);

  df::AsagiLiteGrid grid;
  REQUIRE(
      grid.open(path, "data", df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt) ==
      df::AsagiLiteGrid::Error::Success);
  static_cast<void>(std::remove(path.c_str()));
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
    // an axis that decreases is turned round, and one at equal distances may be knots as well
    df::AsagiLiteGrid grid;
    REQUIRE(open(grid, "up", {AxisKind::Knots, AxisKind::Knots}) ==
            df::AsagiLiteGrid::Error::Success);
    const df::ArrayView* view = grid.arrayView();
    REQUIRE(view->knots[1] != nullptr);
    CHECK(view->knots[1][0] == 1.0);
    CHECK(view->knots[1][2] == 3.0);
    CHECK(valuesOf(*view) == std::vector<double>{2900.0, 3300.0, 2500.0, 2650.0, 2000.0, 2100.0});
  }
  {
    // declarations that are not the file's: nodes at different distances which are not said to be,
    // and another number of axes
    df::AsagiLiteGrid grid;
    CHECK(open(grid, "rho", {}) == df::AsagiLiteGrid::Error::BadAxes);
    CHECK(open(grid, "rho", {AxisKind::Knots, AxisKind::Uniform}) ==
          df::AsagiLiteGrid::Error::BadAxes);
    CHECK(open(grid, "rho", {AxisKind::Knots}) == df::AsagiLiteGrid::Error::BadAxes);
    CHECK(open(grid, "up", {}) == df::AsagiLiteGrid::Error::Success);
  }
  static_cast<void>(std::remove(path.c_str()));
}

TEST_CASE("Datafield AsagiLite: an axis whose coordinates decrease is turned round") {
  // the same grid in a file whose axes increase, and in files of which some decrease, which have
  // their values in the opposite order along these: read, they are one grid
  const std::vector<std::vector<double>> nodes = {
      {-10.0, -7.0, -1.0, 0.0}, {0.0, 1.0, 2.0}, {0.0, 0.5, 1.0, 1.5, 2.0}};
  const std::vector<std::string> names = {"z", "y", "x"};
  using df::AxisKind;
  for (const bool single : {false, true}) {
    for (const std::size_t components : {1, 2}) {
      std::vector<double> expected;
      df::ArrayView up;
      df::AsagiLiteGrid first;
      for (unsigned turned = 0; turned < 8; ++turned) {
        CAPTURE(single);
        CAPTURE(components);
        CAPTURE(turned);
        const auto down = [&](std::size_t d) { return ((turned >> d) & 1U) != 0; };
        std::vector<FileAxis> axes;
        for (std::size_t d = 0; d < 3; ++d) {
          axes.push_back(FileAxis{.name = names[d], .nodes = nodes[d]});
          if (down(d)) {
            std::reverse(axes[d].nodes.begin(), axes[d].nodes.end());
          }
        }
        std::vector<double> values;
        for (std::size_t k = 0; k < 4; ++k) {
          for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t i = 0; i < 5; ++i) {
              const std::size_t node =
                  ((down(0) ? 3 - k : k) * 3 + (down(1) ? 2 - j : j)) * 5 + (down(2) ? 4 - i : i);
              for (std::size_t c = 0; c < components; ++c) {
                values.push_back(static_cast<double>(10 * node + c));
              }
            }
          }
        }
        const GridFile file("v", axes, values, single);
        df::AsagiLiteGrid other;
        df::AsagiLiteGrid& grid = turned == 0 ? first : other;
        REQUIRE(grid.open(file.path(),
                          "v",
                          df::Interpolation::Linear,
                          df::BoundaryMode::Clamp,
                          std::nullopt,
                          {AxisKind::Uniform, AxisKind::Uniform, AxisKind::Knots}) ==
                df::AsagiLiteGrid::Error::Success);
        const df::ArrayView* view = grid.arrayView();
        REQUIRE(view != nullptr);
        REQUIRE(view->dimensions == 3);
        REQUIRE(view->components == components);
        if (turned == 0) {
          up = *view;
          expected = values;
        }
        CHECK(valuesOf(*view) == expected);
        for (unsigned d = 0; d < 3; ++d) {
          CHECK(view->min[d] == up.min[d]);
          CHECK(view->deltaInv[d] == up.deltaInv[d]);
        }
        CHECK(view->min[0] == 0.0);
        CHECK(view->deltaInv[0] == 2.0);
        CHECK(view->min[2] == -10.0);
        for (std::size_t k = 0; k < 4; ++k) {
          CHECK(view->knots[2][k] == nodes[0][k]);
        }
        CHECK(view->inverseSpacings[2][1] == 1.0 / 6.0);

        // and what the walker of easi's files sees of it
        const auto described = df::asagiAxesOf(file.path(), "v");
        REQUIRE(described.has_value());
        REQUIRE(described->size() == 3);
        for (std::size_t d = 0; d < 3; ++d) {
          const auto& axis = (*described)[d];
          CHECK(axis.nodes == nodes[2 - d].size());
          CHECK(axis.kind == std::optional(d == 2 ? AxisKind::Knots : AxisKind::Uniform));
          CHECK(axis.lower == nodes[2 - d].front());
          CHECK(axis.upper == nodes[2 - d].back());
        }
      }
    }
  }
}

TEST_CASE("Datafield AsagiLite: a window over a file whose axis in space decreases") {
  // z(t, x) = t + 10 x at t = 0, 1, ... and x = 1, 0
  constexpr std::size_t Slices = 12;
  std::vector<double> times;
  std::vector<double> values;
  for (std::size_t i = 0; i < Slices; ++i) {
    times.push_back(static_cast<double>(i));
    values.push_back(static_cast<double>(i) + 10.0);
    values.push_back(static_cast<double>(i));
  }
  const GridFile file(
      "z", {{.name = "t", .nodes = times}, {.name = "x", .nodes = {1.0, 0.0}}}, values);
  df::AsagiLiteGrid grid;
  REQUIRE(grid.open(file.path(), "z", df::Interpolation::Linear, df::BoundaryMode::Clamp, 1) ==
          df::AsagiLiteGrid::Error::Success);
  REQUIRE(grid.resizeWindow(5) == df::AsagiLiteGrid::Error::Success);
  // forward, a jump over the window, and back
  for (const double time : {0.0, 1.0, 2.0, 3.5, 10.5, 9.0, 1.25}) {
    CAPTURE(time);
    REQUIRE(grid.advanceTo(time) == df::AsagiLiteGrid::Error::Success);
    for (const double x : {0.0, 0.25, 1.0}) {
      const double point[2] = {x, time};
      double value = 0;
      grid.sample(point, &value);
      CHECK(value == time + 10.0 * x);
    }
  }
}

TEST_CASE("Datafield AsagiLite: the nodes of a dimension without coordinates count from zero") {
  // z(y, x), of which the file says where the nodes are for both, one or none of its dimensions
  const std::vector<double> y = {5.0, 7.0, 9.0};
  const std::vector<double> x = {2.0, 4.0, 6.0, 8.0};
  std::vector<double> values;
  values.reserve(12);
  for (std::size_t k = 0; k < 12; ++k) {
    values.push_back(static_cast<double>(k));
  }
  for (const bool withY : {true, false}) {
    for (const bool withX : {true, false}) {
      CAPTURE(withY);
      CAPTURE(withX);
      const GridFile file(
          "z",
          {{.name = "y", .nodes = y, .given = withY}, {.name = "x", .nodes = x, .given = withX}},
          values);
      df::AsagiLiteGrid grid;
      REQUIRE(
          grid.open(
              file.path(), "z", df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt) ==
          df::AsagiLiteGrid::Error::Success);
      const df::ArrayView* view = grid.arrayView();
      REQUIRE(view != nullptr);
      REQUIRE(view->dimensions == 2);
      CHECK(view->components == 1);
      CHECK(view->min[0] == (withX ? 2.0 : 0.0));
      CHECK(view->deltaInv[0] == (withX ? 0.5 : 1.0));
      CHECK(view->min[1] == (withY ? 5.0 : 0.0));
      CHECK(view->deltaInv[1] == (withY ? 0.5 : 1.0));
      // in the middle of the cell from node 1 of y and node 2 of x on
      const double point[2] = {withX ? 7.0 : 2.5, withY ? 8.0 : 1.5};
      double value = 0;
      grid.sample(point, &value);
      CHECK(value == 8.5);
      const auto axes = df::asagiAxesOf(file.path(), "z");
      REQUIRE(axes.has_value());
      REQUIRE(axes->size() == 2);
      CHECK((*axes)[0].lower == (withX ? 2.0 : 0.0));
      CHECK((*axes)[0].upper == (withX ? 8.0 : 3.0));
      CHECK((*axes)[1].lower == (withY ? 5.0 : 0.0));
      CHECK((*axes)[1].upper == (withY ? 9.0 : 2.0));
      // the names of the dimensions are the file's in any case
      CHECK(grid.axisInfo()[0].dimension == "x");
      CHECK(grid.axisInfo()[1].dimension == "y");
    }
  }
  // knots are the coordinates of the file, which has none here
  const GridFile without(
      "z", {{.name = "y", .nodes = y}, {.name = "x", .nodes = x, .given = false}}, values);
  df::AsagiLiteGrid grid;
  CHECK(grid.open(without.path(),
                  "z",
                  df::Interpolation::Linear,
                  df::BoundaryMode::Clamp,
                  std::nullopt,
                  {df::AxisKind::Knots, df::AxisKind::Uniform}) ==
        df::AsagiLiteGrid::Error::BadAxes);
}

TEST_CASE("Datafield AsagiLite: a variable that has the name of a dimension") {
  std::vector<double> values;
  values.reserve(12);
  for (std::size_t k = 0; k < 12; ++k) {
    values.push_back(static_cast<double>(k));
  }
  const auto open = [](df::AsagiLiteGrid& grid, const std::string& path, const std::string& name) {
    return grid.open(path, name, df::Interpolation::Linear, df::BoundaryMode::Clamp, std::nullopt);
  };
  {
    // of its second one: netCDF-4 keeps the variable apart from the scale of the dimension
    const GridFile file("x",
                        {{.name = "y", .nodes = {5.0, 7.0, 9.0}},
                         {.name = "x", .nodes = {0.0, 1.0, 2.0, 3.0}, .given = false}},
                        values);
    df::AsagiLiteGrid grid;
    REQUIRE(open(grid, file.path(), "x") == df::AsagiLiteGrid::Error::Success);
    const df::ArrayView* view = grid.arrayView();
    REQUIRE(view->dimensions == 2);
    CHECK(valuesOf(*view) == values);
    CHECK(view->min[1] == 5.0);
    CHECK(df::asagiValuesOf(file.path(), "x") == std::optional<std::size_t>(12));
  }
  {
    // of its first one: the variable is the scale of this dimension itself, to which HDF5 attaches
    // none, so that the file does not say where the nodes of its other dimensions are
    const GridFile file("y",
                        {{.name = "y", .nodes = {5.0, 7.0, 9.0}, .given = false},
                         {.name = "x", .nodes = {0.0, 1.0, 2.0, 3.0}}},
                        values);
    df::AsagiLiteGrid grid;
    CHECK(open(grid, file.path(), "y") == df::AsagiLiteGrid::Error::BadAxes);
    CHECK_FALSE(df::asagiAxesOf(file.path(), "y").has_value());
  }
}

TEST_CASE("Datafield AsagiLite: the declaration of an axis has to be that of the file") {
  using df::AxisKind;
  using Error = df::AsagiLiteGrid::Error;
  constexpr double Nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double Inf = std::numeric_limits<double>::infinity();
  struct Case {
    std::vector<double> nodes;
    std::vector<AxisKind> axes;
    bool time;
    Error expected;
    std::optional<AxisKind> kind;
  };
  const std::vector<Case> cases = {
      // at equal distances, one node too, which may be declared knots as well
      {.nodes = {0, 1, 2, 3},
       .axes = {},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      {.nodes = {3, 2, 1, 0},
       .axes = {AxisKind::Uniform},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      {.nodes = {0, 1, 2, 3},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      {.nodes = {5},
       .axes = {},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      {.nodes = {5},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      // the rounding of a file that has few digits
      {.nodes = {0, 0.3333, 0.6667, 1},
       .axes = {},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      // at different ones, up and down
      {.nodes = {0, 1, 3},
       .axes = {},
       .time = false,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      {.nodes = {0, 1, 3},
       .axes = {AxisKind::Uniform},
       .time = false,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      {.nodes = {0, 1, 3},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Knots},
      {.nodes = {3, 1, 0},
       .axes = {},
       .time = false,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      {.nodes = {3, 1, 0},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::Success,
       .kind = AxisKind::Knots},
      // the first distance is the mean of all of them
      {.nodes = {0, 1, 1.5, 3, 4},
       .axes = {},
       .time = false,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      // coordinates of no axis
      {.nodes = {0, 1, 1, 3},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::BadAxes,
       .kind = std::nullopt},
      {.nodes = {0, 2, 1, 3.5},
       .axes = {},
       .time = false,
       .expected = Error::BadAxes,
       .kind = std::nullopt},
      {.nodes = {0, 1, 0},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::BadAxes,
       .kind = std::nullopt},
      {.nodes = {0, Nan, 2},
       .axes = {},
       .time = false,
       .expected = Error::BadAxes,
       .kind = std::nullopt},
      {.nodes = {0, 1, Inf},
       .axes = {AxisKind::Knots},
       .time = false,
       .expected = Error::BadAxes,
       .kind = std::nullopt},
      // a time axis increases at equal distances
      {.nodes = {0, 1, 2},
       .axes = {},
       .time = true,
       .expected = Error::Success,
       .kind = AxisKind::Uniform},
      {.nodes = {2, 1, 0},
       .axes = {},
       .time = true,
       .expected = Error::BadAxes,
       .kind = AxisKind::Uniform},
      {.nodes = {0, 1, 3},
       .axes = {},
       .time = true,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      {.nodes = {0, 1, 3},
       .axes = {AxisKind::Knots},
       .time = true,
       .expected = Error::BadAxes,
       .kind = AxisKind::Knots},
      {.nodes = {0, 1, 2},
       .axes = {AxisKind::Knots},
       .time = true,
       .expected = Error::BadAxes,
       .kind = AxisKind::Uniform},
  };
  for (std::size_t k = 0; k < cases.size(); ++k) {
    CAPTURE(k);
    const auto& [nodes, axes, time, expected, kind] = cases[k];
    const GridFile file(
        "v", {{.name = "a", .nodes = nodes}}, std::vector<double>(nodes.size(), 1.0));
    df::AsagiLiteGrid grid;
    CHECK(grid.open(file.path(),
                    "v",
                    df::Interpolation::Linear,
                    df::BoundaryMode::Clamp,
                    time ? std::optional(0) : std::nullopt,
                    axes) == expected);
    const auto described = df::asagiAxesOf(file.path(), "v");
    REQUIRE(described.has_value());
    REQUIRE(described.value().size() == 1);
    CHECK(described.value()[0].kind == kind);
  }
}

namespace asagilitetest {

/// The formats of a file that netCDF writes, by the mode of nc_create: NetCDF-4, and the three
/// versions of the classic format, 1, 2 and 5.
inline const std::vector<int>& fileFormats() {
  static const std::vector<int> Formats = {NC_NETCDF4, 0, NC_64BIT_OFFSET, NC_64BIT_DATA};
  return Formats;
}

/// Whether the netCDF of this build writes the format `mode` (version 5 is optional).
inline bool writesFormat(int mode) {
  const std::string path = "seissol-test-asagilite-format-" + std::to_string(::getpid()) + ".nc";
  int file = 0;
  const bool writes = nc_create(path.c_str(), mode, &file) == NC_NOERR;
  if (writes) {
    nc_close(file);
  }
  static_cast<void>(std::remove(path.c_str()));
  return writes;
}

/// The bytes of a file, and a file of bytes.
inline std::string bytesOf(const std::string& path) {
  std::ifstream stream(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
}
inline void writeBytes(const std::string& path, const std::string& bytes) {
  std::ofstream(path, std::ios::binary)
      .write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

/// A file in the format `mode` with what the header of the classic format may have: the variables
/// rho, of floats, mu, of doubles, and count, of integers, over t, z, y and x, with the value
/// 1000 t + 100 z + 10 y + x at a node; coordinates of three types for t (2, 4, ...), z (30, 20 and
/// 10) and y (0.5, 1, ...), and for x none, but another variable of this name; variables that do
/// not fill four bytes; a single value; and attributes. Its times are its records if `unlimited`.
/// Removed at the end of the scope.
class MixedFile {
  public:
  static constexpr std::array<std::size_t, 4> Nodes = {5, 3, 4, 2};

  MixedFile(int mode, bool unlimited)
      : path_("seissol-test-asagilite-mixed-" + std::to_string(::getpid()) + ".nc") {
    const auto ok = [](int status) { REQUIRE(status == NC_NOERR); };
    int file = 0;
    ok(nc_create(path_.c_str(), mode, &file));
    std::array<int, 4> dims{};
    ok(nc_def_dim(file, "t", unlimited ? NC_UNLIMITED : Nodes[0], dims.data()));
    ok(nc_def_dim(file, "z", Nodes[1], &dims[1]));
    ok(nc_def_dim(file, "y", Nodes[2], &dims[2]));
    ok(nc_def_dim(file, "x", Nodes[3], &dims[3]));
    const std::array<double, 3> range = {-1.0, 0.0, 1.0};
    ok(nc_put_att_text(file, NC_GLOBAL, "title", 5, "mixed"));
    ok(nc_put_att_double(file, NC_GLOBAL, "range", NC_SHORT, range.size(), range.data()));
    std::array<int, 9> variables{};
    auto& [flag, t, z, y, x, rho, mu, count, single] = variables;
    ok(nc_def_var(file, "flag", NC_BYTE, 1, dims.data(), &flag));
    ok(nc_def_var(file, "t", NC_SHORT, 1, dims.data(), &t));
    ok(nc_def_var(file, "z", NC_INT, 1, &dims[1], &z));
    ok(nc_def_var(file, "y", NC_FLOAT, 1, &dims[2], &y));
    ok(nc_def_var(file, "x", NC_DOUBLE, 2, &dims[2], &x));
    ok(nc_def_var(file, "rho", NC_FLOAT, 4, dims.data(), &rho));
    ok(nc_def_var(file, "mu", NC_DOUBLE, 4, dims.data(), &mu));
    ok(nc_def_var(file, "count", NC_INT, 4, dims.data(), &count));
    ok(nc_def_var(file, "single", NC_DOUBLE, 0, nullptr, &single));
    ok(nc_put_att_text(file, t, "units", 1, "s"));
    ok(nc_put_att_double(file, t, "valid_range", NC_DOUBLE, range.size(), range.data()));
    ok(nc_put_att_text(file, z, "positive", 2, "up"));
    ok(nc_put_att_text(file, z, "standard_name", 6, "height"));
    // with the zero at its end
    ok(nc_put_att_text(file, y, "units", 3, "km"));
    ok(nc_enddef(file));
    const std::array<std::size_t, 4> start{};
    const std::array<double, 5> times = {2.0, 4.0, 6.0, 8.0, 10.0};
    const std::array<double, 3> heights = {30.0, 20.0, 10.0};
    const std::array<double, 4> places = {0.5, 1.0, 1.5, 2.0};
    const std::array<double, 8> others = {9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0};
    ok(nc_put_vara_double(file, flag, start.data(), Nodes.data(), times.data()));
    ok(nc_put_vara_double(file, t, start.data(), Nodes.data(), times.data()));
    ok(nc_put_var_double(file, z, heights.data()));
    ok(nc_put_var_double(file, y, places.data()));
    ok(nc_put_var_double(file, x, others.data()));
    ok(nc_put_var_double(file, single, others.data()));
    std::vector<double> values;
    values.reserve(Nodes[0] * Nodes[1] * Nodes[2] * Nodes[3]);
    for (std::size_t k = 0; k < Nodes[0] * Nodes[1] * Nodes[2] * Nodes[3]; ++k) {
      values.push_back(valueAt(k / 24, k / 8 % 3, k / 2 % 4, k % 2));
    }
    for (const int variable : {rho, mu, count}) {
      ok(nc_put_vara_double(file, variable, start.data(), Nodes.data(), values.data()));
    }
    ok(nc_close(file));
  }
  ~MixedFile() { static_cast<void>(std::remove(path_.c_str())); }
  MixedFile(const MixedFile&) = delete;
  MixedFile& operator=(const MixedFile&) = delete;
  MixedFile(MixedFile&&) = delete;
  MixedFile& operator=(MixedFile&&) = delete;

  static double valueAt(std::size_t t, std::size_t z, std::size_t y, std::size_t x) {
    return static_cast<double>(1000 * t + 100 * z + 10 * y + x);
  }

  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  std::string path_;
};

} // namespace asagilitetest

TEST_CASE("Datafield AsagiLite: a grid in the classic format of NetCDF") {
  for (const int format : fileFormats()) {
    if (!writesFormat(format)) {
      MESSAGE("this netCDF does not write the format ", format);
      continue;
    }
    for (const bool unlimited : {true, false}) {
      CAPTURE(format);
      CAPTURE(unlimited);
      const MixedFile file(format, unlimited);
      for (const std::string variable : {"rho", "mu"}) {
        CAPTURE(variable);
        df::AsagiLiteGrid grid;
        REQUIRE(grid.open(file.path(), variable) == df::AsagiLiteGrid::Error::Success);
        const df::ArrayView* view = grid.arrayView();
        REQUIRE(view != nullptr);
        REQUIRE(view->dimensions == 4);
        CHECK(view->components == 1);
        CHECK(view->type == (variable == "rho" ? df::ElementType::Float : df::ElementType::Double));
        // x, y, z and t: x has no coordinates, and those of z decrease in the file
        CHECK(std::vector<unsigned>(view->num, view->num + 4) == std::vector<unsigned>{2, 4, 3, 5});
        CHECK(std::vector<double>(view->min, view->min + 4) ==
              std::vector<double>{0.0, 0.5, 10.0, 2.0});
        CHECK(std::vector<double>(view->deltaInv, view->deltaInv + 4) ==
              std::vector<double>{1.0, 2.0, 0.1, 0.5});
        std::vector<double> expected;
        expected.reserve(120);
        for (std::size_t k = 0; k < 120; ++k) {
          expected.push_back(MixedFile::valueAt(k / 24, 2 - k / 8 % 3, k / 2 % 4, k % 2));
        }
        CHECK(valuesOf(*view) == expected);
        const auto axes = grid.axisInfo();
        REQUIRE(axes.size() == 4);
        CHECK(axes[0].dimension == "x");
        CHECK(axes[0].units.empty());
        CHECK(axes[1].dimension == "y");
        CHECK(axes[1].units == "km");
        CHECK(axes[2].dimension == "z");
        CHECK(axes[2].positive == "up");
        CHECK(axes[2].standardName == "height");
        CHECK(axes[3].dimension == "t");
        CHECK(axes[3].units == "s");
        CHECK(df::asagiValuesOf(file.path(), variable) == std::optional<std::size_t>(120));
        const auto described = df::asagiAxesOf(file.path(), variable);
        REQUIRE(described.has_value());
        REQUIRE(described->size() == 4);
        CHECK((*described)[2].lower == 10.0);
        CHECK((*described)[2].upper == 30.0);
        CHECK((*described)[3].nodes == 5);

        // a window of the times, which reads the slices as it moves
        df::AsagiLiteGrid sliding;
        REQUIRE(
            sliding.open(
                file.path(), variable, df::Interpolation::Nearest, df::BoundaryMode::Clamp, 3) ==
            df::AsagiLiteGrid::Error::Success);
        REQUIRE(sliding.resizeWindow(4) == df::AsagiLiteGrid::Error::Success);
        for (const double time : {2.0, 6.0, 10.0, 4.0}) {
          CAPTURE(time);
          REQUIRE(sliding.advanceTo(time) == df::AsagiLiteGrid::Error::Success);
          const std::array<double, 4> point = {1.0, 1.5, 20.0, time};
          double value = 0.0;
          sliding.sample(point.data(), &value);
          CHECK(value == MixedFile::valueAt(static_cast<std::size_t>(time / 2.0) - 1, 1, 2, 1));
        }
      }
      const auto errorOf = [&](const std::string& variable) {
        df::AsagiLiteGrid grid;
        return grid.open(file.path(), variable);
      };
      CHECK(errorOf("count") == df::AsagiLiteGrid::Error::BadElementType);
      CHECK(errorOf("single") == df::AsagiLiteGrid::Error::BadRank);
      CHECK(errorOf("nothing") == df::AsagiLiteGrid::Error::IoError);
      std::string problem;
      CHECK_FALSE(df::asagiAxesOf(file.path(), "nothing", &problem).has_value());
      CHECK(problem == "the file has no variable nothing");
      CHECK_FALSE(df::asagiAxesOf(file.path(), "single", &problem).has_value());
      CHECK(problem == "the variable has 0 dimensions, not 1 to 4");
    }
  }
}

TEST_CASE("Datafield AsagiLite: coordinates of every type of NetCDF") {
  struct Case {
    nc_type type;
    /// whether version 5 of the classic format and NetCDF-4 only have it
    bool late;
    double first;
  };
  const double large = 0x1.0p+40;
  const std::vector<Case> cases = {{.type = NC_BYTE, .late = false, .first = -3.0},
                                   {.type = NC_SHORT, .late = false, .first = -300.0},
                                   {.type = NC_INT, .late = false, .first = -70000.0},
                                   {.type = NC_FLOAT, .late = false, .first = -0.5},
                                   {.type = NC_DOUBLE, .late = false, .first = 0.1},
                                   {.type = NC_UBYTE, .late = true, .first = 200.0},
                                   {.type = NC_USHORT, .late = true, .first = 60000.0},
                                   {.type = NC_UINT, .late = true, .first = 4e9},
                                   {.type = NC_INT64, .late = true, .first = -large},
                                   {.type = NC_UINT64, .late = true, .first = large}};
  const std::string path = "seissol-test-asagilite-types-" + std::to_string(::getpid()) + ".nc";
  const auto ok = [](int status) { REQUIRE(status == NC_NOERR); };
  for (const int format : fileFormats()) {
    if (!writesFormat(format)) {
      continue;
    }
    CAPTURE(format);
    for (const auto& [type, late, first] : cases) {
      if (late && (format == 0 || format == NC_64BIT_OFFSET)) {
        continue;
      }
      CAPTURE(type);
      int file = 0;
      int dim = 0;
      int coordinates = 0;
      int data = 0;
      ok(nc_create(path.c_str(), format, &file));
      ok(nc_def_dim(file, "a", 3, &dim));
      ok(nc_def_var(file, "a", type, 1, &dim, &coordinates));
      ok(nc_def_var(file, "v", NC_FLOAT, 1, &dim, &data));
      ok(nc_enddef(file));
      const std::array<double, 3> nodes = {first, first + 2.0, first + 4.0};
      ok(nc_put_var_double(file, coordinates, nodes.data()));
      ok(nc_put_var_double(file, data, nodes.data()));
      ok(nc_close(file));
      const auto axes = df::asagiAxesOf(path, "v");
      REQUIRE(axes.has_value());
      REQUIRE(axes.value().size() == 1);
      CHECK(axes.value()[0].kind == df::AxisKind::Uniform);
      CHECK(axes.value()[0].lower == first);
      CHECK(axes.value()[0].upper == first + 4.0);

      if (format == NC_NETCDF4) {
        continue;
      }
      // alone in the records of a file, a variable does not fill up to four bytes in each
      ok(nc_create(path.c_str(), format, &file));
      ok(nc_def_dim(file, "a", NC_UNLIMITED, &dim));
      ok(nc_def_var(file, "a", type, 1, &dim, &coordinates));
      ok(nc_enddef(file));
      const std::size_t start = 0;
      const std::size_t count = nodes.size();
      ok(nc_put_vara_double(file, coordinates, &start, &count, nodes.data()));
      ok(nc_close(file));
      const auto alone = df::openGridVariable(path, "a");
      REQUIRE(alone != nullptr);
      CHECK(alone->shape() == std::vector<std::size_t>{3});
      CHECK(alone->dimension(0).coordinates == std::vector<double>(nodes.begin(), nodes.end()));
    }
  }
  // a text is no coordinates: the nodes count from zero
  int file = 0;
  int dim = 0;
  int text = 0;
  int data = 0;
  ok(nc_create(path.c_str(), NC_CLOBBER, &file));
  ok(nc_def_dim(file, "a", 3, &dim));
  ok(nc_def_var(file, "a", NC_CHAR, 1, &dim, &text));
  ok(nc_def_var(file, "v", NC_FLOAT, 1, &dim, &data));
  ok(nc_enddef(file));
  ok(nc_put_var_text(file, text, "abc"));
  ok(nc_close(file));
  const auto axes = df::asagiAxesOf(path, "v");
  REQUIRE(axes.has_value());
  CHECK(axes.value()[0].lower == 0.0);
  CHECK(axes.value()[0].upper == 2.0);
  static_cast<void>(std::remove(path.c_str()));
}

TEST_CASE("Datafield AsagiLite: a file in the classic format that is not whole") {
  const std::string path = "seissol-test-asagilite-broken-" + std::to_string(::getpid()) + ".nc";
  const auto problemOf = [&](const std::string& bytes, const std::string& variable) {
    writeBytes(path, bytes);
    std::string problem;
    const auto opened = df::openGridVariable(path, variable, &problem);
    CHECK((opened == nullptr) == !problem.empty());
    return problem;
  };
  const std::string records = bytesOf(MixedFile(0, true).path());
  const std::string fixed = bytesOf(MixedFile(0, false).path());

  // as a program writes it into a stream, without the number of records
  std::string streamed = records;
  streamed.replace(4, 4, "\xff\xff\xff\xff");
  REQUIRE(problemOf(streamed, "mu").empty());
  const auto variable = df::openGridVariable(path, "mu");
  REQUIRE(variable != nullptr);
  CHECK(variable->shape() == std::vector<std::size_t>{5, 3, 4, 2});
  std::vector<double> values(24);
  REQUIRE(variable->read(4, 1, values.data()));
  CHECK(values.back() == MixedFile::valueAt(4, 2, 3, 1));
  CHECK_FALSE(variable->read(5, 1, values.data()));

  // more records than there are, and a file that ends too soon: in the values, in the header,
  // and in the magic
  std::string more = records;
  more[7] = 6;
  CHECK(problemOf(more, "rho") == "the file ends before the values of the variable rho do");
  CHECK(problemOf(fixed.substr(0, fixed.size() - 500), "count") ==
        "the file ends before the values of the variable count do");
  CHECK(problemOf(fixed.substr(0, 100), "rho") == "the file ends in the middle of its header");
  CHECK(problemOf(fixed.substr(0, 3), "rho") ==
        "the file is neither HDF5, as NetCDF-4 is, nor in the classic format of NetCDF");
  std::string tag = fixed;
  tag[11] = 9;
  CHECK(problemOf(tag, "rho") == "the file has a header that is not of the format");
  static_cast<void>(std::remove(path.c_str()));
  std::string problem;
  CHECK(df::openGridVariable(path, "rho", &problem) == nullptr);
  CHECK(problem == "there is no such file, or it cannot be read");

  // whatever the header says, a variable that opens has all its values in the file
  std::uint64_t state = 0x9e3779b97f4a7c15ULL;
  const auto next = [&state](std::uint64_t below) {
    state ^= state << 13U;
    state ^= state >> 7U;
    state ^= state << 17U;
    return static_cast<std::size_t>(state % below);
  };
  std::size_t opens = 0;
  for (std::size_t k = 0; k < 1000; ++k) {
    CAPTURE(k);
    std::string bytes = k % 2 == 0 ? records : fixed;
    for (std::size_t changes = 1 + next(3); changes > 0; --changes) {
      bytes[next(800)] = static_cast<char>(next(3) == 0 ? next(256) : next(16));
    }
    writeBytes(path, bytes);
    const auto opened = df::openGridVariable(path, k % 3 == 0 ? "rho" : "mu");
    if (opened == nullptr || !opened->elementType().has_value() || opened->shape().empty()) {
      continue;
    }
    ++opens;
    std::size_t size = opened->elementType() == df::ElementType::Float ? 4 : 8;
    for (const std::size_t nodes : opened->shape()) {
      size *= nodes;
    }
    REQUIRE(size <= bytes.size());
    std::vector<char> read(size);
    CHECK(opened->read(0, opened->shape().front(), read.data()));
    for (std::size_t d = 0; d < opened->shape().size(); ++d) {
      CHECK(opened->dimension(d).coordinates.size() <= bytes.size());
    }
  }
  CHECK(opens > 100);
  static_cast<void>(std::remove(path.c_str()));
}

} // namespace seissol::unit_test
