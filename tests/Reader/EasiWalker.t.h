// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Concat.h"
#include "Expr/Backend.h"
#include "Expr/Interp.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Expr/Sha256.h"
#include "Reader/Datafield/AsagiModule.h"
#include "Reader/Datafield/AsagiReader.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/ScecGrid.h"
#include "Reader/Scripting/CompiledReader.h"
#include "Reader/Scripting/DataTable.h"
#include "Reader/Scripting/EasiReader.h"
#include "Reader/Scripting/EasiSpecial.h"
#include "Reader/Scripting/EasiWalker.h"
#include "Reader/Scripting/ImpalaToLua.h"
#include "Reader/Scripting/ReaderBuilder.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <easi/Component.h>
#include <easi/YAMLParser.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <netcdf.h>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <utils/env.h>
#include <vector>

#ifdef USE_ASAGI
#include <asagi.h>
#endif

#if __has_include(<easi/util/ImpalaHandler.h>)
#include <easi/util/ImpalaHandler.h>
#define SEISSOL_TEST_EASI_IMPALA_TO_LUA
#endif

namespace seissol::unit_test {

namespace easiwalkertest {

namespace sc = reader::scripting;

/// Whether easi samples a grid as the walker does: easi 1.7 and later (InterpolationKernel.h, which
/// Reader/Datafield/Interpolation.h ports), with cubic interpolation. An earlier easi interpolates
/// linearly within a few ulp of it.
#if defined(EASI_VERSION_MAJOR) && defined(EASI_VERSION_MINOR) &&                                  \
    (EASI_VERSION_MAJOR > 1 || (EASI_VERSION_MAJOR == 1 && EASI_VERSION_MINOR >= 7))
constexpr bool EasiKernel = true;
#else
constexpr bool EasiKernel = false;
#endif
/// The ulp the linear interpolation of a grid is from easi's.
constexpr double GridUlps = EasiKernel ? 0.0 : 4.0;

/// A directory of easi files for one test, removed at the end of the scope.
class Files {
  public:
  Files() {
    directory_ =
        std::filesystem::temp_directory_path() /
        ("seissol-easiwalker-" + std::to_string(::getpid()) + "-" + std::to_string(counter()++));
    std::filesystem::create_directories(directory_);
  }
  ~Files() {
    std::error_code error;
    std::filesystem::remove_all(directory_, error);
  }
  Files(const Files&) = delete;
  Files& operator=(const Files&) = delete;
  Files(Files&&) = delete;
  Files& operator=(Files&&) = delete;

  // some want the file only
  // NOLINTNEXTLINE(modernize-use-nodiscard)
  std::string write(const std::string& name, const std::string& text) const {
    const auto path = directory_ / name;
    std::ofstream(path) << text;
    return path.string();
  }
  [[nodiscard]] std::string path(const std::string& name) const {
    return (directory_ / name).string();
  }

  private:
  static int& counter() {
    static int count = 0;
    return count;
  }
  std::filesystem::path directory_;
};

/// The points: x, y and z over [-lo, hi] each, the corners and the planes of the filters among
/// them, and the groups 1 to 3.
struct Points {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<double> group;
  [[nodiscard]] std::size_t size() const { return x.size(); }
  /// The values of an input of a program: x, y, z or the group.
  [[nodiscard]] const std::vector<double>& column(const std::string& name) const {
    if (name == "x") {
      return x;
    }
    if (name == "y") {
      return y;
    }
    return name == "z" ? z : group;
  }
};

inline Points pointsIn(double lo, double hi, const std::vector<double>& planes, std::size_t count) {
  Points points;
  std::uint64_t state = 0x9e3779b97f4a7c15ULL;
  const auto next = [&state] {
    state ^= state << 13U;
    state ^= state >> 7U;
    state ^= state << 17U;
    return static_cast<double>(state >> 11U) * 0x1.0p-53;
  };
  for (std::size_t k = 0; k < count; ++k) {
    std::array<double, 3> c{};
    for (auto& value : c) {
      value = lo + (hi - lo) * next();
      // every fifth on a plane of a filter or a node, where a point belongs to the one before
      if (!planes.empty() && k % 5 == 0) {
        value = planes[static_cast<std::size_t>(next() * static_cast<double>(planes.size())) %
                       planes.size()];
      }
    }
    points.x.push_back(c[0]);
    points.y.push_back(c[1]);
    points.z.push_back(c[2]);
    points.group.push_back(static_cast<double>(1 + k % 3));
  }
  return points;
}

/// The values of `parameters` at `points`, [parameter][point], by `reader`.
inline std::vector<std::vector<double>> valuesOf(sc::DataReader& reader,
                                                 const Points& points,
                                                 const std::vector<std::string>& parameters) {
  std::vector<std::vector<double>> values(parameters.size(),
                                          std::vector<double>(points.size(), -1.0));
  sc::DataTable table(points.size());
  table.bindViewConst<double>("x", sc::Direction::In, points.x.data());
  table.bindViewConst<double>("y", sc::Direction::In, points.y.data());
  table.bindViewConst<double>("z", sc::Direction::In, points.z.data());
  table.bindViewConst<double>("group", sc::Direction::In, points.group.data());
  for (std::size_t p = 0; p < parameters.size(); ++p) {
    table.bindView<double>(parameters[p], sc::Direction::Out, values[p].data());
  }
  reader.prepare(table);
  reader.call(table);
  return values;
}

inline bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

/// Units in the last place between `a` and `b`.
inline double ulpsBetween(double a, double b) {
  if (sameBits(a, b)) {
    return 0.0;
  }
  const double ulp = std::max(std::fabs(std::nextafter(a, INFINITY) - a),
                              std::fabs(std::nextafter(b, INFINITY) - b));
  return std::fabs(a - b) / ulp;
}

/// That the walker gives easi's values of `parameters` at `points`: the same bits, or at most
/// `ulps` apart -- or as far as SEISSOL_EASI=check lets them be, where the compiler builds easi
/// with other roundings than the walker's.
inline void sameAsEasi(const std::string& path,
                       const std::vector<std::string>& parameters,
                       const Points& points,
                       double ulps = 0.0) {
  if (!IeeeByDefault) {
    ulps = 1e-10 / std::numeric_limits<double>::epsilon();
  }
  sc::EasiReader easi(path, {"x", "y", "z"});
  sc::EasiProgramReader walker(path, {"x", "y", "z"}, nullptr);
  const auto expected = valuesOf(easi, points, parameters);
  const auto actual = valuesOf(walker, points, parameters);
  for (std::size_t p = 0; p < parameters.size(); ++p) {
    CAPTURE(parameters[p]);
    double worst = 0.0;
    std::size_t at = 0;
    for (std::size_t k = 0; k < points.size(); ++k) {
      const double off = ulpsBetween(actual[p][k], expected[p][k]);
      if (!(off <= worst)) {
        worst = off;
        at = k;
      }
    }
    INFO("at (" << points.x[at] << ", " << points.y[at] << ", " << points.z[at] << ") in group "
                << points.group[at] << ": " << actual[p][at] << " for easi's " << expected[p][at]);
    CHECK(worst <= ulps);
  }
}

/// Whether easi reads Impala as the walker does: converted into Lua, with the functions of Lua's
/// math and lmathx, and with the meaning ImpalaJIT gave it -- `10 - 3 - 2` is 5. So does easi from
/// the fix of its conversion on; easi 1.5 to 1.7 grouped that chain to the right (9) and took
/// constants, variables and min and max otherwise, and easi 1.4 and earlier compiled Impala with
/// ImpalaJIT, which knows fewer functions.
inline bool easiReadsImpalaAsWalker() {
#ifdef SEISSOL_TEST_EASI_IMPALA_TO_LUA
  static const bool Reads = [] {
    const Files files;
    const std::string path = files.write("probe.yaml",
                                         "!FunctionMap\n"
                                         "map:\n"
                                         "  a: return 10 - 3 - 2;\n");
    sc::EasiReader easi(path, {"x", "y", "z"});
    Points point;
    point.x = {0.0};
    point.y = {0.0};
    point.z = {0.0};
    point.group = {1.0};
    return valuesOf(easi, point, {"a"})[0][0] == 5.0;
  }();
  return Reads;
#else
  return false;
#endif
}

/// That `actual` is `expected`: the same bits, or both NaN.
inline bool sameNumber(double actual, double expected) {
  return std::isnan(expected) ? std::isnan(actual) : sameBits(actual, expected);
}

/// What easi's ASAGI reads its settings from, in a process without SeisSol's modules.
inline void asagiModule() {
  static utils::Env env("SEISSOL_");
  static const bool Made = [] {
    asagi::AsagiModule::initInstance(env);
    return true;
  }();
  static_cast<void>(Made);
}

/// A NetCDF file of an ASAGI grid of the components rho and mu, as ASAGI has them: a compound of
/// their values per node, those `valueAt` gives for the nodes i along x and j along y of the file,
/// which lie at `xs` and `ys`.
inline void
    writeAsagi(const std::string& path,
               const std::vector<float>& xs,
               const std::vector<float>& ys,
               const std::function<std::array<double, 2>(std::size_t, std::size_t)>& valueAt) {
  struct Material {
    float rho;
    float mu;
  };
  int file = 0;
  REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
  int material = 0;
  REQUIRE(nc_def_compound(file, sizeof(Material), "material", &material) == NC_NOERR);
  REQUIRE(nc_insert_compound(file, material, "rho", offsetof(Material, rho), NC_FLOAT) == NC_NOERR);
  REQUIRE(nc_insert_compound(file, material, "mu", offsetof(Material, mu), NC_FLOAT) == NC_NOERR);
  int dims[2] = {};
  REQUIRE(nc_def_dim(file, "y", ys.size(), &dims[0]) == NC_NOERR);
  REQUIRE(nc_def_dim(file, "x", xs.size(), &dims[1]) == NC_NOERR);
  int y = 0;
  int x = 0;
  int data = 0;
  REQUIRE(nc_def_var(file, "y", NC_FLOAT, 1, &dims[0], &y) == NC_NOERR);
  REQUIRE(nc_def_var(file, "x", NC_FLOAT, 1, &dims[1], &x) == NC_NOERR);
  REQUIRE(nc_def_var(file, "data", material, 2, dims, &data) == NC_NOERR);
  REQUIRE(nc_enddef(file) == NC_NOERR);
  std::vector<Material> values;
  for (std::size_t j = 0; j < ys.size(); ++j) {
    for (std::size_t i = 0; i < xs.size(); ++i) {
      const auto [rho, mu] = valueAt(i, j);
      values.push_back(Material{.rho = static_cast<float>(rho), .mu = static_cast<float>(mu)});
    }
  }
  REQUIRE(nc_put_var_float(file, y, ys.data()) == NC_NOERR);
  REQUIRE(nc_put_var_float(file, x, xs.data()) == NC_NOERR);
  REQUIRE(nc_put_var(file, data, values.data()) == NC_NOERR);
  REQUIRE(nc_close(file) == NC_NOERR);
}

/// Values of rho and mu that no interpolation reproduces exactly.
inline std::array<double, 2> roughMaterial(std::size_t i, std::size_t j) {
  const auto a = static_cast<double>(i);
  const auto b = static_cast<double>(j);
  return {2600.0 + 37.3 * std::sin(0.7 * a + 1.3 * b), 3.1e10 + 1.7e9 * std::cos(0.4 * a * b)};
}

/// An easi file that samples the grid `grid` (writeAsagi()) with `interpolation`, and beyond it has
/// constants.
inline std::string asagiModel(const std::string& grid, const std::string& interpolation) {
  return "!AffineMap\n"
         "matrix:\n"
         "  x: [1.0, 0.0, 0.0]\n"
         "  y: [0.0, 1.0, 0.0]\n"
         "translation:\n"
         "  x: 0.0\n"
         "  y: 0.0\n"
         "components:\n"
         "  - !ASAGI\n"
         "    file: " +
         grid +
         "\n"
         "    parameters: [rho, mu]\n"
         "    var: data\n"
         "    interpolation: " +
         interpolation +
         "\n"
         "  - !ConstantMap\n"
         "    map:\n"
         "      rho: 1.0\n"
         "      mu: 2.0\n";
}

/// Evaluates `program` with the interpreter at `points`, and gives the points that fail a check,
/// by the check.
inline std::vector<std::pair<std::int32_t, std::size_t>> failuresOf(const expr::Program& program,
                                                                    const Points& points) {
  class Io final : public expr::TileIo<double> {
public:
    Io(const expr::Program& program, const Points& points) : program_(program), points_(points) {}
    void gather(std::size_t first, std::size_t count, double* dst) const override {
      for (std::size_t i = 0; i < program_.inputs().size(); ++i) {
        const auto& name = program_.inputs()[i].name;
        const auto& column = points_.column(name);
        for (std::size_t l = 0; l < count; ++l) {
          dst[i * count + l] = column[first + l];
        }
      }
    }
    void scatter(std::size_t /*first*/, std::size_t /*count*/, const double* /*src*/) override {}

private:
    const expr::Program& program_;
    const Points& points_;
  };
  class Reporter final : public expr::GridArrays {
public:
    [[nodiscard]] const reader::datafield::ArrayView& array(expr::GridId /*grid*/) const override {
      throw std::logic_error("no grid here");
    }
    void report(expr::GridId /*grid*/, expr::CheckKind /*kind*/) const override {}
    void failed(std::int32_t check,
                std::size_t point,
                const std::vector<double>& /*inputs*/) const override {
      failures.emplace_back(check, point);
    }
    mutable std::vector<std::pair<std::int32_t, std::size_t>> failures;
  };
  const expr::LoweredProgram lowered = expr::lower(program);
  Io io(program, points);
  const Reporter reporter;
  expr::InterpreterOptions options;
  options.tileSize = 1;
  expr::TileInterpreter<double> interpreter(program, lowered, &reporter, options);
  std::vector<double> persistent(
      std::max<std::size_t>(static_cast<std::size_t>(lowered.persistentSlotCount()), 1), 0.0);
  interpreter.run(io, points.size(), persistent.data());
  return reporter.failures;
}

/// Whether the easi of this build reads the file `path` (an easi of another version may not: one
/// without cubic interpolation, say); EasiReader stops the run where it does not.
inline bool easiReads(const std::string& path) {
  asagi::AsagiReader asagi;
  easi::YAMLParser parser(std::set<std::string>{"x", "y", "z"}, &asagi);
  try {
    const std::unique_ptr<easi::Component> root(parser.parse(path));
    return root != nullptr;
  } catch (const std::exception& /*error*/) {
    return false;
  }
}

/// The points among `points` that meet every check of `program` (the points easi evaluates), with
/// the grids of `store`.
inline std::vector<std::size_t> acceptedBy(const expr::Program& program,
                                           reader::datafield::GridStore& store,
                                           const Points& points) {
  class Io final : public expr::TileIo<double> {
public:
    Io(const expr::Program& program, const Points& points) : program_(program), points_(points) {}
    void gather(std::size_t first, std::size_t count, double* dst) const override {
      for (std::size_t i = 0; i < program_.inputs().size(); ++i) {
        const auto& name = program_.inputs()[i].name;
        const auto& column = points_.column(name);
        for (std::size_t l = 0; l < count; ++l) {
          dst[i * count + l] = column[first + l];
        }
      }
    }
    void scatter(std::size_t /*first*/, std::size_t /*count*/, const double* /*src*/) override {}

private:
    const expr::Program& program_;
    const Points& points_;
  };
  class Arrays final : public expr::GridArrays {
public:
    Arrays(reader::datafield::GridStore& store, std::vector<std::size_t> ids)
        : store_(store), ids_(std::move(ids)) {}
    [[nodiscard]] const reader::datafield::ArrayView& array(expr::GridId grid) const override {
      return *store_.get(ids_.at(static_cast<std::size_t>(grid))).arrayView();
    }
    void report(expr::GridId /*grid*/, expr::CheckKind /*kind*/) const override {}
    void failed(std::int32_t /*check*/,
                std::size_t point,
                const std::vector<double>& /*inputs*/) const override {
      failing.push_back(point);
    }
    mutable std::vector<std::size_t> failing;

private:
    reader::datafield::GridStore& store_;
    std::vector<std::size_t> ids_;
  };
  const expr::LoweredProgram lowered = expr::lower(program);
  Io io(program, points);
  const Arrays arrays(store, expr::internGrids(program, store));
  expr::InterpreterOptions options;
  options.tileSize = 1;
  expr::TileInterpreter<double> interpreter(program, lowered, &arrays, options);
  std::vector<double> persistent(
      std::max<std::size_t>(static_cast<std::size_t>(lowered.persistentSlotCount()), 1), 0.0);
  interpreter.run(io, points.size(), persistent.data());
  std::vector<std::size_t> accepted;
  for (std::size_t k = 0; k < points.size(); ++k) {
    if (std::ranges::find(arrays.failing, k) == arrays.failing.end()) {
      accepted.push_back(k);
    }
  }
  return accepted;
}

} // namespace easiwalkertest

using namespace easiwalkertest;

TEST_CASE("easi walker: the files of SEISSOL_EASI_EXAMPLES agree with easi where it translates "
          "them" *
          doctest::test_suite("reader")) {
  // opt-in: a directory of easi files, such as SeisSol/Examples and easi's examples, whose data
  // files lie next to them. A file is translated, and compared with easi at points of every scale
  // that easi evaluates (those that meet every check of the program); a file the walker does not
  // translate is counted.
  const char* directory = std::getenv("SEISSOL_EASI_EXAMPLES");
  if (directory == nullptr) {
    return;
  }
  asagiModule();
  std::vector<std::string> paths;
  for (const auto& entry : std::filesystem::recursive_directory_iterator(directory)) {
    if (entry.path().extension() == ".yaml") {
      paths.push_back(entry.path().string());
    }
  }
  std::ranges::sort(paths);
  std::size_t translated = 0;
  std::map<std::string, std::size_t> refused;
  for (const auto& path : paths) {
    CAPTURE(path);
    std::vector<std::string> parameters;
    expr::Program program;
    try {
      parameters = sc::easiParameters(path, {"x", "y", "z"});
      sc::EasiQuery query;
      query.dimensions = {"x", "y", "z"};
      query.parameters = parameters;
      program = sc::easiProgram(path, query);
    } catch (const std::exception& error) {
      const std::string what = error.what();
      const auto tag = what.find(" translate ");
      ++refused[tag == std::string::npos
                    ? what.substr(what.find(": ") + 2, 60)
                    : what.substr(tag + 11, what.find(' ', tag + 11) - tag - 11)];
      continue;
    }
    if (parameters.empty()) {
      continue;
    }
    ++translated;
    // points of every scale, the groups 1 to 3, where easi evaluates them
    Points all;
    for (const auto& [lo, hi] : std::vector<std::pair<double, double>>{{-1.0, 1.0},
                                                                       {0.0, 4.0},
                                                                       {-4.0, 0.0},
                                                                       {-2.0, 4.0},
                                                                       {-20.0, 20.0},
                                                                       {-200.0, 200.0},
                                                                       {-2.0e4, 2.0e4},
                                                                       {-2.0e5, 2.0e5}}) {
      const auto some = pointsIn(lo, hi, {}, 300);
      all.x.insert(all.x.end(), some.x.begin(), some.x.end());
      all.y.insert(all.y.end(), some.y.begin(), some.y.end());
      all.z.insert(all.z.end(), some.z.begin(), some.z.end());
      all.group.insert(all.group.end(), some.group.begin(), some.group.end());
    }
    reader::datafield::GridStore store;
    // the parameters easi evaluates somewhere: of those easi says the file supplies, a !Switch
    // gives those its branches name only, where a branch supplies more (an !IdentityMap: all it
    // is given), and fails for the others everywhere
    std::vector<std::string> evaluated;
    for (const auto& parameter : parameters) {
      sc::EasiQuery query;
      query.dimensions = {"x", "y", "z"};
      query.parameters = {parameter};
      if (!acceptedBy(sc::easiProgram(path, query), store, all).empty()) {
        evaluated.push_back(parameter);
      }
    }
    if (evaluated.empty()) {
      MESSAGE(path << ": easi evaluates no parameter at these points");
      continue;
    }
    if (evaluated.size() != parameters.size()) {
      parameters = evaluated;
      sc::EasiQuery query;
      query.dimensions = {"x", "y", "z"};
      query.parameters = parameters;
      program = sc::easiProgram(path, query);
    }
    Points points;
    for (const auto k : acceptedBy(program, store, all)) {
      points.x.push_back(all.x[k]);
      points.y.push_back(all.y[k]);
      points.z.push_back(all.z[k]);
      points.group.push_back(all.group[k]);
    }
    MESSAGE(path << ": " << points.size() << " of " << all.size() << " points evaluated, of "
                 << parameters.size() << " parameters");
    if (!easiReads(path)) {
      MESSAGE(path << ": the easi of this build does not read it; not compared");
      continue;
    }
    if (points.size() > 0) {
      sameAsEasi(path, parameters, points, GridUlps);
    }
  }
  std::string summary;
  for (const auto& [why, count] : refused) {
    summary += "\n  " + std::to_string(count) + "x " + why;
  }
  MESSAGE(translated << " of " << paths.size() << " files translated; the others:" << summary);
}

TEST_CASE("easi walker: a table without points evaluates nothing, also the first" *
          doctest::test_suite("reader")) {
  // the parameters of a fault are evaluated layer by layer, and a layer may have no faces of the
  // fault: the first table the reader sees may be empty
  const Files files;
  const std::string path = files.write("fault.yaml",
                                       "!ConstantMap\n"
                                       "map:\n"
                                       "  mu_s: 0.677\n"
                                       "  d_c: 0.4\n");
  sc::EasiProgramReader walker(path, {"x", "y", "z"}, nullptr);
  std::vector<double> none;
  sc::DataTable empty(0);
  empty.bindViewConst<double>("x", sc::Direction::In, none.data());
  empty.bindViewConst<double>("y", sc::Direction::In, none.data());
  empty.bindViewConst<double>("z", sc::Direction::In, none.data());
  empty.bindView<double>("mu_s", sc::Direction::Out, none.data());
  CHECK_NOTHROW(walker.prepare(empty));
  CHECK_NOTHROW(walker.call(empty));
  const auto values = valuesOf(walker, pointsIn(-1.0, 1.0, {}, 4), {"mu_s", "d_c"});
  for (std::size_t k = 0; k < 4; ++k) {
    CHECK(values[0][k] == 0.677);
    CHECK(values[1][k] == 0.4);
  }
}

TEST_CASE("easi walker: maps, filters and switches give easi's bits" *
          doctest::test_suite("reader")) {
  const Files files;
  // an affine map and a polynomial on it; a switch; the first filter of a list that accepts a
  // point, with the boundaries of the boxes among the points; a group filter; a sphere; and the
  // map that takes the rest
  const std::string path = files.write("model.yaml",
                                       "!Switch\n"
                                       "[rho, mu]: !AffineMap\n"
                                       "  matrix:\n"
                                       "    xi: [0.3, -1.25, 0.0]\n"
                                       "    zeta: [0.0, 0.1, 1.0]\n"
                                       "  translation:\n"
                                       "    xi: 0.7\n"
                                       "    zeta: -1.5\n"
                                       "  components:\n"
                                       "    - !AxisAlignedCuboidalDomainFilter\n"
                                       "      limits:\n"
                                       "        xi: [-.inf, 0.0]\n"
                                       "        zeta: [-1.0, 1.0]\n"
                                       "      components: !AffineMap\n"
                                       "        matrix:\n"
                                       "          s: [1.0, 0.5]\n"
                                       "        translation:\n"
                                       "          s: 0.25\n"
                                       "        components: !PolynomialMap\n"
                                       "          map:\n"
                                       "            rho: [1.5, -0.25, 2.0, 2600.0]\n"
                                       "            mu: [0.0, 0.0, 3.0e9, 3.0e10]\n"
                                       "    - !SphericalDomainFilter\n"
                                       "      radius: 1.5\n"
                                       "      centre:\n"
                                       "        xi: 1.0\n"
                                       "        zeta: 0.5\n"
                                       "      components: !ConstantMap\n"
                                       "        map:\n"
                                       "          rho: 2500.0\n"
                                       "          mu: 2.0e10\n"
                                       "    - !ConstantMap\n"
                                       "      map:\n"
                                       "        rho: 2400.0\n"
                                       "        mu: 1.0e10\n"
                                       "[lambda]:\n"
                                       "  !Any\n"
                                       "  components:\n"
                                       "    - !GroupFilter\n"
                                       "      groups: [1, 3]\n"
                                       "      components: !ConstantMap\n"
                                       "        map:\n"
                                       "          lambda: 4.0e10\n"
                                       "    - !GroupFilter\n"
                                       "      groups: 2\n"
                                       "      components: !AffineMap\n"
                                       "        matrix:\n"
                                       "          lambda: [1.0e9, 2.0e9, 3.0e9]\n"
                                       "        translation:\n"
                                       "          lambda: 5.0e10\n");
  const auto points = pointsIn(-3.0, 3.0, {0.0, 1.0, -1.0, 0.5}, 2000);
  sameAsEasi(path, {"rho", "mu", "lambda"}, points);
  sameAsEasi(path, {"lambda"}, points);
  CHECK(sc::easiParameters(path, {"x", "y", "z"}) ==
        std::vector<std::string>{"lambda", "mu", "rho"});
}

TEST_CASE("easi walker: a layered model steps and interpolates as easi" *
          doctest::test_suite("reader")) {
  const Files files;
  for (const std::string interpolation : {"lower", "upper", "linear"}) {
    CAPTURE(interpolation);
    const std::string path = files.write("layers-" + interpolation + ".yaml",
                                         "!LayeredModel\n"
                                         "map: !AffineMap\n"
                                         "  matrix:\n"
                                         "    depth: [0.0, 0.0, -1.0]\n"
                                         "  translation:\n"
                                         "    depth: 0.0\n"
                                         "interpolation: " +
                                             interpolation +
                                             "\n"
                                             "parameters: [rho, mu, lambda]\n"
                                             "nodes:\n"
                                             "  -1.0: [2500.0, 1.0e10, 1.5e10]\n"
                                             "  0.5: [2600.0, 2.0e10, 2.5e10]\n"
                                             "  1.75: [2700.0, 3.0e10, 3.5e10]\n"
                                             "  2.0: [3000.0, 3.3e10, 3.6e10]\n");
    const auto points = pointsIn(-3.0, 3.0, {1.0, -0.5, -1.75, -2.0, 0.0, -0.0}, 2000);
    sameAsEasi(path, {"rho", "mu", "lambda"}, points);
  }
}

TEST_CASE("easi walker: an evaluated model and an included file" * doctest::test_suite("reader")) {
  const Files files;
  files.write("inner.yaml",
              "!ConstantMap\n"
              "map:\n"
              "  mu: 3.2e10\n");
  const std::string path = files.write("outer.yaml",
                                       "!Switch\n"
                                       "[rho]: !EvalModel\n"
                                       "  parameters: [elevation, z]\n"
                                       "  model: !Switch\n"
                                       "    [elevation]: !ConstantMap\n"
                                       "      map:\n"
                                       "        elevation: 100.0\n"
                                       "    [z]: !AffineMap\n"
                                       "      matrix:\n"
                                       "        z: [0.0, 0.0, 1.0]\n"
                                       "      translation:\n"
                                       "        z: 0.0\n"
                                       "  components: !AffineMap\n"
                                       "    matrix:\n"
                                       "      d: [-1.0, 1.0]\n"
                                       "    translation:\n"
                                       "      d: 0.0\n"
                                       "    components: !PolynomialMap\n"
                                       "      map:\n"
                                       "        rho: [-0.5, 2700.0]\n"
                                       "[mu]: !Include inner.yaml\n");
  sameAsEasi(path, {"rho", "mu"}, pointsIn(-200.0, 200.0, {}, 500));
}

TEST_CASE("easi walker: a grid of ASAGI samples as easi's" * doctest::test_suite("reader")) {
  asagiModule();
  const Files files;
  // x not exact in binary: the spacing is the mean between the ends, as ASAGI derives it
  std::vector<float> xs(9);
  for (std::size_t i = 0; i < xs.size(); ++i) {
    xs[i] = 0.1F * static_cast<float>(i);
  }
  const std::vector<float> ys = {0.0F, 1.0F, 2.0F, 3.0F};
  // the coordinates in the file increase, or those of one axis or of both decrease
  for (int down = 0; down < 4; ++down) {
    CAPTURE(down);
    auto xsInFile = xs;
    auto ysInFile = ys;
    if ((down & 1) != 0) {
      std::ranges::reverse(xsInFile);
    }
    if ((down & 2) != 0) {
      std::ranges::reverse(ysInFile);
    }
    // a file of its own: ASAGI may still hold the one before
    const std::string grid = "grid" + std::to_string(down) + ".nc";
    writeAsagi(files.path(grid), xsInFile, ysInFile, roughMaterial);
    for (const std::string interpolation : {"nearest", "linear", "cubic"}) {
      if (interpolation == "cubic" && !EasiKernel) {
        continue;
      }
      CAPTURE(interpolation);
      const std::string path = files.write("asagi.yaml", asagiModel(grid, interpolation));
      // within the grid, beyond it (where the next component takes the point), and on its nodes
      // and its bounds
      sameAsEasi(
          path,
          {"rho", "mu"},
          pointsIn(-0.5, 3.5, {0.0, 0.1, 0.3, 0.8, 1.0, 3.0, static_cast<double>(0.8F)}, 2000),
          interpolation == "nearest" ? 0.0 : GridUlps);
    }
  }
}

TEST_CASE("easi walker: a grid of ASAGI in the classic format of NetCDF" *
          doctest::test_suite("reader")) {
  asagiModule();
  const Files files;
  const std::vector<float> xs = {0.0F, 0.1F, 0.2F, 0.3F, 0.4F};
  const std::vector<float> ys = {3.0F, 2.0F, 1.0F, 0.0F};
  // its versions 1, 2 and 5, the last of which netCDF may lack
  for (const int format : {0, NC_64BIT_OFFSET, NC_64BIT_DATA}) {
    CAPTURE(format);
    const std::string grid = "classic" + std::to_string(format) + ".nc";
    int file = 0;
    if (nc_create(files.path(grid).c_str(), format | NC_CLOBBER, &file) != NC_NOERR) {
      MESSAGE("this netCDF does not write the format ", format);
      continue;
    }
    std::array<int, 2> dims{};
    int y = 0;
    int x = 0;
    int data = 0;
    REQUIRE(nc_def_dim(file, "y", ys.size(), dims.data()) == NC_NOERR);
    REQUIRE(nc_def_dim(file, "x", xs.size(), &dims[1]) == NC_NOERR);
    REQUIRE(nc_def_var(file, "y", NC_FLOAT, 1, dims.data(), &y) == NC_NOERR);
    REQUIRE(nc_def_var(file, "x", NC_FLOAT, 1, &dims[1], &x) == NC_NOERR);
    REQUIRE(nc_def_var(file, "data", NC_FLOAT, 2, dims.data(), &data) == NC_NOERR);
    REQUIRE(nc_enddef(file) == NC_NOERR);
    std::vector<float> values;
    for (std::size_t j = 0; j < ys.size(); ++j) {
      for (std::size_t i = 0; i < xs.size(); ++i) {
        values.push_back(static_cast<float>(roughMaterial(i, j)[0]));
      }
    }
    REQUIRE(nc_put_var_float(file, y, ys.data()) == NC_NOERR);
    REQUIRE(nc_put_var_float(file, x, xs.data()) == NC_NOERR);
    REQUIRE(nc_put_var_float(file, data, values.data()) == NC_NOERR);
    REQUIRE(nc_close(file) == NC_NOERR);
    for (const std::string interpolation : {"nearest", "linear", "cubic"}) {
      if (interpolation == "cubic" && !EasiKernel) {
        continue;
      }
      CAPTURE(interpolation);
      // one parameter: the format has no compounds
      std::string model = asagiModel(grid, interpolation);
      model.replace(model.find("[rho, mu]"), 9, "[rho]");
      sameAsEasi(files.write("classic.yaml", model),
                 {"rho"},
                 pointsIn(-0.5, 3.5, {0.0, 0.1, 0.3, 1.0, 3.0}, 1000),
                 interpolation == "nearest" ? 0.0 : GridUlps);
    }
  }
}

TEST_CASE("easi walker: a grid of ASAGI whose nodes lie at different distances" *
          doctest::test_suite("reader")) {
  asagiModule();
  const Files files;
  // rho is linear in x and y, which linear interpolation gives back only between the nodes of the
  // file, x of which are at equal distances and y are not
  const std::vector<float> xs = {0.0F, 0.5F, 1.0F, 1.5F, 2.0F, 2.5F};
  const std::vector<float> ys = {3.0F, 2.75F, 2.0F, 0.5F, -1.0F};
  writeAsagi(files.path("grid.nc"), xs, ys, [&](std::size_t i, std::size_t j) {
    return std::array<double, 2>{2600.0 + 8.0 * static_cast<double>(xs[i]) -
                                     16.0 * static_cast<double>(ys[j]),
                                 roughMaterial(i, j)[1]};
  });
  const auto points = pointsIn(-1.0, 3.0, {0.0, 0.5, 2.375, 2.75}, 1000);
  for (const std::string interpolation : {"nearest", "linear", "cubic"}) {
    if (interpolation == "cubic" && !EasiKernel) {
      continue;
    }
    CAPTURE(interpolation);
    const std::string path = files.write("asagi.yaml", asagiModel("grid.nc", interpolation));
    sc::EasiQuery query;
    query.dimensions = {"x", "y", "z"};
    query.parameters = {"rho", "mu"};
    const auto program = sc::easiProgram(path, query);
    REQUIRE(program.grids().size() == 1);
    CHECK(program.grids()[0].axisOf(0) == reader::datafield::AxisKind::Uniform);
    CHECK(program.grids()[0].axisOf(1) == reader::datafield::AxisKind::Knots);
    if (interpolation == "linear") {
      sc::EasiProgramReader walker(path, {"x", "y", "z"}, nullptr);
      const auto rho = valuesOf(walker, points, {"rho"})[0];
      for (std::size_t k = 0; k < points.size(); ++k) {
        const double x = points.x[k];
        const double y = points.y[k];
        const bool inside = x >= 0.0 && x <= 2.5 && y >= -1.0 && y <= 3.0;
        CAPTURE(x);
        CAPTURE(y);
        CHECK(rho[k] == doctest::Approx(inside ? 2600.0 + 8.0 * x - 16.0 * y : 1.0).epsilon(1e-14));
      }
    }
#ifdef ASAGI_HAS_COORDINATES
    // an ASAGI before puts the nodes at equal distances
    sameAsEasi(path, {"rho", "mu"}, points);
#endif
  }

  // the coordinates of no axis: easi says what is wrong with them
  writeAsagi(files.path("scattered.nc"), xs, {3.0F, 1.0F, 2.0F, 0.5F, -1.0F}, roughMaterial);
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"rho", "mu"};
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(
                      files.write("asagi.yaml", asagiModel("scattered.nc", "linear")), query)),
                  sc::EasiModelError);
}

TEST_CASE("easi walker: Impala as easi reads it, its chains included" *
          doctest::test_suite("reader")) {
  if (!easiReadsImpalaAsWalker()) {
    MESSAGE("easi reads Impala otherwise than the walker (ImpalaJIT, or easi 1.5 to 1.7 without "
            "the fix of its conversion); not compared");
    return;
  }
  const Files files;
  // chains, which group to the left; branches and early returns; variables; the functions of
  // Lua's math with lmathx; constants, which are floats, whose zero has a sign; NaN in comparisons
  const std::string path =
      files.write("impala.yaml",
                  "!FunctionMap\n"
                  "map:\n"
                  "  a: return x - y + z - 1.5 * x / y * 2;\n"
                  "  b: |\n"
                  "    if (x > 0 && y <= 1 || z == 2) {\n"
                  "      r = sqrt(x * x + 1) - log(y * y + 2, 10);\n"
                  "      if (z != 0) { return r * pow(2.0, x); }\n"
                  "      r = r + exp(0.5 * z);\n"
                  "    } else {\n"
                  "      r = atan(x, y) + min(x, y) - max(y, z, x) + fmin(x, z);\n"
                  "    }\n"
                  "    return r - floor(z) + ceil(0 - 0.5) + abs(0 - 3) * 0;\n"
                  "  c: return 0 * (0 - 1) + deg(x) + rad(y) + trunc(z) + log(x * x + 1, 2) + "
                  "log(y * y + 1, 3);\n"
                  "  d: |\n"
                  "    if (x < y) { return 1; } else { if (x == y) { return 2; } }\n"
                  "    return 3 + tanh(z) + erf(y) + asinh(x) + cosh(0.1 * z) + round(x);\n");
  auto points = pointsIn(-3.0, 3.0, {0.0, 1.0, 2.0, -1.0}, 2000);
  // and NaN, which no comparison holds
  points.x.push_back(std::numeric_limits<double>::quiet_NaN());
  points.y.push_back(1.0);
  points.z.push_back(2.0);
  points.group.push_back(1.0);
  sameAsEasi(path, {"a", "b", "c", "d"}, points);

  // `a - k` at -0.0 and 0.0: a float k, where Lua would compute `a + -k` of a small integer k
  const std::string zero = files.write("zero.yaml",
                                       "!FunctionMap\n"
                                       "map:\n"
                                       "  a: return x - 0;\n"
                                       "  b: return y - 0.0;\n"
                                       "  c: return z - -3;\n"
                                       "  d: return x - 1 - 1;\n");
  Points zeros;
  zeros.x = {-0.0, 0.0, 1.0};
  zeros.y = {-0.0, 0.0, -1.0};
  zeros.z = {-0.0, -3.0, 2.0};
  zeros.group = {1.0, 1.0, 1.0};
  sameAsEasi(zero, {"a", "b", "c", "d"}, zeros);
}

TEST_CASE("easi walker: Impala means what it meant with ImpalaJIT" *
          doctest::test_suite("reader")) {
  // whatever easi there is: + - and * / grouped to the left; an input a function assigns to its
  // own copy, which the other functions do not see; names that begin with a keyword; a bracket
  // in a condition around an expression; an expression for a statement; a unary +; constants,
  // which are floats; fmin, fmax and fabs for min, max and abs, so that NaN loses
  const Files files;
  const std::string path = files.write("impalajit.yaml",
                                       "!FunctionMap\n"
                                       "map:\n"
                                       "  a: return x - y + z - x / y * z;\n"
                                       "  b: |\n"
                                       "    x = x + 1;\n"
                                       "    return x * 2;\n"
                                       "  c: return x;\n"
                                       "  d: |\n"
                                       "    ifactor = 2; elsewhere = 3; returned = 5;\n"
                                       "    return ifactor * elsewhere * returned;\n"
                                       "  e: |\n"
                                       "    if ((x + 1) * 2 < y && (z > 0 || (y < 0))) {\n"
                                       "      return 1;\n"
                                       "    }\n"
                                       "    return 0;\n"
                                       "  f: |\n"
                                       "    x + 1;\n"
                                       "    return +y;\n"
                                       "  g: return 0 * (0 - 1);\n"
                                       "  h: return min(x, y) + max(y, z) + abs(z);\n");
  auto points = pointsIn(-3.0, 3.0, {0.0, 1.0, -1.0}, 500);
  points.x.push_back(std::numeric_limits<double>::quiet_NaN());
  points.y.push_back(1.0);
  points.z.push_back(2.0);
  points.group.push_back(1.0);
  const std::vector<std::string> parameters{"a", "b", "c", "d", "e", "f", "g", "h"};
  sc::EasiProgramReader walker(path, {"x", "y", "z"}, nullptr);
  const auto values = valuesOf(walker, points, parameters);
  for (std::size_t k = 0; k < points.size(); ++k) {
    const double x = points.x[k];
    const double y = points.y[k];
    const double z = points.z[k];
    const std::vector<double> expected{((x - y) + z) - ((x / y) * z),
                                       (x + 1.0) * 2.0,
                                       x,
                                       30.0,
                                       (x + 1.0) * 2.0 < y && (z > 0.0 || y < 0.0) ? 1.0 : 0.0,
                                       y,
                                       -0.0,
                                       (std::fmin(x, y) + std::fmax(y, z)) + std::fabs(z)};
    for (std::size_t p = 0; p < parameters.size(); ++p) {
      CAPTURE(parameters[p]);
      CAPTURE(x);
      CAPTURE(y);
      CAPTURE(z);
      CHECK(sameNumber(values[p][k], expected[p]));
    }
  }

  // a variable read where no assignment gave it a value: nil, which is not a number, so easi
  // stops there, and a check fails there
  const std::string earlier = files.write("earlier.yaml",
                                          "!FunctionMap\n"
                                          "map:\n"
                                          "  a: |\n"
                                          "    if (x > 0) { v = 1; }\n"
                                          "    return v;\n");
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"a"};
  const auto program = sc::easiProgram(earlier, query);
  REQUIRE(program.checks().size() == 1);
  Points some;
  some.x = {1.0, 0.0, -1.0, std::numeric_limits<double>::quiet_NaN()};
  some.y = {0.0, 0.0, 0.0, 0.0};
  some.z = {0.0, 0.0, 0.0, 0.0};
  some.group = {1.0, 1.0, 1.0, 1.0};
  std::vector<std::size_t> failing;
  for (const auto& [check, point] : failuresOf(program, some)) {
    failing.push_back(point);
  }
  std::ranges::sort(failing);
  failing.erase(std::ranges::unique(failing).begin(), failing.end());
  CHECK(failing == std::vector<std::size_t>{1, 2, 3});

  // names that are no names of Lua: an input no Impala reads, a parameter
  const std::string names = files.write("names.yaml",
                                        "!AffineMap\n"
                                        "matrix:\n"
                                        "  xi: [1.0, 0.0, 0.0]\n"
                                        "  \"x-1\": [0.0, 1.0, 0.0]\n"
                                        "translation:\n"
                                        "  xi: 0.0\n"
                                        "  \"x-1\": -1.0\n"
                                        "components: !FunctionMap\n"
                                        "  map:\n"
                                        "    \"a\\\"-b\": return xi * 2;\n");
  sc::EasiProgramReader named(names, {"x", "y", "z"}, nullptr);
  const auto doubled = valuesOf(named, some, {"a\"-b"});
  for (std::size_t k = 0; k < some.size(); ++k) {
    CHECK(sameNumber(doubled[0][k], some.x[k] * 2.0));
  }

  // a variable on the right of its first assignment is not known yet
  const std::string unknown = files.write("unknown.yaml",
                                          "!FunctionMap\n"
                                          "map:\n"
                                          "  a: |\n"
                                          "    v = v + 1;\n"
                                          "    return v;\n");
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(unknown, query)), sc::EasiModelError);
}

#ifdef SEISSOL_TEST_EASI_IMPALA_TO_LUA
TEST_CASE("easi walker: Impala fails where easi's conversion fails, and computes what it computes" *
          doctest::test_suite("reader")) {
  if (!easiReadsImpalaAsWalker()) {
    MESSAGE("easi reads Impala otherwise than the walker (easi 1.5 to 1.7 without the fix of its "
            "conversion); not compared");
    return;
  }
  // easi's conversion and the walker's, of the same entries: both fail, or neither, and then the
  // !FunctionMap of the entries gives easi's values
  const std::vector<std::map<std::string, std::string>> maps = {
      {{"a", "return x - y + z - 1.5 * x / y * 2;"},
       {"b",
        "if (x > 0 && y <= 1 || z == 2) {\n  r = sqrt(x * x + 1) - log(y * y + 2, 10);\n"
        "  if (z != 0) { return r * pow(2.0, x); }\n} else {\n  r = atan(x, y);\n}\n"
        "return r - floor(z) + ceil(0 - 0.5) + abs(0 - 3) * 0;"},
       {"c", "return 0 * (0 - 1) + deg(x) + rad(y) + trunc(z) + log(x * x + 1, 2);"},
       {"d", "if (x < y) { return 1; } else { if (x == y) { return 2; } }\nreturn 3 + tanh(z);"}},
      {{"rho", "return 2600.;"}, {"mu", "return 007 + x;"}, {"lambda", "return -x - -y;"}},
      {{"s", "v = 1; v = v + x; if ((x > 0) || (y < 0 && z >= 1)) { v = v / 2; } return v;"}},
      // an input a function assigns to, which the other does not see; names that begin with a
      // keyword; a bracket in a condition around an expression; chains; min, max, abs, floor
      // and ceil
      {{"a", "x = x + 1; return x * y;"}, {"b", "return x;"}},
      {{"a",
        "ifactor = 2; elsewhere = 3; returned = 5; return ifactor * elsewhere * returned + x;"}},
      {{"a", "if ((x + 1) * 2 < y && (z > 0 || (y < 0))) { return 1; } return 0;"}},
      {{"a", "return 10 - 3 - 2 + x - y + z / 2 / 4 * 3;"}},
      {{"a", "return min(x, y) + max(y, z) + abs(z) + floor(x) + ceil(y);"}},
      // a variable read before any assignment, or on the right of its first one, a unary +, an
      // expression for a statement, `else if`, a comparison without an operator, an exponent, a
      // character easi does not read, a brace that ends the code early
      {{"a", "return q;"}},
      {{"a", "v = v + 1; return v;"}},
      {{"a", "return +x;"}},
      {{"a", "x + 1; return x;"}},
      {{"a", "if (x > 0) { return 1; } else if (x < 0) { return 2; } return 3;"}},
      {{"a", "if (x) { return 1; } return 2;"}},
      {{"a", "return 1e3 * x;"}},
      {{"a", "return x % 2;"}},
      {{"a", "return x; } return y;"}},
      {}};
  const std::vector<std::string> in{"x", "y", "z"};
  const Files files;
  const auto points = pointsIn(-3.0, 3.0, {0.0, 1.0, 2.0, -1.0}, 500);
  for (std::size_t m = 0; m < maps.size(); ++m) {
    const auto& precode = maps[m];
    const std::unordered_map<std::string, std::string> code(precode.begin(), precode.end());
    std::vector<sc::ImpalaEntry> entries;
    entries.reserve(code.size());
    for (const auto& [name, text] : code) {
      entries.push_back(sc::ImpalaEntry{.name = name, .code = text, .line = 1, .literal = true});
    }
    bool theyFail = false;
    try {
      static_cast<void>(easi::convertImpalaToLua(code, in));
    } catch (const std::exception&) {
      theyFail = true;
    }
    bool weFail = false;
    try {
      static_cast<void>(sc::impalaToLua(entries, {in.begin(), in.end()}));
    } catch (const sc::ImpalaError&) {
      weFail = true;
    }
    CAPTURE(m);
    CHECK(theyFail == weFail);
    if (theyFail || weFail || precode.empty()) {
      continue;
    }
    std::string text = "!FunctionMap\nmap:\n";
    std::vector<std::string> names;
    for (const auto& [name, body] : precode) {
      text += "  " + name + ": |\n";
      std::istringstream lines(body);
      for (std::string line; std::getline(lines, line);) {
        text += "    " + line + "\n";
      }
      names.push_back(name);
    }
    sameAsEasi(files.write("map" + std::to_string(m) + ".yaml", text), names, points);
  }
}
#endif

TEST_CASE("easi walker: a message about Impala names the line of the file" *
          doctest::test_suite("reader")) {
  const Files files;
  const std::string path = files.write("lines.yaml",
                                       "!FunctionMap\n"
                                       "map:\n"
                                       "  a: return x;\n"
                                       "  b: |\n"
                                       "    r = x;\n"
                                       "    return r + q;\n");
  const std::string calls = files.write("calls.yaml",
                                        "!FunctionMap\n"
                                        "map:\n"
                                        "  a: |\n"
                                        "    r = x;\n"
                                        "\n"
                                        "    return nofunction(r);\n");
  const std::string earlier = files.write("earlier.yaml",
                                          "!FunctionMap\n"
                                          "map:\n"
                                          "  a: return x;\n"
                                          "  b: |\n"
                                          "    if (x > 0) { v = 1; }\n"
                                          "    return v;\n");
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"a", "b"};
  const auto messageOf = [&](const std::string& file) {
    try {
      static_cast<void>(sc::easiProgram(file, query));
    } catch (const std::exception& error) {
      return std::string(error.what());
    }
    return std::string();
  };
  // a variable easi's conversion does not know; a function Lua's math does not have, which fails
  // at every point; a variable without a value at some points, where the check of the value of
  // its parameter fails, as easi stops there: at the line the code of the map begins on
  CHECK(messageOf(path).find("lines.yaml@6: Unknown variable: q") != std::string::npos);
  CHECK(messageOf(calls).find("calls.yaml@6: ") != std::string::npos);
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(calls, query)), sc::EasiModelError);
  const auto program = sc::easiProgram(earlier, query);
  REQUIRE(program.checks().size() == 1);
  CHECK(program.checks().front().message.find(
            "earlier.yaml@3: Tried key b but it did not return a number.") != std::string::npos);
}

/// A SCEC file of 4 by 3 cells over 300 by 100, its nodes in reverse order: every value another.
inline std::string scecFile() {
  std::ostringstream text;
  text.precision(17);
  text << "200 3\n4 3 3.000000E+02 1.000000E+02\n2 1 1.5E+02 5.0E+01 1.0 1.0\n";
  for (int j = 3; j >= 0; --j) {
    for (int i = 4; i >= 0; --i) {
      text << i << " " << j << " " << 75.0 * i << " " << 100.0 / 3.0 * j;
      for (int c = 0; c < 10; ++c) {
        text << " " << (c + 1) * 1000.0 + 13.7 * i - 7.3 * j + 0.123 * i * j;
      }
      text << "\n";
    }
  }
  return text.str();
}

TEST_CASE("easi walker: a SCEC file samples as easi's" * doctest::test_suite("reader")) {
  const Files files;
  files.write("fault.txt", scecFile());
  const std::vector<std::string> parameters{
      "cohesion", "d_c", "forced_rupture_time", "mu_d", "mu_s", "s_dip", "s_normal", "s_strike"};
  for (const std::string interpolation : {"nearest", "linear", "cubic"}) {
    if (interpolation == "cubic" && !EasiKernel) {
      continue;
    }
    CAPTURE(interpolation);
    const std::string path = files.write("scec-" + interpolation + ".yaml",
                                         "!AffineMap\n"
                                         "matrix:\n"
                                         "  x: [1.0, 0.0, 0.0]\n"
                                         "  z: [0.0, 0.3, 0.0]\n"
                                         "translation:\n"
                                         "  x: 0.0\n"
                                         "  z: 0.0\n"
                                         "components: !SCECFile\n"
                                         "  file: fault.txt\n"
                                         "  interpolation: " +
                                             interpolation + "\n");
    // within the fault, beyond it, and on its nodes
    sameAsEasi(path,
               parameters,
               pointsIn(-50.0, 350.0, {0.0, 75.0, 150.0, 300.0, 100.0, 1000.0 / 9.0}, 2000),
               interpolation == "nearest" ? 0.0 : GridUlps);
  }
  // as easi's example of TPV16 has it: stresses and friction from the file, rotated into the
  // fault, by a switch of a constant, a function and the identity
  const std::string tpv16 =
      files.write("tpv16.yaml",
                  "!Switch\n"
                  "[s_xx, s_zz, s_xz, s_yy, s_xy, s_yz, cohesion, mu_s, mu_d, "
                  "d_c, forced_rupture_time]: !AffineMap\n"
                  "  matrix:\n"
                  "    x: [1.0, 0.0,  0.0]\n"
                  "    z: [0.0, 0.0, -1.0]\n"
                  "  translation:\n"
                  "    x: 0.0\n"
                  "    z: 0.0\n"
                  "  components: !SCECFile\n"
                  "    file: fault.txt\n"
                  "    components: !Switch\n"
                  "      [s_xx, s_zz, s_xz]: !ConstantMap\n"
                  "        map:\n"
                  "          s_xx: 0.0\n"
                  "          s_zz: 0.0\n"
                  "          s_xz: 0.0\n"
                  "      [s_yy, s_xy, s_yz, cohesion]: !FunctionMap\n"
                  "        map:\n"
                  "          s_yy: return -s_normal;\n"
                  "          cohesion: return -cohesion;\n"
                  "          s_xy: return s_strike;\n"
                  "          s_yz: return s_dip;\n"
                  "      [mu_s, mu_d, d_c, forced_rupture_time]: !IdentityMap {}\n");
  sameAsEasi(tpv16,
             {"s_xx",
              "s_zz",
              "s_xz",
              "s_yy",
              "s_xy",
              "s_yz",
              "cohesion",
              "mu_s",
              "mu_d",
              "d_c",
              "forced_rupture_time"},
             pointsIn(-150.0, 350.0, {0.0, 75.0, 300.0, -100.0}, 2000),
             GridUlps);

  // easi's errors: three dimensions, no file, an interpolation easi does not know
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = parameters;
  const auto fails = [&](const std::string& name, const std::string& text) {
    CAPTURE(name);
    CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(files.write(name, text), query)),
                    sc::EasiModelError);
  };
  fails("three.yaml", "!SCECFile\nfile: fault.txt\n");
  fails("missing.yaml",
        "!AffineMap\nmatrix:\n  x: [1.0, 0.0, 0.0]\n  z: [0.0, 0.0, 1.0]\ntranslation:\n  x: 0.0\n"
        "  z: 0.0\ncomponents: !SCECFile\n  file: nofault.txt\n");
  fails("next.yaml",
        "!AffineMap\nmatrix:\n  x: [1.0, 0.0, 0.0]\n  z: [0.0, 0.0, 1.0]\ntranslation:\n  x: 0.0\n"
        "  z: 0.0\ncomponents: !SCECFile\n  file: fault.txt\n  interpolation: next\n");

  // the file: its nodes by their indices, and every node once
  const auto data = reader::datafield::readScecFile(files.path("fault.txt"));
  CHECK(data.nodes == std::array<unsigned, 2>{5, 4});
  CHECK(data.spacing(0) == 75.0);
  CHECK(data.spacing(1) == 100.0 / 3.0);
  CHECK(data.values[(2 + 3 * 5) * 10 + 4] == 5 * 1000.0 + 13.7 * 2 - 7.3 * 3 + 0.123 * 2 * 3);
  const auto problem = [&](const std::string& text) {
    try {
      static_cast<void>(reader::datafield::readScecFile(files.write("bad.txt", text)));
    } catch (const std::runtime_error& error) {
      return std::string(error.what());
    }
    return std::string();
  };
  const std::string head = "1 2\n1 1 10.0 10.0\n0 0 0.0 0.0 0.0 0.0\n";
  const std::string values = " 0 0 1 2 3 4 5 6 7 8 9 10\n";
  CHECK(problem(concat({head, "0 0", values, "1 0", values, "0 1", values, "0 1", values}))
            .find("bad.txt:7: the node (0, 1) is given twice") != std::string::npos);
  CHECK(problem(concat({head, "0 0", values, "2 0", values}))
            .find("bad.txt:5: the index along strike") != std::string::npos);
  CHECK(
      problem(concat({head, "0 0", values, "1 0", values, "0 1", values})).find("the file ends") !=
      std::string::npos);
  CHECK(problem("1 2\n1 1 -10.0 10.0\n0 0 0.0 0.0 0.0 0.0\n")
            .find("Degenerate grid in dimension 0") != std::string::npos);
}

TEST_CASE("easi walker: the module stress of the library gives the bits of the special components" *
          doctest::test_suite("reader")) {
  // the inputs of every component, at points of every branch: strike or dip slip, the vertical
  // principal stress 1, 2 or 3
  std::mt19937_64 random(20261113);
  const auto uniform = [&](double low, double high) {
    return std::uniform_real_distribution<double>(low, high)(random);
  };
  constexpr std::size_t Count = 512;
  std::map<std::string, std::vector<double>> columns;
  for (std::size_t i = 0; i < Count; ++i) {
    columns["mu_d"].push_back(uniform(0.1, 0.4));
    columns["mu_s"].push_back(uniform(0.5, 0.8));
    columns["strike"].push_back(uniform(0.0, 360.0));
    columns["dip"].push_back(uniform(5.0, 90.0));
    columns["rake"].push_back(uniform(-180.0, 180.0));
    columns["s_zz"].push_back(uniform(-2.0e8, -1.0e6));
    columns["sig_zz"].push_back(uniform(-2.0e8, -1.0e6));
    columns["effectiveConfiningStress"].push_back(uniform(-2.0e8, -1.0e6));
    columns["cohesion"].push_back(uniform(0.0, 2.0e6));
    columns["R"].push_back(uniform(0.3, 1.0));
    columns["S"].push_back(uniform(0.1, 2.0));
    columns["s2ratio"].push_back(uniform(0.0, 1.0));
    columns["SH_max"].push_back(uniform(0.0, 180.0));
    columns["DipSlipFaulting"].push_back(static_cast<double>(i % 2));
    columns["S_v"].push_back(static_cast<double>(1 + i % 3));
  }
  // what the program `program` gives at the points, [output][point], its inputs by name
  const auto valuesOf = [&](const expr::Program& program) {
    std::vector<double> inputs;
    for (const auto& input : program.inputs()) {
      const auto& column = columns.at(input.name);
      inputs.insert(inputs.end(), column.begin(), column.end());
    }
    reader::datafield::GridStore store;
    return expr::interpretValues(program, store, inputs, Count);
  };
  const std::map<std::string, std::string> functions = {
      {"!STRESS_STR_DIP_SLIP_AM", "str_dip_slip_am"},
      {"!OptimalStress", "optimal"},
      {"!AndersonianStress", "andersonian"}};
  for (const auto& [tag, function] : functions) {
    CAPTURE(tag);
    // the walker's translation of the component
    const sc::EasiSpecial* special = sc::easiSpecialOf(tag);
    REQUIRE(special != nullptr);
    expr::Program walker;
    std::map<std::string, expr::NodeId> in;
    for (const auto& name : special->in) {
      in[name] = walker.arena().field(name);
      walker.addInput(name, sc::DataType::F64);
    }
    const auto out = sc::easiSpecialValues(walker.arena(), *special, in);
    for (const auto& name : special->out) {
      walker.addOutput(name, sc::DataType::F64, out.at(name));
    }
    // the library's
    std::string inputs;
    for (const auto& name : special->in) {
      inputs += (inputs.empty() ? "" : ", ") + name;
    }
    const auto library = expr::compileSderivModule(concat({"in p : {",
                                                           inputs,
                                                           "}\nimport stress\nout stress.",
                                                           function,
                                                           "(p) : stress.normalized\n"}));
    REQUIRE(library.outputs().size() == special->out.size());
    const auto expected = valuesOf(walker);
    const auto actual = valuesOf(library);
    for (std::size_t o = 0; o < special->out.size(); ++o) {
      CAPTURE(special->out[o]);
      CHECK(library.outputs()[o].name == special->out[o]);
      std::size_t differing = 0;
      for (std::size_t i = 0; i < Count; ++i) {
        const double a = expected[o * Count + i];
        const double b = actual[o * Count + i];
        differing += std::memcmp(&a, &b, sizeof(double)) == 0 ? 0 : 1;
      }
      CHECK(differing == 0);
    }
  }
}

TEST_CASE("easi walker: the special components give easi's bits" * doctest::test_suite("reader")) {
  const Files files;
  const std::vector<std::string> stress{"b_xx", "b_yy", "b_zz", "b_xy", "b_yz", "b_xz"};
  // the stress from strike and dip of Aochi and Madariaga, of strike slip, of dip slip, and of a
  // kind that depends on the point (below epsilon strike slip)
  for (const std::string faulting : {"0.0", "1.0", "y"}) {
    CAPTURE(faulting);
    const std::string path =
        files.write("am-" + std::to_string(faulting.size()) + faulting.substr(0, 1) + ".yaml",
                    "!FunctionMap\n"
                    "map:\n"
                    "  strike: return 300.0 + 10.0 * x;\n"
                    "  DipSlipFaulting: return " +
                        faulting +
                        ";\n"
                        "components: !STRESS_STR_DIP_SLIP_AM\n"
                        "  constants:\n"
                        "    mu_d:     0.25\n"
                        "    mu_s:     0.3\n"
                        "    dip:      8\n"
                        "    s_zz:     555562000\n"
                        "    cohesion: 0.4e6\n"
                        "    R:        0.7\n"
                        "    s2ratio:  0.5\n");
    sameAsEasi(path, stress, pointsIn(-3.0, 3.0, {0.0, 1.0e-17, -1.0e-17, 1.0}, 2000));
  }
  // the optimal stress of Ulrich et al., strike, dip and rake of the point
  const std::string optimal = files.write("optimal.yaml",
                                          "!AffineMap\n"
                                          "matrix:\n"
                                          "  strike: [10.0, 0.0, 0.0]\n"
                                          "  dip: [0.0, 5.0, 0.0]\n"
                                          "  rake: [0.0, 0.0, 20.0]\n"
                                          "translation:\n"
                                          "  strike: 30.0\n"
                                          "  dip: 60.0\n"
                                          "  rake: -90.0\n"
                                          "components: !OptimalStress\n"
                                          "  constants:\n"
                                          "    mu_d: 0.1\n"
                                          "    mu_s: 0.6\n"
                                          "    effectiveConfiningStress: -1.0e8\n"
                                          "    cohesion: 0.0\n"
                                          "    R: 0.7\n"
                                          "    s2ratio: 0.5\n");
  sameAsEasi(optimal, stress, pointsIn(-3.0, 3.0, {0.0}, 2000));
  // the Andersonian stress, with the vertical principal stress of the point: 1, 2 or 3
  const std::string andersonian = files.write("andersonian.yaml",
                                              "!FunctionMap\n"
                                              "map:\n"
                                              "  SH_max: return 10.0 * y + 30.0;\n"
                                              "  S_v: |\n"
                                              "    if (x < -1) { return 1; }\n"
                                              "    if (x < 1) { return 2; }\n"
                                              "    return 3;\n"
                                              "  sig_zz: return -100000000.0 + 1000000.0 * z;\n"
                                              "components: !AndersonianStress\n"
                                              "  constants:\n"
                                              "    mu_d: 0.2\n"
                                              "    mu_s: 0.6\n"
                                              "    cohesion: 1.0e6\n"
                                              "    S: 0.5\n"
                                              "    s2ratio: 0.3\n");
  sameAsEasi(andersonian, stress, pointsIn(-3.0, 3.0, {-1.0, 1.0}, 2000));
  // every input a constant: the stress is a number
  const std::string constant = files.write("constant.yaml",
                                           "!OptimalStress\n"
                                           "constants:\n"
                                           "  mu_d: 0.1\n"
                                           "  mu_s: 0.6\n"
                                           "  strike: 30.0\n"
                                           "  dip: 60.0\n"
                                           "  rake: -90.0\n"
                                           "  effectiveConfiningStress: -1.0e8\n"
                                           "  cohesion: 0.0\n"
                                           "  R: 0.7\n"
                                           "  s2ratio: 0.5\n");
  // easi requires the inputs of a component to be the dimensions: none of x, y and z
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = stress;
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(constant, query)), sc::EasiModelError);
  const std::string unknown = files.write("unknown.yaml",
                                          "!AffineMap\n"
                                          "matrix:\n"
                                          "  strike: [10.0, 0.0, 0.0]\n"
                                          "translation:\n"
                                          "  strike: 30.0\n"
                                          "components: !OptimalStress\n"
                                          "  constants:\n"
                                          "    friction: 0.1\n");
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(unknown, query)), sc::EasiModelError);
}

TEST_CASE("easi walker: a grid that cannot be read says why" * doctest::test_suite("reader")) {
  const Files files;
  writeAsagi(files.path("grid.nc"), {0.0F, 1.0F, 2.0F}, {0.0F, 1.0F}, roughMaterial);
  files.write("text.nc", "x y data\n0 0 1\n");

  const auto problem = [&](const std::string& grid, const std::string& variable) -> std::string {
    std::string model = asagiModel(grid, "linear");
    model.replace(model.find("var: data"), 9, "var: " + variable);
    sc::EasiQuery query;
    query.dimensions = {"x", "y", "z"};
    query.parameters = {"rho", "mu"};
    try {
      static_cast<void>(sc::easiProgram(files.write("model.yaml", model), query));
    } catch (const sc::EasiModelError& error) {
      return error.what();
    }
    return {};
  };
  CHECK(problem("grid.nc", "data").empty());
  const std::vector<std::array<std::string, 3>> cases = {
      {"nogrid.nc", "data", "there is no such file, or it cannot be read"},
      {"grid.nc", "density", "the file has no variable density"},
      {"text.nc",
       "data",
       "the file is neither HDF5, as NetCDF-4 is, nor in the classic format of NetCDF"}};
  for (const auto& [grid, variable, reason] : cases) {
    const std::string said = problem(grid, variable);
    CAPTURE(said);
    CHECK(said.find("there is no grid `" + variable + "` to read in ") != std::string::npos);
    CHECK(said.find(concat({grid, ": ", reason})) != std::string::npos);
  }
}

TEST_CASE("easi walker: a point no component accepts fails a check, as easi fails there" *
          doctest::test_suite("reader")) {
  const Files files;
  // x in [0, 1] or in group 2 -- the other points easi does not evaluate; a component the walker
  // does not reach fails nothing, whatever it lacks
  const std::string path = files.write("partial.yaml",
                                       "!Any\n"
                                       "components:\n"
                                       "  - !AxisAlignedCuboidalDomainFilter\n"
                                       "    limits:\n"
                                       "      x: [0.0, 1.0]\n"
                                       "      y: [-.inf, .inf]\n"
                                       "      z: [-.inf, .inf]\n"
                                       "    components: !ConstantMap\n"
                                       "      map:\n"
                                       "        rho: 2600.0\n"
                                       "  - !GroupFilter\n"
                                       "    groups: [2]\n"
                                       "    components: !ConstantMap\n"
                                       "      map:\n"
                                       "        rho: 2700.0\n"
                                       "  - !GroupFilter\n"
                                       "    groups: [7]\n"
                                       "    components: !ConstantMap\n"
                                       "      map:\n"
                                       "        mu: 1.0\n");
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"rho"};
  const auto program = sc::easiProgram(path, query);
  Points points;
  points.x = {0.5, 2.0, 2.0, std::numeric_limits<double>::quiet_NaN(), 1.0};
  points.y = {0.0, 0.0, 0.0, 0.0, 0.0};
  points.z = {0.0, 0.0, 0.0, 0.0, 0.0};
  points.group = {1.0, 1.0, 2.0, 1.0, 3.0};
  const auto failures = failuresOf(program, points);
  std::vector<std::size_t> failing;
  failing.reserve(failures.size());
  for (const auto& [check, point] : failures) {
    failing.push_back(point);
  }
  std::ranges::sort(failing);
  failing.erase(std::ranges::unique(failing).begin(), failing.end());
  // x = 2 outside group 2, and NaN, which no box contains
  CHECK(failing == std::vector<std::size_t>{1, 3});
}

TEST_CASE("easi walker: a !LuaMap gives easi's bits" * doctest::test_suite("reader")) {
  const Files files;
  // a layer search with a break, branches on the point, `c and x or y`, Lua's max with an integer,
  // lmathx's floor and fmax, `%`, `^` (with 3: x ^ 2 is x * x from Lua 5.4 on, as here, but
  // pow(x, 2) before); x[i], x.name and x["name"]
  const std::string path =
      files.write("luamap.yaml",
                  "!LuaMap\n"
                  "returns: [rho, mu, lambda, layer]\n"
                  "function: |\n"
                  "  local tops = {1.0, 0.0, -1.0, -2.0}\n"
                  "  function f(x)\n"
                  "    local z = x[\"z\"]\n"
                  "    local layer = #tops + 1\n"
                  "    for i, top in ipairs(tops) do\n"
                  "      if z > top then\n"
                  "        layer = i\n"
                  "        break\n"
                  "      end\n"
                  "    end\n"
                  "    local rho = 2600 + 10 * layer\n"
                  "    if x.x > 0 and x[2] < 1 then rho = rho + math.floor(x.x * 3) end\n"
                  "    local vs = x.y > 0 and 3000 or math.max(x.y, -1) * 100\n"
                  "    return {rho = rho, mu = rho * vs ^ 3, lambda = math.fmax(x.x, z) % 2,\n"
                  "            layer = layer}\n"
                  "  end\n");
  sameAsEasi(
      path, {"rho", "mu", "lambda", "layer"}, pointsIn(-3.0, 3.0, {0.0, 1.0, -1.0, -2.0}, 2000));

  // after a map, whose outputs are its dimensions, in easi's order: x[1] is eta
  const std::string mapped = files.write("mapped.yaml",
                                         "!AffineMap\n"
                                         "matrix:\n"
                                         "  xi: [1.0, 0.0, 0.0]\n"
                                         "  eta: [0.0, 1.0, 1.0]\n"
                                         "translation:\n"
                                         "  xi: 0.5\n"
                                         "  eta: -1.0\n"
                                         "components: !LuaMap\n"
                                         "  returns: [rho, mu]\n"
                                         "  function: |\n"
                                         "    function f(x)\n"
                                         "      return {rho = x.xi * 2 + x[2], mu = x[1] - x.eta}\n"
                                         "    end\n");
  sameAsEasi(mapped, {"rho", "mu"}, pointsIn(-3.0, 3.0, {}, 500));

  // where Lua fails at some points, a check fails there, with the line in the file
  const std::string failing = files.write("failing.yaml",
                                          "!LuaMap\n"
                                          "returns: [rho]\n"
                                          "function: |\n"
                                          "  function f(x)\n"
                                          "    if x.z < -2.5 then\n"
                                          "      error('too deep')\n"
                                          "    end\n"
                                          "    return {rho = 2600}\n"
                                          "  end\n");
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"rho"};
  const auto program = sc::easiProgram(failing, query);
  REQUIRE(program.checks().size() == 1);
  CHECK(program.checks().front().message.find("failing.yaml@6: too deep") != std::string::npos);
  Points points;
  points.x = {0.0, 0.0, 0.0};
  points.y = {0.0, 0.0, 0.0};
  points.z = {-3.0, -2.5, 0.0};
  points.group = {1.0, 1.0, 1.0};
  const auto failures = failuresOf(program, points);
  REQUIRE(failures.size() == 1);
  CHECK(failures.front().second == 0);

  // f keeps a value from one point to the next, which the walker refuses
  const std::string counting = files.write("counting.yaml",
                                           "!LuaMap\n"
                                           "returns: [rho]\n"
                                           "function: |\n"
                                           "  function f(x)\n"
                                           "    n = (n or 0) + 1\n"
                                           "    return {rho = n}\n"
                                           "  end\n");
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(counting, query)), sc::EasiUnsupported);
}

TEST_CASE("easi walker: what it does not translate, easi evaluates" *
          doctest::test_suite("reader")) {
  const Files files;
  const std::string lua = files.write("lua.yaml",
                                      "!LuaMap\n"
                                      "returns: [rho]\n"
                                      "function: |\n"
                                      "  function f(x)\n"
                                      "    return {rho = 2600.0 + math.random()}\n"
                                      "  end\n");
  sc::EasiQuery query;
  query.dimensions = {"x", "y", "z"};
  query.parameters = {"rho"};
  CHECK_THROWS_AS(static_cast<void>(sc::easiProgram(lua, query)), sc::EasiUnsupported);
  const auto reader = sc::buildReader(lua, {"x", "y", "z"});
  CHECK(dynamic_cast<sc::EasiReader*>(reader.get()) != nullptr);
  const std::string constant = files.write("constant.yaml", "!ConstantMap\nmap:\n  rho: 2.0\n");
  const auto walked = sc::buildReader(constant, {"x", "y", "z"});
  CHECK(dynamic_cast<sc::EasiProgramReader*>(walked.get()) != nullptr);
}

TEST_CASE("a model in Python is read through the core file next to it" *
          doctest::test_suite("reader")) {
  const Files files;
  const std::string model = "import numpy as np\n# the model\n";
  const std::string source = files.write("model.py", model);
  files.write("model.sderiv",
              "#!sderiv 1\n"
              "meta generator = \"seissol-python 0.1.0\"\n"
              "meta source = \"model.py\", \"sha256:" +
                  expr::sha256(model) +
                  "\"\n"
                  "in z\n"
                  "def t0 = lt(z, -2000.0)\n"
                  "def t1 = select(t0, 2700.0, 2600.0)\n"
                  "out rho = t1\n");
  // by its prefix, and by its extension
  for (const auto& path : {"python:" + source, source}) {
    CAPTURE(path);
    const auto program = sc::buildProgram(path);
    REQUIRE(program.has_value());
    REQUIRE(program.value().outputs().size() == 1);
    CHECK(program.value().outputs()[0].name == "rho");
    reader::datafield::GridStore store;
    CHECK(expr::interpretValues(program.value(), store, {-3000.0, 0.0}, 2) ==
          std::vector<double>{2700.0, 2600.0});
  }
  const auto reader = sc::buildReader(source, {"x", "y", "z"});
  CHECK(dynamic_cast<sc::CompiledReader*>(reader.get()) != nullptr);
}

TEST_CASE("the program of a script of any kind, an easi file for the parameters asked for" *
          doctest::test_suite("reader")) {
  using Names = std::vector<std::string>;
  const Files files;
  const Names dimensions{"x", "y", "z"};
  const auto outputsOf = [](const std::optional<expr::Program>& program) {
    Names names;
    if (program.has_value()) {
      for (const auto& output : program->outputs()) {
        names.push_back(output.name);
      }
    }
    return names;
  };
  std::set<std::string> told;
  const auto asking = [&](Names wanted) {
    return [&told, wanted = std::move(wanted)](const std::set<std::string>& supplied) {
      told = supplied;
      return wanted;
    };
  };

  const std::string easi = files.write("model.yaml",
                                       "!ConstantMap\nmap:\n  rho: 2600.0\n  mu: 3e10\n"
                                       "  lambda: 4e10\n");
  std::string reason;
  const auto both = sc::buildProgram(easi, dimensions, asking({"mu", "rho"}), &reason);
  CAPTURE(reason);
  CHECK(outputsOf(both) == Names{"mu", "rho"});
  CHECK(told == std::set<std::string>{"lambda", "mu", "rho"});
  // by its prefix, and for what it does not supply, which fails at every point, as in easi
  CHECK(outputsOf(sc::buildProgram("easi:" + easi, dimensions, asking({"rho"}))) == Names{"rho"});
  const auto lacking = sc::buildProgram(easi, dimensions, asking({"vp"}));
  REQUIRE(lacking.has_value());
  REQUIRE(lacking.value().checks().size() == 1);
  CHECK(lacking.value().checks().front().message.find("Missing: {vp}") != std::string::npos);

  // the outputs of a script of another kind are all those it has, whatever is asked for
  told.clear();
  const std::string script = files.write("model.sderiv", "in x\nout a = x\nout b = 2\n");
  CHECK(outputsOf(sc::buildProgram(script, dimensions, asking({"a"}))) == Names{"a", "b"});
  CHECK(told == std::set<std::string>{"a", "b"});

  // a file the walker does not translate, and one that is no YAML
  const std::string lua = files.write("lua.yaml",
                                      "!LuaMap\n"
                                      "returns: [rho]\n"
                                      "function: |\n"
                                      "  function f(x)\n"
                                      "    return {rho = 2600.0 + math.random()}\n"
                                      "  end\n");
  reason.clear();
  CHECK_FALSE(sc::buildProgram(lua, dimensions, asking({"rho"}), &reason).has_value());
  CHECK(reason.find("random") != std::string::npos);
  const std::string broken = files.write("broken.yaml", "!ConstantMap\nmap:\n  rho: [1\n");
  reason.clear();
  CHECK_FALSE(sc::buildProgram(broken, dimensions, asking({"rho"}), &reason).has_value());
  CHECK_FALSE(reason.empty());
}

TEST_CASE("the file of a script without its prefix" * doctest::test_suite("reader")) {
  CHECK(sc::scriptFileOf("model.yaml") == "model.yaml");
  for (const std::string prefix : {"easi:", "lua:", "sderiv:", "python:"}) {
    CHECK(sc::scriptFileOf(prefix + "dir/model.any") == "dir/model.any");
  }
}

} // namespace seissol::unit_test
