// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Real.h"
#include "Config.h"
#include "Equations/Datastructures.h"
#include "Expr/Backend.h"
#include "Expr/Record.h"
#include "Expr/SderivFrontend.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/GhostStateBatch.h"
#include "Model/ScriptParameters.h"
#include "Model/StateNames.h"
#include "Physics/GhostState.h"
#include "Solver/MultipleSimulations.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <random>
#include <string>
#include <vector>

namespace seissol::unit_test::ghost_state_batch {

using Cfg = FirstConfig;
using RealT = Real<Cfg>;

/// The kernel of a batch of three faces (of the cells 2, 0 and 3 of a layer of four), against the
/// integral of the host evaluated face by face: the same values where the program gives a
/// component, and the tensor untouched where it does not -- or zero, with `zeroOthers`.
template <bool Aligned>
void checkAgainstHost(const std::string& source, bool readsInner, bool zeroOthers = false) {
  using Batch = kernels::GhostStateBatch<Cfg, Aligned>;
  constexpr std::size_t Faces = 3;
  constexpr std::size_t Nodes = Batch::NodeCount;
  constexpr std::size_t Size = Batch::TargetSize;
  constexpr std::size_t TimePoints = Cfg::ConvergenceOrder;
  constexpr std::size_t ParameterCount = Batch::ParameterCount;

  auto components = model::stateNames<model::MaterialOf<Cfg>>();
  components.resize(Batch::Columns);
  const auto parameters = model::scriptParameterNames<model::MaterialOf<Cfg>>();
  const auto program = expr::compileSderivModule(source);
  const physics::GhostStateIntegral integral(program,
                                             "test",
                                             components,
                                             readsInner ? components : std::vector<std::string>{},
                                             parameters,
                                             physics::GhostStateIntegral::Missing::Zero,
                                             TimePoints);
  REQUIRE(integral.innerCount() == (readsInner ? components.size() : 0));

  const std::vector<std::uint32_t> cells = {2, 0, 3};
  std::vector<RealT> nodes(Faces * Nodes * 3);
  for (std::size_t i = 0; i < nodes.size(); ++i) {
    nodes[i] = static_cast<RealT>(0.125 * static_cast<double>(i % 17) - 1.0);
  }
  std::vector<RealT> materials(4 * ParameterCount);
  for (std::size_t i = 0; i < materials.size(); ++i) {
    materials[i] = static_cast<RealT>(1.0 + 0.5 * static_cast<double>(i));
  }
  std::vector<RealT> inner(Faces * TimePoints * Size);
  for (std::size_t i = 0; i < inner.size(); ++i) {
    inner[i] = static_cast<RealT>(0.01 * static_cast<double>(i % 101) - 0.3);
  }
  std::vector<RealT> ghost(Faces * Size, -7.0);

  // the times of the step, as a device computes them from its clock
  const double start = 0.5;
  const double width = 0.25;
  std::vector<double> times(TimePoints);
  integral.timePoints(start, width, times.data());

  typename Batch::Data data;
  data.faces = Faces;
  data.nodes = nodes.data();
  data.parameters = materials.data();
  data.cells = cells.data();
  data.inner = readsInner ? inner.data() : nullptr;
  data.innerStride = TimePoints * Size;
  data.times = times.data();
  data.ghost = ghost.data();
  data.zeroOthers = zeroOthers;
  expr::BackendOptions backend;
  backend.preferred = expr::BackendKind::Interpreter;
  Batch batch(integral, data, backend);

  batch.evaluate(width, 0, 1.0, nullptr);

  std::vector<bool> given(components.size(), false);
  for (std::size_t j = 0; j < integral.program().outputs().size(); ++j) {
    given[integral.outputComponent(j)] = true;
  }
  for (std::size_t e = 0; e < Faces; ++e) {
    std::vector<std::array<double, 3>> points(Nodes);
    for (std::size_t p = 0; p < Nodes; ++p) {
      for (std::size_t d = 0; d < 3; ++d) {
        points[p][d] = nodes[(e * Nodes + p) * 3 + d];
      }
    }
    std::vector<double> material(ParameterCount);
    for (std::size_t k = 0; k < ParameterCount; ++k) {
      material[k] = materials[cells[e] * ParameterCount + k];
    }
    std::vector<double> innerOfFace(TimePoints * integral.innerCount() * Nodes);
    for (std::size_t t = 0; t < TimePoints; ++t) {
      const auto view = Batch::TargetInit::view::create(const_cast<RealT*>(inner.data()) +
                                                        (e * TimePoints + t) * Size);
      const auto slice = multisim::simtensor<Cfg>(view, 0);
      for (std::size_t k = 0; k < integral.innerCount(); ++k) {
        for (std::size_t p = 0; p < Nodes; ++p) {
          innerOfFace[(t * integral.innerCount() + k) * Nodes + p] = slice(p, k);
        }
      }
    }
    std::vector<double> expected(components.size() * Nodes);
    integral.evaluate(start,
                      width,
                      1,
                      points.data(),
                      Nodes,
                      material.data(),
                      innerOfFace.data(),
                      expected.data());

    const auto view = Batch::TargetInit::view::create(ghost.data() + e * Size);
    const auto slice = multisim::simtensor<Cfg>(view, 0);
    for (std::size_t k = 0; k < components.size(); ++k) {
      for (std::size_t p = 0; p < Nodes; ++p) {
        CAPTURE(e);
        CAPTURE(k);
        CAPTURE(p);
        if (given[k]) {
          CHECK(slice(p, k) ==
                doctest::Approx(static_cast<RealT>(expected[k * Nodes + p])).epsilon(1e-6));
        } else {
          CHECK(slice(p, k) == (zeroOthers ? 0.0 : -7.0));
        }
      }
    }
  }
}

TEST_CASE("GhostStateBatch: the faces of a batch in one kernel, as the host does them face by "
          "face") {
  const auto components = model::stateNames<model::MaterialOf<Cfg>>();
  const auto& first = components.front();
  const auto& last = components[kernels::GhostStateBatch<Cfg, false>::Columns - 1];

  SUBCASE("the analytical boundary: the nodes, the time, sim and the material") {
    checkAgainstHost<false>("in x, y, z, t, rho, sim\nout " + last + " = x * t + rho + sim\nout " +
                                first + " = y * y - z * t * t\n",
                            false);
  }
  SUBCASE("the analytical boundary, which writes zero where the script gives nothing") {
    checkAgainstHost<false>(
        "in x, t, rho, sim\nout " + last + " = x * t + rho + sim\n", false, true);
  }
  SUBCASE("the nonlinear Dirichlet boundary: the state inside at the time points") {
    checkAgainstHost<false>("in x, t, " + first + ", " + last + "\nout " + first + " = -2.0 * " +
                                first + " + x * t\nout " + last + " = " + last + " * " + first +
                                "\n",
                            true);
  }
  SUBCASE("a script that checks its points, all of which meet it") {
    checkAgainstHost<false>("in x, t, " + first + "\ncheck " + first +
                                " + x * t < 10, \"slow\"\nout " + first + " = -2.0 * " + first +
                                "\n",
                            true);
  }
  SUBCASE("the same in the face-aligned basis") {
    const auto& lastAligned = components[kernels::GhostStateBatch<Cfg, true>::Columns - 1];
    checkAgainstHost<true>("in z, rho, " + first + ", " + lastAligned + "\nout " + first + " = -" +
                               first + " * rho\nout " + lastAligned + " = " + lastAligned +
                               " + z\n",
                           true);
  }
}

TEST_CASE("GhostStateBatch: the record ends with the last step") {
  using Batch = kernels::GhostStateBatch<Cfg, false>;
  constexpr std::size_t Nodes = Batch::NodeCount;
  constexpr std::size_t TimePoints = Cfg::ConvergenceOrder;
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() /
      ("seissol-test-ghost-batch-" + std::to_string(std::random_device{}()));
  expr::setRecordDirectory(directory.string(), {"build = the test"});
  const auto component = model::stateNames<model::MaterialOf<Cfg>>().front();
  const physics::GhostStateIntegral integral(
      expr::compileSderivModule("in " + component + ", t\nout " + component + " = 7.0 * t * " +
                                component + "\n"),
      "test",
      {component},
      {component},
      model::scriptParameterNames<model::MaterialOf<Cfg>>(),
      physics::GhostStateIntegral::Missing::Zero,
      TimePoints);
  const std::vector<std::uint32_t> cells = {0, 0};
  std::vector<RealT> inner(2 * TimePoints * Batch::TargetSize);
  std::vector<double> times(TimePoints);
  std::vector<RealT> ghost(2 * Batch::TargetSize);
  Batch::Data data;
  data.faces = 2;
  data.cells = cells.data();
  data.inner = inner.data();
  data.innerStride = TimePoints * Batch::TargetSize;
  data.times = times.data();
  data.ghost = ghost.data();
  Batch batch(integral, data, {});
  constexpr std::size_t Steps = 3;
  for (std::size_t step = 0; step < Steps; ++step) {
    std::ranges::fill(inner, static_cast<RealT>(step));
    integral.timePoints(static_cast<double>(step), 1.0, times.data());
    // the last simulation of the run, where it is a fused one
    batch.evaluate(1.0, Cfg::NumSimulations - 1, 0.0, nullptr);
  }
  expr::finishRecords();
  expr::setRecordDirectory("");

  std::vector<expr::Record> records;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    std::ifstream file(entry.path());
    const std::string text((std::istreambuf_iterator<char>(file)),
                           std::istreambuf_iterator<char>());
    records.push_back(expr::parseRecord(text, entry.path().string()));
  }
  std::filesystem::remove_all(directory);
  REQUIRE(records.size() == 1);
  const auto& record = records[0];
  CHECK(record.compared == 2 * Nodes);
  REQUIRE(record.lastCall.size() == record.sample.size());
  for (std::size_t i = 0; i < integral.program().inputs().size(); ++i) {
    if (integral.input(i) == physics::GhostStateIntegral::Input::Inner) {
      CHECK(record.sample[0].inputs[i] == 0.0);
      CHECK(record.lastCall[0].inputs[i] == static_cast<double>(Steps - 1));
    }
  }
  CHECK(record.lastCall[0].interpreter[0] != 0.0);
}

TEST_CASE("GhostStateBatch: a node that does not meet a check of the script") {
  using Batch = kernels::GhostStateBatch<Cfg, false>;
  constexpr std::size_t Nodes = Batch::NodeCount;
  constexpr std::size_t TimePoints = Cfg::ConvergenceOrder;
  auto components = model::stateNames<model::MaterialOf<Cfg>>();
  components.resize(Batch::Columns);

  std::vector<RealT> nodes(2 * Nodes * 3, 1.0);
  const std::vector<RealT> materials(Batch::ParameterCount, 1.0);
  const std::vector<std::uint32_t> cells = {0, 0};
  std::vector<double> times(TimePoints, 2.0);
  times[1] = 1.0;
  std::vector<RealT> ghost(2 * Batch::TargetSize);
  typename Batch::Data data;
  data.faces = 2;
  data.nodes = nodes.data();
  data.parameters = materials.data();
  data.cells = cells.data();
  data.times = times.data();
  data.ghost = ghost.data();

  // one that gives a component, and one that gives none and only checks the nodes
  for (const std::string& output : {components.front(), std::string("other")}) {
    CAPTURE(output);
    const physics::GhostStateIntegral integral(
        expr::compileSderivModule("in x, t\ncheck x < 10 * t, \"near\"\nout def " + output +
                                  " = x\n"),
        "test",
        components,
        {},
        model::scriptParameterNames<model::MaterialOf<Cfg>>(),
        physics::GhostStateIntegral::Missing::Zero,
        TimePoints);
    CHECK(integral.program().outputs().empty() == (output == "other"));
    for (const auto kind : {expr::BackendKind::Interpreter, expr::BackendKind::RtcCpu}) {
      CAPTURE(expr::name(kind));
      expr::BackendOptions backend;
      backend.preferred = kind;
      backend.raise = true;
      backend.quiet = true;
      Batch batch(integral, data, backend);
      const auto reported = [&]() -> std::string {
        try {
          batch.evaluate(0.25, 0, 0.0, nullptr);
        } catch (const expr::EvaluationError& error) {
          return error.what();
        }
        return {};
      };
      nodes[(Nodes + 2) * 3] = 1.0;
      CHECK(reported().empty());
      // the third node of the second face, at the second time point
      nodes[(Nodes + 2) * 3] = 15.0;
      CHECK(reported() == "expr: near -- point " + std::to_string(Nodes + 2) +
                              " of the call does not meet the check of the program (from 2:9) "
                              "(t = 1, x = 15, y = 1, z = 1)");
    }
  }
}

} // namespace seissol::unit_test::ghost_state_batch
