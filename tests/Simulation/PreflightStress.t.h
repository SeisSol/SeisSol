// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/MeshTools.h"
#include "Simulation/PreflightMesh.h"
#include "Simulation/PreflightStress.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace stress_check {

/// Gives each of its parameters as a function of the position and the mesh group.
class FunctionModel : public data::DataReader {
  public:
  using Function = std::function<double(const Eigen::Vector3d&, int)>;

  explicit FunctionModel(std::map<std::string, Function> parameters)
      : parameters_(std::move(parameters)) {
    for (const auto& [name, function] : parameters_) {
      outputs_.push_back(name);
    }
  }
  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return outputs_; }
  void prepare(const data::DataTable& /*table*/) override {}
  void call(const data::DataTable& table) override {
    std::map<std::string, const data::DataEntry*> inputs;
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction == data::Direction::In) {
        inputs[entry.name] = &entry;
      }
    }
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction == data::Direction::In) {
        continue;
      }
      for (std::size_t p = 0; p < table.numPoints(); ++p) {
        const Eigen::Vector3d point(inputs.at("x")->getValue<double>(p),
                                    inputs.at("y")->getValue<double>(p),
                                    inputs.at("z")->getValue<double>(p));
        entry.setValueAs(
            p, parameters_.at(entry.name)(point, inputs.at("group")->getValue<std::int32_t>(p)));
      }
    }
  }

  private:
  std::map<std::string, Function> parameters_;
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> outputs_;
};

constexpr double Length = 1000;
constexpr double Density = 2700;
constexpr double Gravity = 9.81;

/// The stress of the box in balance with its weight: with a shear stress that part of the weight
/// hangs on, and which leaves a traction at the surface.
constexpr double Shear = 3000;

inline std::map<std::string, FunctionModel::Function> balancedStress() {
  const auto constant = [](double value) {
    return [value](const Eigen::Vector3d&, int) { return value; };
  };
  const auto ofDepth = [](double gradient) {
    return [gradient](const Eigen::Vector3d& x, int) { return gradient * x(2); };
  };
  return {{"s_xx", ofDepth(0.6 * Density * Gravity)},
          {"s_yy", ofDepth(0.4 * Density * Gravity)},
          {"s_zz", ofDepth(Density * Gravity - Shear)},
          {"s_xy", constant(2e5)},
          {"s_yz", constant(0)},
          {"s_xz", [](const Eigen::Vector3d& x, int) { return Shear * x(0); }}};
}

struct Box {
  /// the cubes per direction, each cut into six cells
  std::size_t cubes{4};
  /// how far the nodes inside are moved, relative to the size of a cube
  double skew{0.15};
  /// whether the sides across x are the same, i.e. no boundary
  bool periodic{false};
  /// whether there is a fault in the middle, across x; its plus side is the one of the smaller x
  bool fault{false};
  /// the surface, and the other sides
  FaceType surface{FaceType::FreeSurface};
  FaceType sides{FaceType::Outflow};

  [[nodiscard]] std::size_t nodes() const { return (cubes + 1) * (cubes + 1) * (cubes + 1); }
};

/// The cells of a box from (0, 0, -Length) to (Length, Length, 0), as the scan of a mesh hands them
/// on; those of the half with the larger x have the group 2, the others the group 1.
inline initializer::meshscan::CellChunk cellsOf(const Box& box) {
  using Corner = std::array<std::size_t, 3>;
  const auto n = box.cubes;
  const auto place = [&](const Corner& corner) {
    std::array<double, 3> x{};
    const bool inside =
        std::ranges::all_of(corner, [&](std::size_t i) { return i > 0 && i < n; }) &&
        2 * corner[0] != n;
    for (std::size_t d = 0; d < x.size(); ++d) {
      x[d] = static_cast<double>(corner[d]) * Length / static_cast<double>(n);
      if (inside) {
        const auto seed = static_cast<double>(corner[0] + 3 * corner[1] + 7 * corner[2] + 11 * d);
        x[d] += box.skew * Length / static_cast<double>(n) * std::sin(5 * seed);
      }
    }
    x[2] -= Length;
    return x;
  };
  const auto node = [&](Corner corner) {
    if (box.periodic) {
      corner[0] %= n;
    }
    return static_cast<std::uint64_t>((corner[0] * (n + 1) + corner[1]) * (n + 1) + corner[2]);
  };

  initializer::meshscan::CellChunk chunk;
  const auto add = [&](const Corner& cube, const std::array<std::size_t, 3>& axes) {
    // along the axes, one after the other, from one corner of the cube to the opposite one
    std::array<Corner, 4> corners{};
    corners[0] = cube;
    for (std::size_t k = 0; k < axes.size(); ++k) {
      corners[k + 1] = corners[k];
      ++corners[k + 1][axes[k]];
    }
    const bool even = (axes[1] + 3 - axes[0]) % 3 == 1;
    if (!even) {
      std::swap(corners[1], corners[2]);
    }
    std::array<std::array<double, 3>, 4> vertices{};
    std::array<std::uint64_t, 4> nodes{};
    for (std::size_t k = 0; k < corners.size(); ++k) {
      vertices[k] = place(corners[k]);
      nodes[k] = node(corners[k]);
    }
    const bool high = 2 * cube[0] >= n;
    std::array<initializer::meshscan::ChunkFace, 4> faces{};
    for (std::size_t face = 0; face < faces.size(); ++face) {
      const auto all = [&](std::size_t axis, std::size_t index) {
        return std::ranges::all_of(MeshTools::FACE2NODES[face],
                                   [&](int vertex) { return corners[vertex][axis] == index; });
      };
      auto& info = faces[face];
      if (all(2, n)) {
        info.type = box.surface;
      } else if (all(2, 0) || all(1, 0) || all(1, n) ||
                 (!box.periodic && (all(0, 0) || all(0, n)))) {
        info.type = box.sides;
      } else if (box.fault && 2 * corners[MeshTools::FACE2NODES[face][0]][0] == n &&
                 all(0, n / 2)) {
        info = {.type = FaceType::DynamicRupture, .tag = 3, .plus = !high};
      }
    }
    chunk.vertices.push_back(vertices);
    chunk.nodes.push_back(nodes);
    chunk.faces.push_back(faces);
    chunk.groups.push_back(high ? 2 : 1);
    chunk.valid.push_back(1);
  };
  for (std::size_t i = 0; i < n * n * n; ++i) {
    std::array<std::size_t, 3> axes{0, 1, 2};
    do {
      add({i / (n * n), (i / n) % n, i % n}, axes);
    } while (std::ranges::next_permutation(axes).found);
  }
  return chunk;
}

/// The findings for the cells of `box` in the configuration `config` (or `ofGroup2` for the group
/// 2), a part of the cells after the other.
inline initializer::stresscheck::StressFindings
    findingsFor(const Box& box,
                ConfigId config,
                initializer::stresscheck::StressCheckSettings settings,
                std::optional<ConfigId> ofGroup2 = {}) {
  settings.runConfigs.config = config;
  if (ofGroup2.has_value()) {
    settings.runConfigs.groupConfigs[2] = ofGroup2.value();
  }
  settings.gravitationalAcceleration = Gravity;
  settings.nodes = box.nodes();
  initializer::stresscheck::StressCheck check(settings);
  const auto all = cellsOf(box);
  constexpr std::size_t Part = 100;
  for (std::size_t first = 0; first < all.vertices.size(); first += Part) {
    const auto last = std::min(first + Part, all.vertices.size());
    const auto part = [&](const auto& values) {
      return std::decay_t<decltype(values)>(values.begin() + static_cast<std::ptrdiff_t>(first),
                                            values.begin() + static_cast<std::ptrdiff_t>(last));
    };
    const initializer::meshscan::CellChunk chunk{.first = first,
                                                 .vertices = part(all.vertices),
                                                 .nodes = part(all.nodes),
                                                 .faces = part(all.faces),
                                                 .groups = part(all.groups),
                                                 .valid = part(all.valid)};
    check.visit(chunk, std::vector<double>(last - first, Density));
  }
  return check.findings();
}

} // namespace stress_check

TEST_CASE_TEMPLATE("The check of the initial stress" * doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using namespace stress_check;
  constexpr auto Config = configIdOf<Cfg>();
  constexpr double Exact = 1e-10;

  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    // a fluid has no stress that the model could give
    FunctionModel model(balancedStress());
    const auto findings = findingsFor(Box{}, Config, {.stress = &model});
    CHECK(findings.nodes == 0);
    CHECK(findings.cells == 0);
    CHECK(findings.surfaceFaces == 0);
  } else {
    SUBCASE("finds nothing missing where the stress carries the weight") {
      FunctionModel model(balancedStress());
      const Box box{};
      const auto findings = findingsFor(box, Config, {.stress = &model});
      CHECK(findings.nodes == box.nodes());
      CHECK(findings.cells == 6 * box.cubes * box.cubes * box.cubes);
      CHECK(findings.carried == doctest::Approx(1).epsilon(Exact));
      CHECK(findings.missing.value < Exact);
      CHECK_FALSE(findings.withPressure);
      // the shear stress at the surface grows with x
      CHECK(findings.surfaceFaces == 2 * box.cubes * box.cubes);
      CHECK(findings.surface.value < Shear * Length);
      CHECK(findings.surface.value > 0.95 * Shear * Length);
      CHECK(findings.surface.value == doctest::Approx(Shear * findings.surface.place(0)));
      CHECK(findings.surface.place(2) == doctest::Approx(0));
      CHECK(findings.scale == doctest::Approx((Density * Gravity - Shear) * Length).epsilon(0.05));
      // there is no plasticity and no fault
      CHECK(findings.plasticCells == 0);
      CHECK(findings.faultFaces == 0);
    }

    SUBCASE("finds the share of the weight that the stress does not carry") {
      auto stress = balancedStress();
      stress["s_zz"] = [](const Eigen::Vector3d& x, int) {
        return (0.63 * Density * Gravity - Shear) * x(2);
      };
      {
        FunctionModel model(stress);
        const auto findings = findingsFor(Box{}, Config, {.stress = &model});
        CHECK(findings.carried == doctest::Approx(0.63).epsilon(Exact));
        CHECK(findings.missingMedian == doctest::Approx(0.37).epsilon(Exact));
        CHECK(findings.missing99 == doctest::Approx(0.37).epsilon(Exact));
        CHECK(findings.missing.value == doctest::Approx(0.37).epsilon(Exact));
      }
      // the pressure in the pores carries it
      stress["p"] = [](const Eigen::Vector3d& x, int) { return -0.37 * Density * Gravity * x(2); };
      FunctionModel model(stress);
      const auto findings = findingsFor(Box{}, Config, {.stress = &model});
      CHECK(findings.withPressure);
      CHECK(findings.carried == doctest::Approx(1).epsilon(Exact));
      CHECK(findings.missing.value < Exact);
    }

    SUBCASE("finds a jump of the traction between two cells") {
      constexpr double Jump = 1e6;
      auto stress = balancedStress();
      const auto smooth = stress.at("s_xx");
      stress["s_xx"] = [smooth](const Eigen::Vector3d& x, int group) {
        return smooth(x, group) + (group == 2 ? Jump : 0.0);
      };
      FunctionModel model(stress);
      const Box box{.skew = 0};
      const auto findings = findingsFor(box, Config, {.stress = &model});
      CHECK(findings.missingMedian < Exact);
      CHECK(findings.missing.place(0) == doctest::Approx(Length / 2));
      // a node inside has the area h^2 of the jump and the weight of the volume h^3
      const auto size = Length / static_cast<double>(box.cubes);
      CHECK(findings.missing.value > 0.99 * Jump / (Density * Gravity * size));
      CHECK(findings.carried == doctest::Approx(1).epsilon(Exact));
    }

    SUBCASE("takes the sides of a periodic mesh for the same") {
      FunctionModel model(balancedStress());
      auto stress = balancedStress();
      // (a shear stress that grows with x does not repeat itself)
      stress["s_xz"] = [](const Eigen::Vector3d&, int) { return 0.0; };
      stress["s_zz"] = [](const Eigen::Vector3d& x, int) { return Density * Gravity * x(2); };
      FunctionModel repeating(stress);
      const Box box{.periodic = true};
      const auto findings = findingsFor(box, Config, {.stress = &repeating});
      CHECK(findings.nodes == box.cubes * (box.cubes + 1) * (box.cubes + 1));
      CHECK(findings.missing.value < Exact);
      CHECK(findings.surface.value < Exact * Density * Gravity * Length);
      CHECK(findingsFor(box, Config, {.stress = &model}).missing.value > 0.1);
    }

    SUBCASE("finds the cells that yield") {
      constexpr double ShearStress = 1.5e6;
      const auto constant = [](double value) {
        return [value](const Eigen::Vector3d&, int) { return value; };
      };
      FunctionModel model(
          {{"s_xx", constant(-2e6)},
           {"s_yy", constant(-2e6)},
           {"s_zz", constant(-2e6)},
           {"s_xy", constant(ShearStress)},
           {"s_yz", constant(0)},
           {"s_xz", constant(0)},
           {"bulkFriction", constant(0)},
           {"plastCo", [](const Eigen::Vector3d&, int group) { return group == 2 ? 1e6 : 2e6; }}});
      const Box box{};
      initializer::stresscheck::StressCheckSettings settings{.stress = &model,
                                                             .plasticity = &model};
      settings.plasticityParameters.enabled = true;
      for (const bool pointwise : {true, false}) {
        settings.plasticityParameters.pointwise = pointwise;
        const auto findings = findingsFor(box, Config, settings);
        CHECK(findings.plasticCells == 6 * box.cubes * box.cubes * box.cubes);
        CHECK(findings.yieldingCells == 3 * box.cubes * box.cubes * box.cubes);
        CHECK(findings.beyondStrength.value == doctest::Approx(ShearStress - 1e6));
        CHECK(findings.beyondStrength.place(0) > Length / 2);
      }
      // not in a group without plasticity
      settings.plasticityParameters.disabledGroups = {2};
      const auto findings = findingsFor(box, Config, settings);
      CHECK(findings.plasticCells == 3 * box.cubes * box.cubes * box.cubes);
      CHECK(findings.yieldingCells == 0);
    }

    SUBCASE("compares the faults with the rock on both sides") {
      auto stress = balancedStress();
      const auto smooth = stress.at("s_xx");
      // the traction of the rock is the mean of both sides
      stress["s_xx"] = [smooth](const Eigen::Vector3d& x, int group) {
        return smooth(x, group) + (group == 2 ? 1e5 : -1e5);
      };
      FunctionModel model(stress);
      const Box box{.fault = true};
      for (const double difference : {0.0, 7e4}) {
        // across x from the plus side to the minus side, the strike is -y and the dip is -z
        FunctionModel traction(
            {{"T_n", smooth},
             {"T_s", [](const Eigen::Vector3d&, int group) { return group == 3 ? -2e5 : 0.0; }},
             {"T_d",
              [difference](const Eigen::Vector3d& x, int) { return -Shear * x(0) + difference; }}});
        auto shifted = balancedStress();
        shifted["s_xy"] = [difference](const Eigen::Vector3d&, int) { return 2e5 + difference; };
        // (which does not touch the traction on the fault)
        shifted["s_yy"] = [](const Eigen::Vector3d&, int) { return 1e9; };
        FunctionModel cartesian(shifted);
        const auto findsDifference = [&](FunctionModel& fault) {
          const auto findings = findingsFor(box, Config, {.stress = &model, .fault = &fault});
          CHECK(findings.faultFaces == 2 * box.cubes * box.cubes);
          CHECK(findings.fault.value == doctest::Approx(difference).epsilon(1e-6));
          if (difference > 0) {
            CHECK(findings.fault.place(0) == doctest::Approx(Length / 2));
          }
        };
        findsDifference(traction);
        findsDifference(cartesian);
      }
      // a fault whose stress is not given
      FunctionModel friction({{"mu_s", [](const Eigen::Vector3d&, int) { return 0.6; }}});
      CHECK(findingsFor(box, Config, {.stress = &model, .fault = &friction}).faultFaces == 0);
    }

    SUBCASE("looks at a part of a large mesh") {
      FunctionModel model(balancedStress());
      FunctionModel fault(balancedStress());
      const Box box{.cubes = 8, .fault = true};
      constexpr std::size_t SampleSize = 60;
      const auto findings =
          findingsFor(box, Config, {.stress = &model, .fault = &fault, .sample = SampleSize});
      CHECK(findings.nodes > SampleSize / 2);
      CHECK(findings.nodes < 2 * SampleSize);
      CHECK(findings.cells < 6 * box.cubes * box.cubes * box.cubes);
      // with all cells around the nodes, and with both sides of the fault
      CHECK(findings.missing.value < Exact);
      CHECK(findings.surfaceFaces == SampleSize);
      CHECK(findings.faultFaces == SampleSize);
      CHECK(findings.fault.value < 1);
    }

    SUBCASE("leaves out the nodes next to a fluid") {
      std::optional<ConfigId> fluid;
      for (ConfigId id = 0; id < builtConfigCount(); ++id) {
        if (!dispatchConfig(id, [](auto cfg) {
              return model::MaterialOf<decltype(cfg)>::SupportsPlasticity;
            })) {
          fluid = id;
        }
      }
      if (fluid.has_value()) {
        // the model gives something in the fluid, too, which does not count
        auto stress = balancedStress();
        const auto smooth = stress.at("s_xx");
        stress["s_xx"] = [smooth](const Eigen::Vector3d& x, int group) {
          return group == 2 ? 1e9 : smooth(x, group);
        };
        FunctionModel model(stress);
        const Box box{};
        const auto findings = findingsFor(box, Config, {.stress = &model}, fluid);
        CHECK(findings.nodes == box.cubes / 2 * (box.cubes + 1) * (box.cubes + 1));
        CHECK(findings.missing.value < Exact);
        CHECK(findings.surfaceFaces == box.cubes * box.cubes);
      }
    }
  }
}

} // namespace seissol::unit_test
