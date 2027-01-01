// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "doctest.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/DirichletCondition.h"

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace dirichletconditiontest {

/// A model whose terms are constants.
class ConstantTerms : public data::DataReader {
  public:
  explicit ConstantTerms(std::map<std::string, double> terms) : terms_(std::move(terms)) {
    names_.reserve(terms_.size());
    for (const auto& term : terms_) {
      names_.push_back(term.first);
    }
  }

  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return names_; }
  void prepare(const data::DataTable& /*table*/) override {}
  void call(const data::DataTable& table) override {
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction != data::Direction::In) {
        entry.setValueAs(0, terms_.at(entry.name));
      }
    }
  }

  private:
  std::map<std::string, double> terms_;
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> names_;
};

inline std::string mapTerm(const std::string& to, const std::string& from) {
  return "map_" + to + "_" + from;
}

/// The configurations built into the executable.
inline std::vector<ConfigId> builtConfigs() {
  std::vector<ConfigId> configs(builtConfigCount());
  std::iota(configs.begin(), configs.end(), 0);
  return configs;
}

/// The names of the quantities of the medium of a configuration.
inline std::vector<std::string> quantitiesOf(ConfigId config) {
  return dispatchConfig(config, [](auto cfg) {
    const auto& names = model::MaterialOf<decltype(cfg)>::Quantities;
    return std::vector<std::string>(names.begin(), names.end());
  });
}

} // namespace dirichletconditiontest

// A run may have cells of several media, whose conditions one file states: each cell takes the
// terms between the quantities of its own medium. The file here has a term for every quantity and
// every relation to the first one, of all media of the executable.
TEST_CASE_TEMPLATE("A cell takes the terms of a boundary condition that are of its medium",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using namespace dirichletconditiontest;
  using real = Real<Cfg>;
  std::map<std::string, double> terms{{"frame", 1.0}};
  const auto state = [&](const std::string& term) {
    // (a value of its own for each term, exact in single precision)
    terms.emplace(term, 2.0 + 0.125 * static_cast<double>(terms.size()));
  };
  for (const auto config : builtConfigs()) {
    const auto names = quantitiesOf(config);
    for (const auto& name : names) {
      state("const_" + name);
      state(mapTerm(name, name));
      state(mapTerm(name, names.front()));
    }
  }

  const initializer::DirichletCondition condition(std::make_unique<ConstantTerms>(terms),
                                                  builtConfigs());
  const std::array<double, 3> barycenter{0.25, 0.5, 0.75};
  alignas(Alignment) real mapData[tensor::dirichletMapGlobal<Cfg>::size()]{};
  alignas(Alignment) real constantData[tensor::dirichletOffsetGlobal<Cfg>::size()]{};
  const auto frame = condition.query<Cfg>(barycenter.data(), mapData, constantData, {0});
  CHECK(frame == initializer::BoundaryFrame::FaceAligned);

  auto map = init::dirichletMapGlobal<Cfg>::view::create(mapData);
  auto constant = init::dirichletOffsetGlobal<Cfg>::view::create(constantData);
  const auto& names = model::MaterialOf<Cfg>::Quantities;
  for (std::size_t to = 0; to < names.size(); ++to) {
    CAPTURE(names[to]);
    CHECK(multisim::multisimWrap<Cfg>(constant, 0, to) ==
          static_cast<real>(terms.at("const_" + names[to])));
    for (std::size_t from = 0; from < names.size(); ++from) {
      CAPTURE(names[from]);
      const auto stated = terms.find(mapTerm(names[to], names[from]));
      // what the file does not state extrapolates the state inside
      const double extrapolated = to == from ? 1.0 : 0.0;
      CHECK(map(to, from) ==
            static_cast<real>(stated == terms.end() ? extrapolated : stated->second));
    }
  }
}

TEST_CASE("The terms of a boundary condition relate the quantities of a medium of the run") {
  using namespace dirichletconditiontest;
  using initializer::misnamedBoundaryTerms;
  for (const auto config : builtConfigs()) {
    const auto names = quantitiesOf(config);
    CAPTURE(names.front());
    CHECK(misnamedBoundaryTerms({}, {config}).empty());
    CHECK(misnamedBoundaryTerms(
              {"frame", "const_" + names.back(), mapTerm(names.front(), names.back())}, {config})
              .empty());
    const auto misnamed =
        misnamedBoundaryTerms({"map_v1_v1", "map_v1_w1", "const_w2", "frames"}, {config});
    CHECK(misnamed.starts_with("const_w2, frames, map_v1_w1, but no medium of the run"));
    CHECK(misnamed.ends_with(names.back()));

    // two media: the terms of both, but none between a quantity of the one and one of the other
    for (const auto other : builtConfigs()) {
      const auto namesOfOther = quantitiesOf(other);
      if (names.front() == namesOfOther.front()) {
        continue;
      }
      const auto own = mapTerm(names.front(), names.front());
      const auto ofOther = mapTerm(namesOfOther.front(), namesOfOther.front());
      const auto between = mapTerm(names.front(), namesOfOther.front());
      CHECK(misnamedBoundaryTerms({own, ofOther}, {config, other}).empty());
      CHECK(misnamedBoundaryTerms({own, ofOther}, {config}).starts_with(ofOther + ", but"));
      CHECK(misnamedBoundaryTerms({own, ofOther, between}, {config, other})
                .starts_with(between + ","));
    }
  }
}

} // namespace seissol::unit_test
