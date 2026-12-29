// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_T_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "TestConfigs.h"

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::unit_test {

namespace fault_parameters {

/// Tetrahedra apart from each other, the cell i with a fault on its side i % 4, whose tag is
/// 100 + i.
class FaultCells : public geometry::MeshReader {
  public:
  explicit FaultCells(std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
      const auto shift = static_cast<double>(i);
      Element element;
      element.localId = i;
      for (std::size_t vertex = 0; vertex < Cell::NumVertices; ++vertex) {
        CoordinateT coords{3.0 * shift, shift, -shift};
        if (vertex > 0) {
          coords[vertex - 1] += 1.0 + 0.25 * shift;
        }
        element.vertices[vertex] = vertices_.size();
        vertices_.push_back(Vertex{.coords = coords, .elements = {i}});
      }
      const auto side = static_cast<std::int8_t>(i % Cell::NumFaces);
      element.faultTags[side] = 100 + static_cast<int>(i);
      elements_.push_back(element);

      Fault fault;
      fault.element = i;
      fault.side = side;
      fault_.push_back(fault);
    }
  }
};

/// What the models of a test were asked for.
struct Log {
  //! how often each file was opened
  std::map<std::string, std::size_t> opened;
  //! the parameters of every evaluation of a file that has points
  std::map<std::string, std::vector<std::set<std::string>>> evaluations;
};

/// The value of the parameter `parameter` of the file `file` at a point.
inline double valueAt(const std::string& file,
                      const std::string& parameter,
                      double x,
                      double y,
                      double z,
                      std::int32_t group) {
  const double factor = file == "first" ? 1.0 : -3.0;
  const double ofParameter = parameter == "a" ? 1.0 : 0.125;
  return factor * ofParameter * (x + 7.0 * y - 11.0 * z + 1.0e3 * group);
}

/// A model in the file `file` with the parameters a, b and c, which are linear in the coordinates.
class LinearModel : public data::DataReader {
  public:
  LinearModel(std::string file, Log& log) : file_(std::move(file)), log_(log) {
    ++log_.opened[file_];
  }
  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return outputs_; }
  void prepare(const data::DataTable& table) override {}
  void call(const data::DataTable& table) override {
    std::map<std::string, const data::DataEntry*> inputs;
    std::set<std::string> outputs;
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction == data::Direction::In) {
        inputs[entry.name] = &entry;
      } else {
        outputs.insert(entry.name);
      }
    }
    if (table.numPoints() > 0) {
      log_.evaluations[file_].push_back(outputs);
    }
    for (const auto& entry : table.dataEntries()) {
      for (std::size_t p = 0; p < table.numPoints() && outputs.contains(entry.name); ++p) {
        entry.setValueAs(p,
                         valueAt(file_,
                                 entry.name,
                                 inputs.at("x")->getValue<double>(p),
                                 inputs.at("y")->getValue<double>(p),
                                 inputs.at("z")->getValue<double>(p),
                                 inputs.at("group")->getValue<std::int32_t>(p)));
      }
    }
  }

  private:
  std::string file_;
  Log& log_;
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> outputs_{"a", "b", "c"};
};

/// Checks that `values` holds the parameter `parameter` of the file `file` for the simulation
/// `simulation` on the fault face `meshFace` at the position `position`, or the number -1 where
/// `file` is empty.
template <typename Cfg>
void checkFace(const geometry::MeshReader& mesh,
               const std::vector<Real<Cfg>>& values,
               const std::string& file,
               const std::string& parameter,
               std::size_t meshFace,
               std::size_t position,
               std::size_t simulation) {
  const std::vector<std::size_t> faces{meshFace};
  const auto points = initializer::FaultGPGenerator<Cfg>(mesh, faces).generate();
  constexpr auto NumPoints = dr::misc::NumPaddedPointsSingleSim<Cfg>;
  REQUIRE(points.numPoints() == NumPoints);
  const auto& columns = points.dataEntries();
  for (std::size_t p = 0; p < NumPoints; ++p) {
    const auto expected = file.empty() ? -1.0
                                       : valueAt(file,
                                                 parameter,
                                                 columns.at(0).template getValue<double>(p),
                                                 columns.at(1).template getValue<double>(p),
                                                 columns.at(2).template getValue<double>(p),
                                                 columns.at(3).template getValue<std::int32_t>(p));
    REQUIRE(values.at((position * NumPoints + p) * Cfg::NumSimulations + simulation) ==
            static_cast<Real<Cfg>>(expected));
  }
}

} // namespace fault_parameters

TEST_CASE_TEMPLATE_DEFINE("The fault files are read once for all layers of the faces",
                          Cfg,
                          FaultFilesOnce) {
  using namespace fault_parameters;
  const FaultCells mesh(5);
  Log log;
  initializer::FaultParameterDB parameters(
      mesh, [&log](const std::string& path, const std::vector<std::string>& /*inputs*/) {
        return std::make_unique<LinearModel>(path, log);
      });

  // one layer with two faces out of order, one with three faces of which the request leaves out
  // one, one without faces, and one that asks for more
  std::vector<std::size_t> all(Cfg::NumSimulations);
  std::iota(all.begin(), all.end(), 0);
  const auto arrayFor = [](std::size_t faces) {
    return std::vector<Real<Cfg>>(faces * dr::misc::NumPaddedPoints<Cfg>, -1);
  };
  auto a0 = arrayFor(2);
  auto b0 = arrayFor(2);
  parameters.template request<Cfg>("first",
                                   {{.meshFace = 3, .position = 0}, {.meshFace = 0, .position = 1}},
                                   all,
                                   {{"a", a0.data()}, {"b", b0.data()}});
  auto a1 = arrayFor(3);
  auto b1 = arrayFor(3);
  parameters.template request<Cfg>("first",
                                   {{.meshFace = 1, .position = 0}, {.meshFace = 4, .position = 2}},
                                   all,
                                   {{"a", a1.data()}, {"b", b1.data()}});
  parameters.template request<Cfg>("first", {}, all, {{"a", nullptr}, {"b", nullptr}});
  auto a2 = arrayFor(1);
  auto b2 = arrayFor(1);
  auto c2 = arrayFor(1);
  parameters.template request<Cfg>("first",
                                   {{.meshFace = 2, .position = 0}},
                                   all,
                                   {{"a", a2.data()}, {"b", b2.data()}, {"c", c2.data()}});
  // the last simulation from another file, on a face of its own array; and a file for no face
  auto a3 = arrayFor(1);
  parameters.template request<Cfg>(
      "second", {{.meshFace = 2, .position = 0}}, {Cfg::NumSimulations - 1}, {{"a", a3.data()}});
  parameters.template request<Cfg>("third", {}, all, {{"a", nullptr}});

  // nothing is read before all have asked
  CHECK(log.opened.empty());
  parameters.evaluate();

  // every file once, and one evaluation for all that ask for the same parameters
  CHECK(log.opened ==
        std::map<std::string, std::size_t>{{"first", 1}, {"second", 1}, {"third", 1}});
  CHECK(log.evaluations == std::map<std::string, std::vector<std::set<std::string>>>{
                               {"first", {{"a", "b"}, {"a", "b", "c"}}}, {"second", {{"a"}}}});

  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    CAPTURE(simulation);
    checkFace<Cfg>(mesh, a0, "first", "a", 3, 0, simulation);
    checkFace<Cfg>(mesh, b0, "first", "b", 3, 0, simulation);
    checkFace<Cfg>(mesh, a0, "first", "a", 0, 1, simulation);
    checkFace<Cfg>(mesh, a1, "first", "a", 1, 0, simulation);
    checkFace<Cfg>(mesh, a1, "", "a", 0, 1, simulation);
    checkFace<Cfg>(mesh, b1, "first", "b", 4, 2, simulation);
    checkFace<Cfg>(mesh, c2, "first", "c", 2, 0, simulation);
    const auto* file = simulation + 1 == Cfg::NumSimulations ? "second" : "";
    checkFace<Cfg>(mesh, a3, file, "a", 2, 0, simulation);
  }

  // the requests are done with
  parameters.evaluate();
  CHECK(log.opened.at("first") == 1);
}
TEST_CASE_TEMPLATE_APPLY(FaultFilesOnce, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_T_H_
