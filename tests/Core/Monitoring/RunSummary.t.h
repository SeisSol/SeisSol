// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Environment.h"
#include "Core/Common/Filesystem.h"
#include "Core/IO/Instance/Point/Csv.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/SystemInfo.h"

#include <cstdlib>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::unit_test {

inline std::string readFile(const std::string& path) {
  const std::ifstream stream(path);
  std::stringstream content;
  content << stream.rdbuf();
  return content.str();
}

TEST_CASE("Run summary statistics" * doctest::test_suite("monitoring")) {
  const auto value = monitoring::toJson(statistics::Summary(std::vector<double>{1.0, 2.0, 6.0}));
  CHECK(value.find("min")->asDouble() == 1.0);
  CHECK(value.find("max")->asDouble() == 6.0);
  CHECK(value.find("mean")->asDouble() == 3.0);
  CHECK(value.find("median")->asDouble() == 2.0);
  CHECK(value.find("sum")->asDouble() == 9.0);
  CHECK(value.find("std") != nullptr);
}

TEST_CASE("Run summary timestamps" * doctest::test_suite("monitoring")) {
  const std::regex iso8601(R"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z)");
  CHECK(std::regex_match(monitoring::utcTimestamp(), iso8601));
}

TEST_CASE("Run summary environment" * doctest::test_suite("monitoring")) {
  setEnvironmentVariable("SEISSOL_SUMMARY_TEST_VARIABLE", "value");
  setEnvironmentVariable("OMPI_MCA_orte_summary_test", "internal");
  setEnvironmentVariable("UNRELATED_SUMMARY_TEST_VARIABLE", "value");
  const auto environment = monitoring::relevantEnvironment();
  REQUIRE(environment.find("SEISSOL_SUMMARY_TEST_VARIABLE") != nullptr);
  CHECK(environment.find("SEISSOL_SUMMARY_TEST_VARIABLE")->asString() == "value");
  CHECK(environment.find("OMPI_MCA_orte_summary_test") == nullptr);
  CHECK(environment.find("UNRELATED_SUMMARY_TEST_VARIABLE") == nullptr);
  unsetEnvironmentVariable("SEISSOL_SUMMARY_TEST_VARIABLE");
  unsetEnvironmentVariable("OMPI_MCA_orte_summary_test");
  unsetEnvironmentVariable("UNRELATED_SUMMARY_TEST_VARIABLE");
}

TEST_CASE("Run summary files" * doctest::test_suite("monitoring")) {
  const std::string prefix = "runsummary-test";
  const std::string runId = "123e4567-e89b-42d3-a456-426614174000";
  const auto summaryPath = prefix + "-summary.json";
  const auto epochPath = prefix + "-epochs.csv";
  std::filesystem::remove(summaryPath);
  std::filesystem::remove(epochPath);

  // a counter whose rate and amount the epoch table gets
  monitoring::Counters counters;
  double work = 0;
  counters.add(monitoring::CounterInfo{.name = "work", .rateName = "workPerSecond"},
               [&] { return monitoring::CounterValue{.amount = work, .time = {}}; });

  monitoring::RunSummary summary;
  summary.setCounters(counters);
  summary["invocation"]["parameterFile"] = "parameters.par";
  CHECK_FALSE(summary.started());
  // nothing is written before the start
  summary.setStage("init.mesh");
  CHECK_FALSE(std::filesystem::exists(summaryPath));

  summary.start(prefix, runId, SystemInfo{});
  REQUIRE(std::filesystem::exists(summaryPath));
  {
    const auto text = readFile(summaryPath);
    // the header comes first, what was there before after it
    CHECK(text.find("\"schema\": \"seissol-run-summary/1\"") < text.find("\"invocation\""));
    CHECK(text.find("\"runId\": \"" + runId + "\"") != std::string::npos);
    CHECK(text.find("\"status\": \"running\"") != std::string::npos);
    CHECK(text.find("\"parameterFile\": \"parameters.par\"") != std::string::npos);
  }
  CHECK(summary.content().find("parallel")->find("ranks")->asDouble() >= 1);
  CHECK(summary.content().find("build")->find("configurations")->size() >= 1);

  summary.setStage("simulation");
  CHECK(readFile(summaryPath).find("\"stage\": \"simulation\"") != std::string::npos);

  monitoring::EpochRecord epoch;
  epoch.timeFrom = 0.0;
  epoch.timeTo = 0.5;
  epoch.wall = statistics::Summary(std::vector<double>{1.0, 3.0});
  const auto first = counters.snapshot(0.0);
  work = 4.0;
  const auto second = counters.snapshot(2.0);
  epoch.counters = counters.reduce(first, second);
  summary.addEpoch(epoch, 2.0);
  epoch.timeFrom = 0.5;
  epoch.timeTo = 1.0;
  epoch.counters = {};
  summary.addEpoch(epoch, 2.0);
  CHECK(summary.content().find("simulation")->find("progress")->asDouble() == 0.5);
  CHECK(summary.content().find("simulation")->find("epochs")->asDouble() == 2);

  summary.finish();
  const auto text = readFile(summaryPath);
  CHECK(text.find("\"status\": \"completed\"") != std::string::npos);
  CHECK(text.find("\"stage\": \"finished\"") != std::string::npos);

  const auto table = io::instance::point::readCsv(epochPath);
  REQUIRE(table.rows.size() == 2);
  CHECK(table.rows[1][table.column("epoch")] == "2");
  CHECK(std::stod(table.rows[1][table.column("timeTo")]) == 1.0);
  CHECK(std::stod(table.rows[0][table.column("wallMax")]) == 3.0);
  CHECK(table.rows[0][table.column("runId")] == runId);
  // the rate and the amount of the counter, summed over the ranks; none where it did not count
  const auto ranks = static_cast<double>(seissol::Mpi::mpi.size());
  CHECK(std::stod(table.rows[0][table.column("work")]) == 4.0 * ranks);
  CHECK(std::stod(table.rows[0][table.column("workPerSecond")]) == 2.0 * ranks);
  CHECK(table.column("workPerSecond") < table.column("work"));
  CHECK(table.rows[1][table.column("work")] == "nan");
  CHECK(table.header.back() == "runId");

  std::filesystem::remove(summaryPath);
  std::filesystem::remove(epochPath);
}

TEST_CASE("Run summary list of files" * doctest::test_suite("monitoring")) {
  const std::string prefix = "runsummary-list-test";
  const std::string runId = "123e4567-e89b-42d3-a456-426614174000";
  const auto summaryPath = prefix + "-summary.json";
  const auto epochPath = prefix + "-epochs.csv";
  const auto rankPath = prefix + "-ranks.csv";
  std::filesystem::remove(epochPath);

  seissol::io::WrittenFiles files;
  monitoring::RunSummary summary;
  summary.setFiles(files);
  summary["invocation"]["parameterFile"] = "parameters.par";
  summary.start(prefix, runId, SystemInfo{});
  // an output lists its files as it begins them
  files.add(prefix + "-energy.csv", "energy");
  monitoring::EpochRecord epoch;
  epoch.timeTo = 0.5;
  summary.addEpoch(epoch, 0.5);
  summary.writeRanks();
  summary["memory"]["atEnd"] = 1.0;
  summary.finish();

  const auto entry = [&](const std::string& path, const std::string& output) {
    const auto format = path.substr(path.rfind('.') + 1);
    return R"({"path":")" + path + R"(","output":")" + output + R"(","format":")" + format + "\"}";
  };
  // (the epochs are collected for some seconds before they are written)
  const auto expected = "[" + entry(summaryPath, "summary") + "," +
                        entry(prefix + "-energy.csv", "energy") + "," + entry(rankPath, "ranks") +
                        "," + entry(epochPath, "epochs") + "]";
  CHECK(files.describe("").dump(-1) == expected);

  // the list is the last member of the file, and does not stay in what the code fills in
  auto text = readFile(summaryPath);
  std::erase_if(text, [](char c) { return c == ' ' || c == '\n'; });
  const auto ending = R"(,"files":)" + expected + "}";
  CHECK(text.ends_with(ending));
  CHECK(text.find(R"("files":)") == text.size() - ending.size() + 1);
  CHECK(summary.content().find("files") == nullptr);

  std::filesystem::remove(summaryPath);
  std::filesystem::remove(epochPath);
  std::filesystem::remove(rankPath);
}

TEST_CASE("Run summary stages" * doctest::test_suite("monitoring")) {
  const std::string prefix = "runsummary-stages-test";
  const std::string runId = "123e4567-e89b-42d3-a456-426614174000";
  const auto rankPath = prefix + "-ranks.csv";

  // a counter given per stage, and one that is not
  monitoring::Counters counters;
  double energy = 0;
  double work = 0;
  counters.add(monitoring::CounterInfo{.name = "energy", .rateName = "power", .perStage = true},
               [&] { return monitoring::CounterValue{.amount = energy, .time = {}}; });
  counters.add(monitoring::CounterInfo{.name = "work", .rateName = "workPerSecond"},
               [&] { return monitoring::CounterValue{.amount = work, .time = {}}; });

  monitoring::RunSummary summary;
  summary.setCounters(counters);
  summary.start(prefix, runId, SystemInfo{});
  energy = 2.0;
  summary.setStage("init.mesh");
  energy = 5.0;
  work = 10.0;
  summary.setStage("simulation");
  energy = 9.0;
  const auto run = summary.writeStages();
  summary.writeRanks();

  const auto ranks = static_cast<double>(seissol::Mpi::mpi.size());
  const auto* stages = summary.content().find("stages");
  REQUIRE(stages != nullptr);
  CHECK(stages->find("init")->find("energy")->asDouble() == 2.0 * ranks);
  CHECK(stages->find("init.mesh")->find("energy")->asDouble() == 3.0 * ranks);
  CHECK(stages->find("simulation")->find("energy")->asDouble() == 4.0 * ranks);
  CHECK(stages->find("simulation")->find("wallTime")->asDouble() >= 0.0);
  CHECK(stages->find("simulation")->find("power") != nullptr);
  // only what is given per stage
  CHECK(stages->find("simulation")->find("work") == nullptr);
  CHECK(run.find("energy")->asDouble() == 9.0 * ranks);

  const auto table = io::instance::point::readCsv(rankPath);
  CHECK(std::stod(table.rows[0][table.column("energy")]) == 9.0);

  std::filesystem::remove(prefix + "-summary.json");
  std::filesystem::remove(rankPath);
}

TEST_CASE("Run summary rank table" * doctest::test_suite("monitoring")) {
  const std::string prefix = "runsummary-ranks-test";
  const std::string runId = "123e4567-e89b-42d3-a456-426614174000";
  const auto rankPath = prefix + "-ranks.csv";
  std::filesystem::remove(prefix + "-summary.json");
  std::filesystem::remove(rankPath);

  monitoring::RunSummary summary;
  summary.start(prefix, runId, SystemInfo{});
  summary.setRankValue("cells", 1.0);
  const auto statistics = summary.overRanks("cellUpdates", 2.0);
  CHECK(statistics.find("min")->asDouble() == 2.0);
  // recording a column again replaces its value, in its place
  summary.setRankValue("cells", 3.0);
  summary.writeRanks();

  const auto table = io::instance::point::readCsv(rankPath);
  REQUIRE(table.header.size() == 6);
  CHECK(table.header[0] == "rank");
  CHECK(table.header[1] == "host");
  CHECK(table.header[2] == "localRank");
  CHECK(table.header[3] == "cells");
  CHECK(table.header[4] == "cellUpdates");
  CHECK(table.header[5] == "runId");
  REQUIRE(table.rows.size() == static_cast<std::size_t>(seissol::Mpi::mpi.size()));
  CHECK(table.rows[0][table.column("rank")] == "0");
  CHECK(std::stod(table.rows[0][table.column("cells")]) == 3.0);
  CHECK(std::stod(table.rows[0][table.column("cellUpdates")]) == 2.0);
  CHECK(table.rows[0][table.column("runId")] == runId);

  std::filesystem::remove(prefix + "-summary.json");
  std::filesystem::remove(rankPath);
}

} // namespace seissol::unit_test
