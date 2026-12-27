// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_RUNSUMMARY_H_
#define SEISSOL_SRC_CORE_MONITORING_RUNSUMMARY_H_

#include "Core/Common/Json.h"
#include "Core/IO/Instance/Point/Csv.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Numerical/Statistics.h"

#include <chrono>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace seissol {
class SystemInfo;
} // namespace seissol

namespace seissol::io {
class WrittenFiles;
} // namespace seissol::io

namespace seissol::monitoring {

//! @brief What one simulation epoch, from one synchronization point to the next, took.
struct EpochRecord {
  double timeFrom{0};
  double timeTo{0};
  //! the wall time of the epoch, its compute part (advancing the clusters, waiting included) and
  //! its blocking IO, over the ranks (complete on rank 0 only)
  statistics::Summary wall;
  statistics::Summary compute;
  statistics::Summary io;
  //! what the counters of the run counted in the epoch, and their rates, summed over the ranks
  Counters::Totals counters;
  //! the share of the time of the threads they spent in loops, over the ranks
  statistics::Summary threadLoops;
  //! the shares of the time of the device in which it computed, exchanged the halo, and was idle,
  //! over the ranks; only where the device times its work
  bool deviceTimed{false};
  statistics::Summary deviceComputing;
  statistics::Summary deviceExchanges;
  statistics::Summary deviceIdle;
};

/**
 * @brief What a run is, how it went and how long it took, for programs to read.
 *
 * A JSON file next to the output, `<prefix>-summary.json`, which rank 0 writes. It is rewritten as
 * the run moves on: at every stage of the initialization, during the simulation and at the end,
 * each time replacing the file in one step, so that a reader always finds a complete file. A fatal
 * error or a crash on rank 0 marks the run as "failed", a request to stop (SIGTERM, SIGINT, SIGHUP)
 * as "terminated" (see FailureReport.h); with Open MPI's mpirun, a failure on another rank reaches
 * rank 0 as SIGTERM, too. A run that ends without a signal that rank 0 can catch, such as SIGKILL
 * from the out-of-memory killer, leaves the summary of the last stage it reached: its status stays
 * "running"; in each case, its stage says how far it got.
 *
 * A failure on a rank other than 0 does not reach the summary (rank 0 does not learn of it before
 * MPI ends the run), so a fatal error or a crash there leaves a small record of that rank,
 * `<prefix>-rank<N>-failure.json`, with its rank, the run ID, the stage and the error, as in the
 * summary. A request to stop leaves none, as it reaches every rank. Rank 0 leaves none either; its
 * failure is in the summary.
 *
 * Next to the summary, `<prefix>-epochs.csv` holds a row per simulation epoch, which it only
 * counts, with the rate and the amount of every counter of the run, and `<prefix>-ranks.csv` a row
 * per rank, with the values of which the summary gives the statistics.
 *
 * Every rank may fill in content; only rank 0's is written. What the statistics over the ranks
 * give is complete on rank 0 only, which is all that is needed.
 */
class RunSummary {
  public:
  //! @brief The name and version of the format, which a reader checks first.
  static constexpr std::string_view Schema = "seissol-run-summary/1";
  //! @brief The format of a `<prefix>-rank<N>-failure.json` file.
  static constexpr std::string_view RankFailureSchema = "seissol-rank-failure/1";

  /**
   * @brief Starts the summary, in the files next to the output with @p prefix , and writes it.
   *
   * What was filled in before is kept, behind the header; the hosts of the ranks come from
   * @p systemInfo . Collective: gathers the layout of the run over all ranks.
   */
  void start(const std::string& prefix, const std::string& runId, const SystemInfo& systemInfo);

  //! @brief Whether start() was called; until then, nothing is written.
  [[nodiscard]] bool started() const { return started_; }

  /**
   * @brief The counters of the run, whose rates and amounts the epoch table gets.
   *
   * The columns of the table are those of the counters registered when the first epoch ends.
   */
  void setCounters(const Counters& counters) { counters_ = &counters; }

  /**
   * @brief The files of the run, which the summary lists; it adds its own to them.
   */
  void setFiles(io::WrittenFiles& files) { files_ = &files; }

  //! @brief The member @p key of the top level of the summary.
  json::Value& operator[](std::string_view key) { return root_[key]; }

  //! @brief The summary as it stands.
  [[nodiscard]] const json::Value& content() const { return root_; }

  /**
   * @brief Records that the run has reached @p stage , and writes the summary.
   *
   * The counters given per stage (see CounterInfo::perStage) are read here, where the stage before
   * ends.
   */
  void setStage(std::string_view stage);

  /**
   * @brief Ends the last stage, and records what the counters given per stage counted: under
   * stages, for every stage, with its wall time on rank 0, and in the table of the ranks, for the
   * whole run, on the ranks that count them. Collective.
   *
   * Returns what they counted over the whole run, from the start of the summary.
   */
  json::Value writeStages();

  /**
   * @brief Records @p localValue , the value of this rank, in the column @p column of the table of
   * the ranks.
   *
   * Every rank records the same columns; recording one again replaces the value.
   */
  void setRankValue(std::string_view column, double localValue);

  /**
   * @brief The statistics of @p localValue over the ranks, as statisticsOverRanks() gives them,
   * with @p localValue recorded in the column @p column of the table of the ranks. Collective.
   */
  json::Value overRanks(std::string_view column, double localValue);

  /**
   * @brief Writes the table of the ranks, from rank 0. Collective.
   *
   * A row per rank, with its host and its rank on the node, and a column per value recorded, in
   * the order rank 0 recorded them first; a value a rank did not record is written as nan.
   */
  void writeRanks();

  /**
   * @brief Records a simulation epoch: a row of the epoch table, and the progress in the summary.
   *
   * Both are written out every so often rather than after every epoch, which can be frequent; a
   * stage, finish() and flush() write everything out.
   */
  void addEpoch(const EpochRecord& epoch, double endTime);

  //! @brief Records that the run has ended as planned, and writes everything out.
  void finish();

  //! @brief Writes out the summary and the epoch rows not written yet, from rank 0.
  void flush();

  //! @brief Where the summary is written.
  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  void writeSummary();
  //! @brief Adds the file @p path of the output @p output to the files of the run, if they are
  //! known.
  void addFile(const std::string& path, const char* output);
  //! @brief Keeps the per-rank failure report of a rank that does not write the summary current.
  void updateRankFailureReport();

  //! @brief Lays out the epoch table, once the counters are known.
  void startEpochTable();

  std::string path_;
  std::string epochPath_;
  std::string rankPath_;
  std::string rankFailurePath_;
  std::string runId_;
  //! the hosts of the ranks, on rank 0
  std::vector<std::string> hostNames_;
  json::Value root_;
  bool started_{false};
  bool completed_{false};
  std::size_t epochCount_{0};
  std::optional<io::instance::point::Csv> epochs_;
  const Counters* counters_{nullptr};
  io::WrittenFiles* files_{nullptr};
  //! the counters that the epoch table has columns for
  std::size_t epochCounters_{0};
  std::chrono::steady_clock::time_point lastFlush_;
  std::vector<std::pair<std::string, double>> rankValues_;

  //! @brief The stages, each with the counters when it began.
  struct Stage {
    std::string name;
    Counters::Snapshot counters;
  };
  std::vector<Stage> stages_;
  std::chrono::steady_clock::time_point origin_;

  //! @brief Reads the counters, if there are any, at the beginning of the stage @p name .
  void beginStage(std::string_view name);

  //! @brief The counters given per stage, from @p totals , with the wall time @p wallTime .
  [[nodiscard]] json::Value stageCounters(const Counters::Totals& totals, double wallTime) const;
};

/**
 * @brief The minimum, maximum, mean, median, standard deviation and sum of @p summary.
 *
 * As statistics::parallelSummary produces it: complete on rank 0 only.
 */
json::Value toJson(const statistics::Summary& summary);

/**
 * @brief The statistics over all ranks of @p localValue , as toJson() writes them.
 *
 * Collective; complete on rank 0 only.
 */
json::Value statisticsOverRanks(double localValue);

/**
 * @brief What the executable is: its version and commit, the architectures and compiler it was
 * built for and with, and the configurations it holds.
 */
json::Value buildInformation();

/**
 * @brief The current time, in UTC, as ISO 8601 (2026-10-16T12:34:56Z).
 */
std::string utcTimestamp();

/**
 * @brief The environment variables that steer a run of SeisSol, by name.
 *
 * Those of SeisSol itself and of the libraries and runtimes it runs on (OpenMP, MPI, ASYNC, the
 * device runtimes, the job scheduler); not the whole environment, which can hold anything.
 */
json::Value relevantEnvironment();

} // namespace seissol::monitoring

#endif // SEISSOL_SRC_CORE_MONITORING_RUNSUMMARY_H_
