// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_MODULE_WRITERMODULE_H_
#define SEISSOL_SRC_CORE_IO_WRITER_MODULE_WRITERMODULE_H_

#include "AsyncWriter.h"
#include "BufferRegistry.h"
#include "Core/IO/OutputContext.h"
#include "Core/Memory/HostData.h"
#include "Core/Modules/Module.h"
#include "Core/Parallel/Pin.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace seissol::io::writer::module {

/**
 * @brief The number of outputs a run at @p startTime has behind it, i.e. the counter its first
 * output should carry.
 *
 * Outputs are numbered from zero and happen every @p interval, and at the @p extraTimes between,
 * so a run resuming from a checkpoint has to pick up where the previous one stopped instead of
 * starting over and overwriting its files. The comparison is made with a tolerance, since a
 * checkpoint time that should sit exactly on an output can arrive a rounding error below it.
 */
inline std::size_t
    outputCountBefore(double startTime, double interval, std::vector<double> extraTimes = {}) {
  if (!(startTime > 0) || !(interval > 0)) {
    return 0;
  }
  constexpr double Tolerance = 1e-9;
  // the number of intervals up to a time
  const auto intervals = [interval](double time) {
    const auto elapsed = time / interval;
    return std::floor(elapsed + Tolerance * std::max(1.0, elapsed));
  };
  // the output at startTime itself has already happened, hence the + 1
  auto count = static_cast<std::size_t>(intervals(startTime)) + 1;

  // an extra time makes no output of its own where it coincides with one of the interval, or with
  // another extra time
  std::ranges::sort(extraTimes);
  double last = 0;
  for (const auto time : extraTimes) {
    const auto slack = Tolerance * time;
    if (time > startTime + slack) {
      break;
    }
    const auto passed = intervals(time);
    const auto sinceInterval = passed > 0 ? time - passed * interval : time;
    if (time - last > slack && sinceInterval > slack) {
      ++count;
      last = time;
    }
  }
  return count;
}

/// An output of a run at its synchronization points: it asks the ScheduledWriter for the plan of a
/// write, and hands plan and data to ASYNC, once the write before is done. OutputManager makes one
/// for every output.
class WriterModule : public seissol::Module, private AsyncWriterModule, private BufferAllocator {
  public:
  WriterModule(std::string prefix, ScheduledWriter settings, OutputContext context);
  /// Joins the dispatcher of ASYNC and registers for the hooks. Collective, and only before the
  /// simulation starts.
  void startup();
  void simulationStart(std::optional<double> checkpointTime) override;
  void captureSyncPoint(double time) override;
  void processSyncPoint(double time) override;
  void simulationEnd() override;
  void shutdown() override;
  [[nodiscard]] initializer::HostData hostData() const override { return settings_.hostData; }
  /// The plans and data of the writes come from the host copies of the data and what the capture
  /// of the output takes; ASYNC is called from one thread at a time.
  [[nodiscard]] bool processesAsynchronously() const override { return true; }

  private:
  void setUp() override;

  //! The place of the next call among the writes of all outputs (see AsyncWriterExec::ticket).
  std::uint64_t nextTicket();

  // BufferAllocator, forwarding to ASYNC
  int addBuffer(const void* pointer, std::size_t size) override;
  void resizeBuffer(int id, const void* pointer, std::size_t size) override;
  void* managedBuffer(int id) override;
  [[nodiscard]] bool collective() const override;
  void agreeOnAny(std::vector<int>& flags) override;

  int rank_;
  std::string prefix_;
  unsigned planId_{std::numeric_limits<unsigned>::max()};
  AsyncWriter executor_;
  BufferRegistry registry_{*this};
  ScheduledWriter settings_;
  double lastWrite_{-1};
  std::size_t writeCount_{0};
  //! Whether the run continues one that stopped at a checkpoint.
  bool resumed_{false};
  OutputContext context_;
};

} // namespace seissol::io::writer::module

#endif // SEISSOL_SRC_CORE_IO_WRITER_MODULE_WRITERMODULE_H_
