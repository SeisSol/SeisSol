// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/TimeStepping/Halo/HaloTransport.h"
#include "Core/TimeStepping/Halo/TaskHaloTransport.h"

#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <thread>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef SEISSOL_HOST_TASK_GRAPH

namespace seissol::unit_test {
using namespace seissol::solver;
using parallel::runtime::HostAccess;
using parallel::runtime::HostRuntime;
using parallel::runtime::HostScheduling;

namespace taskhalotransport {

/**
 * A transport whose sends and receives complete after a given number of tests each, and which
 * records what it has seen of the data whenever it started a send.
 */
class SlowTransport : public HaloTransport {
  public:
  explicit SlowTransport(const std::atomic<int>& data) : data_(data) {}

  void startSend() override {
    REQUIRE_FALSE(sending);
    sending = true;
    sendTests_ = 0;
    dataAtSends.push_back(data_.load());
  }
  bool testSend() override {
    if (sending && ++sendTests_ > Latency) {
      sending = false;
      ++completedSends;
    }
    return !sending;
  }
  void startReceive() override {
    REQUIRE_FALSE(receiving);
    if (onReceive) {
      onReceive();
    }
    receiving = true;
    receiveTests_ = 0;
  }
  bool testReceive() override {
    if (receiving && ++receiveTests_ > Latency) {
      receiving = false;
      ++completedReceives;
    }
    return !receiving;
  }

  static constexpr int Latency = 50;
  bool sending{false};
  bool receiving{false};
  std::atomic<int> completedSends{0};
  std::atomic<int> completedReceives{0};
  std::vector<int> dataAtSends;
  std::function<void()> onReceive;

  private:
  const std::atomic<int>& data_;
  int sendTests_{0};
  int receiveTests_{0};
};

/**
 * Lets all host runtimes schedule in a task graph for the scope of a test.
 */
struct TaskGraphScope {
  TaskGraphScope() { HostRuntime::setScheduling(HostScheduling::TaskGraph, 32); }
  ~TaskGraphScope() { HostRuntime::setScheduling(HostScheduling::Static, 32); }
  TaskGraphScope(const TaskGraphScope&) = delete;
  TaskGraphScope(TaskGraphScope&&) = delete;
  TaskGraphScope& operator=(const TaskGraphScope&) = delete;
  TaskGraphScope& operator=(TaskGraphScope&&) = delete;
};

/// the main thread keeps the exchanges going between the tasks it takes
inline void awaitExchanges(TaskHaloEngine& engine) {
  while (engine.outstanding() > 0) {
    engine.poll();
#pragma omp taskyield
  }
}

/**
 * Where the OpenMP runtime may wait for a task of an exchange where it gets created, a thread of
 * its own polls the exchanges, as the communication thread does.
 */
class PollingThread {
  public:
  PollingThread(TaskHaloEngine& engine, const std::atomic<bool>& created)
      : thread_([&engine, &created] {
          while (!created.load() || engine.outstanding() > 0) {
            engine.poll();
          }
        }) {}
  ~PollingThread() { thread_.join(); }
  PollingThread(const PollingThread&) = delete;
  PollingThread(PollingThread&&) = delete;
  PollingThread& operator=(const PollingThread&) = delete;
  PollingThread& operator=(PollingThread&&) = delete;

  private:
  std::thread thread_;
};

/// The parallel regions in its scope have a single thread.
class SingleThreadScope {
  public:
  SingleThreadScope() : threads_(omp_get_max_threads()) { omp_set_num_threads(1); }
  ~SingleThreadScope() { omp_set_num_threads(threads_); }
  SingleThreadScope(const SingleThreadScope&) = delete;
  SingleThreadScope(SingleThreadScope&&) = delete;
  SingleThreadScope& operator=(const SingleThreadScope&) = delete;
  SingleThreadScope& operator=(SingleThreadScope&&) = delete;

  private:
  int threads_;
};

} // namespace taskhalotransport

TEST_CASE("In a task graph, the halo exchange orders itself with the work on the layers" *
          doctest::test_suite("solver")) {
  using namespace taskhalotransport;
  const TaskGraphScope scope;

  // the copy layer reads the ghost layer in its corrections; the ghost cluster sends the copy layer
  HostRuntime copy;
  HostRuntime ghost;
  copy.observe(ghost);
  ghost.observe(copy);

  std::atomic<int> copyData{0};
  TaskHaloEngine engine;
  auto slow = std::make_unique<SlowTransport>(copyData);
  auto* transport = slow.get();
  TaskHaloTransport tasks(std::move(slow), engine);
  tasks.setHostTokens(ghost.neighborTokens(), ghost.sharedToken());
  CHECK(tasks.streamOrdered());

  std::atomic<int> receivedWhenCorrected{-1};
  std::atomic<int> sentWhenOverwritten{-1};
  std::atomic<bool> created{false};
  std::optional<PollingThread> polling;
  if (!HostRuntime::detachedTasksNeverBlock()) {
    polling.emplace(engine, created);
  }
  HostRuntime::epoch([&] {
    // the copy layer gets written slowly; the send has to wait for it
    copy.action({.readsNeighbors = false, .writesShared = true}, [&] {
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
      copyData = 1;
    });
    tasks.startSend();
    CHECK(tasks.testSend());

    // the correction reads the ghost layer, which has to be there by then
    tasks.startReceive();
    CHECK(tasks.testReceive());
    copy.action({.readsNeighbors = true, .writesShared = false},
                [&] { receivedWhenCorrected = transport->completedReceives.load(); });

    // overwriting the copy layer waits until it has been sent
    copy.action({.readsNeighbors = false, .writesShared = true}, [&] {
      sentWhenOverwritten = transport->completedSends.load();
      copyData = 2;
    });

    created = true;
    if (!polling.has_value()) {
      awaitExchanges(engine);
    }
  });
  polling.reset();

  CHECK(transport->dataAtSends == std::vector<int>{1});
  CHECK(receivedWhenCorrected == 1);
  CHECK(sentWhenOverwritten == 1);
  CHECK(engine.outstanding() == 0);
}

TEST_CASE("In a task graph, one halo exchange waits for the copy layers of all configurations" *
          doctest::test_suite("solver")) {
  using namespace taskhalotransport;
  const TaskGraphScope scope;

  // two copy layers which one ghost cluster exchanges together; the first one is slow to get
  // written, the second one is slow to read the ghost layers
  constexpr std::size_t CopyCount = 2;
  std::array<HostRuntime, CopyCount> copies;
  HostRuntime ghost;
  for (auto& copy : copies) {
    copy.observe(ghost);
    ghost.observe(copy);
  }

  std::atomic<int> copyData{0};
  TaskHaloEngine engine;
  auto slow = std::make_unique<SlowTransport>(copyData);
  auto* transport = slow.get();
  TaskHaloTransport tasks(std::move(slow), engine);
  tasks.setHostTokens(ghost.neighborTokens(), ghost.sharedToken());

  std::atomic<int> readers{0};
  std::atomic<int> readersAtReceive{-1};
  transport->onReceive = [&] { readersAtReceive = readers.load(); };
  std::array<std::atomic<int>, CopyCount> receivedWhenCorrected{-1, -1};
  std::array<std::atomic<int>, CopyCount> sentWhenOverwritten{-1, -1};
  std::atomic<bool> created{false};
  std::optional<PollingThread> polling;
  if (!HostRuntime::detachedTasksNeverBlock()) {
    polling.emplace(engine, created);
  }
  HostRuntime::epoch([&] {
    for (std::size_t i = 0; i < CopyCount; ++i) {
      copies[i].action({.readsNeighbors = false, .writesShared = true}, [&, i] {
        std::this_thread::sleep_for(std::chrono::milliseconds(i == 0 ? 20 : 0));
        ++copyData;
      });
    }
    tasks.startSend();
    CHECK(tasks.testSend());
    tasks.startReceive();
    CHECK(tasks.testReceive());
    for (std::size_t i = 0; i < CopyCount; ++i) {
      copies[i].action({.readsNeighbors = true, .writesShared = false}, [&, i] {
        receivedWhenCorrected[i] = transport->completedReceives.load();
        std::this_thread::sleep_for(std::chrono::milliseconds(i == 0 ? 0 : 20));
        ++readers;
      });
      copies[i].action({.readsNeighbors = false, .writesShared = true}, [&, i] {
        sentWhenOverwritten[i] = transport->completedSends.load();
        ++copyData;
      });
    }
    // the next exchange overwrites what both layers read, and sends what both have written since
    tasks.startSend();
    tasks.startReceive();

    created = true;
    if (!polling.has_value()) {
      awaitExchanges(engine);
    }
  });
  polling.reset();

  CHECK(transport->dataAtSends == std::vector<int>{2, 4});
  CHECK(readersAtReceive == 2);
  for (std::size_t i = 0; i < CopyCount; ++i) {
    CAPTURE(i);
    CHECK(receivedWhenCorrected[i] == 1);
    CHECK(sentWhenOverwritten[i] == 1);
  }
  CHECK(engine.outstanding() == 0);
}

TEST_CASE("In a task graph of a single thread, the halo exchange goes on from epoch to epoch" *
          doctest::test_suite("solver")) {
  using namespace taskhalotransport;
  if (!HostRuntime::detachedTasksInSingleThread()) {
    // a run falls back to the static schedule then (see TimeManager::setUpHostScheduling)
    MESSAGE("this OpenMP runtime fails with detached tasks in a single thread; not tested");
    return;
  }
  const TaskGraphScope scope;
  // as a run with one thread per process: the epochs are parallel regions of a single thread
  const SingleThreadScope singleThread;

  HostRuntime copy;
  HostRuntime ghost;
  copy.observe(ghost);
  ghost.observe(copy);

  std::atomic<int> copyData{0};
  TaskHaloEngine engine;
  auto slow = std::make_unique<SlowTransport>(copyData);
  auto* transport = slow.get();
  TaskHaloTransport tasks(std::move(slow), engine);
  tasks.setHostTokens(ghost.neighborTokens(), ghost.sharedToken());

  // the second epoch starts a parallel region after one whose exchanges had detached tasks
  for (int epoch = 1; epoch <= 2; ++epoch) {
    CAPTURE(epoch);
    std::atomic<int> receivedWhenCorrected{-1};
    std::atomic<bool> created{false};
    std::optional<PollingThread> polling;
    if (!HostRuntime::detachedTasksNeverBlock()) {
      polling.emplace(engine, created);
    }
    HostRuntime::epoch([&] {
      copy.action({.readsNeighbors = false, .writesShared = true}, [&] { copyData = epoch; });
      tasks.startSend();
      CHECK(tasks.testSend());
      tasks.startReceive();
      CHECK(tasks.testReceive());
      copy.action({.readsNeighbors = true, .writesShared = false},
                  [&] { receivedWhenCorrected = transport->completedReceives.load(); });
      created = true;
      if (!polling.has_value()) {
        awaitExchanges(engine);
      }
    });
    polling.reset();

    CHECK(transport->dataAtSends.back() == epoch);
    CHECK(receivedWhenCorrected == epoch);
    CHECK(transport->completedSends == epoch);
    CHECK(engine.outstanding() == 0);
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_HOST_TASK_GRAPH
