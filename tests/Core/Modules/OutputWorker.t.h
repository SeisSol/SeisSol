// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Modules/OutputWorker.h"

#include <async/as/Pin.h>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <pthread.h>
#include <thread>
#include <vector>

// the CPU masks are only available on Linux
#ifdef __linux__
#include <sched.h>
#endif

namespace seissol::unit_test {

TEST_CASE("OutputWorker" * doctest::test_suite("modules")) {
  async::as::CpuMask cpus{};
  cpus.getaffinity_np(pthread_self());
  CHECK(OutputWorker::cpuCount(cpus) >= 1);

  std::vector<std::size_t> order;
  std::atomic<bool> otherThread{true};
  const auto mainThread = std::this_thread::get_id();
  {
    OutputWorker worker(cpus, 1);

    // the tasks run one after the other, in the order they were enqueued in, on the thread of the
    // worker
    for (std::size_t i = 0; i < 16; ++i) {
      worker.enqueue([&order, &otherThread, mainThread, i] {
        if (i % 4 == 0) {
          std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        otherThread = otherThread && std::this_thread::get_id() != mainThread;
        order.push_back(i);
      });
    }
    worker.wait();
    REQUIRE(order.size() == 16);
    for (std::size_t i = 0; i < order.size(); ++i) {
      CHECK(order[i] == i);
    }
    CHECK(otherThread);

    // waiting without tasks returns, and the worker takes further tasks after a wait; the ones left
    // when it ends run before
    worker.wait();
    worker.enqueue([&order] { order.push_back(16); });
    worker.enqueue([&order] {
      std::this_thread::sleep_for(std::chrono::milliseconds(2));
      order.push_back(17);
    });
  }
  REQUIRE(order.size() == 18);
  CHECK(order[16] == 16);
  CHECK(order[17] == 17);
}

#if defined(_OPENMP) && defined(__linux__)
TEST_CASE("The OpenMP threads of the OutputWorker run on its CPUs" *
          doctest::test_suite("modules")) {
  // all but the first CPU, where the main thread runs if OpenMP binds its threads (CTest runs this
  // test also with OMP_PROC_BIND set)
  async::as::CpuMask cpus{};
  cpu_set_t all;
  CPU_ZERO(&all);
#pragma omp parallel
  {
    cpu_set_t own;
    CPU_ZERO(&own);
    sched_getaffinity(0, sizeof(own), &own);
#pragma omp critical
    CPU_OR(&all, &all, &own);
  }
  cpus.set = all;
  for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
    if (CPU_ISSET(cpu, &all) != 0 && CPU_COUNT(&all) > 1) {
      CPU_CLR(cpu, &cpus.set);
      break;
    }
  }

  std::atomic<int> threads{0};
  std::atomic<int> elsewhere{0};
  {
    OutputWorker worker(cpus, 2);
    // the team stays there, from one region to the next
    for (int task = 0; task < 3; ++task) {
      worker.enqueue([&] {
#pragma omp parallel
        {
          cpu_set_t own;
          CPU_ZERO(&own);
          sched_getaffinity(0, sizeof(own), &own);
          cpu_set_t outside;
          CPU_OR(&outside, &own, &cpus.set);
          ++threads;
          elsewhere += CPU_EQUAL(&outside, &cpus.set) ? 0 : 1;
        }
      });
    }
  }
  CHECK(threads >= 3);
  CHECK(elsewhere == 0);
}
#endif

} // namespace seissol::unit_test
