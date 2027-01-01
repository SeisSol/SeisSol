// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Parallel/Pin.h"

#include <async/as/Pin.h>
#include <cstddef>
#include <initializer_list>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

#ifdef __linux__
#include <sched.h>
#endif

namespace seissol::unit_test {

TEST_CASE("Online Mask Parsing" * doctest::test_suite("parallel")) {
  using namespace seissol::parallel;
  SUBCASE("Single") {
    const std::string mask = "1";
    auto is = Pinning::parseOnlineCpuMask(mask, 3);
    auto should = std::deque<bool>{false, true, false};
    CHECK(is == should);
  }

  SUBCASE("Range") {
    const std::string mask = "1-2";
    auto is = Pinning::parseOnlineCpuMask(mask, 3);
    auto should = std::deque<bool>{false, true, true};
    CHECK(is == should);
  }

  SUBCASE("Two single") {
    const std::string mask = "0,3";
    auto is = Pinning::parseOnlineCpuMask(mask, 4);
    auto should = std::deque<bool>{true, false, false, true};
    CHECK(is == should);
  }

  SUBCASE("Two ranges") {
    const std::string mask = "0-1,3-4";
    auto is = Pinning::parseOnlineCpuMask(mask, 5);
    auto should = std::deque<bool>{true, true, false, true, true};
    CHECK(is == should);
  }

  SUBCASE("Single and range") {
    const std::string mask = "0,3-4";
    auto is = Pinning::parseOnlineCpuMask(mask, 5);
    auto should = std::deque<bool>{true, false, false, true, true};
    CHECK(is == should);
  }
}

TEST_CASE("Free CPUs of the processes of a node" * doctest::test_suite("parallel")) {
  using namespace seissol::parallel;
  using Cpus = std::vector<int>;

  const auto range = [](int first, int last) {
    Cpus cpus(last - first + 1);
    std::iota(cpus.begin(), cpus.end(), first);
    return cpus;
  };
  // the hardware threads of core i of n are the CPUs i, i + n, ...
  const auto makeNode = [&](std::vector<Cpus> workers, int domains, int cores, int threads = 1) {
    NodeCpus node;
    for (int cpu = 0; cpu < cores * threads; ++cpu) {
      node.core.push_back(cpu % cores);
      node.domain.push_back(cpu % cores * domains / cores);
    }
    node.allowed.resize(workers.size(), range(0, cores * threads - 1));
    node.workers = std::move(workers);
    return node;
  };

  SUBCASE("Several processes per domain") {
    const auto node =
        makeNode({range(0, 33), range(36, 69), range(72, 105), range(108, 141)}, 2, 144);
    CHECK(Pinning::shareFreeCpus(node) ==
          std::vector<Cpus>{{34, 35}, {70, 71}, {106, 107}, {142, 143}});
  }

  SUBCASE("The free CPUs in one place") {
    const auto node = makeNode({range(0, 2), range(3, 5)}, 1, 12);
    CHECK(Pinning::shareFreeCpus(node) == std::vector<Cpus>{{6, 7, 8}, {9, 10, 11}});
  }

  SUBCASE("In the order of the workers") {
    const auto node = makeNode({range(4, 6), range(0, 2)}, 1, 8);
    CHECK(Pinning::shareFreeCpus(node) == std::vector<Cpus>{{7}, {3}});
  }

  SUBCASE("One process") {
    CHECK(Pinning::shareFreeCpus(makeNode({range(0, 5)}, 1, 8)) == std::vector<Cpus>{{6, 7}});
    // the free CPUs of a domain without a worker stay free
    CHECK(Pinning::shareFreeCpus(makeNode({range(0, 2)}, 2, 8)) == std::vector<Cpus>{{3}});
    CHECK(Pinning::shareFreeCpus(makeNode({{0, 1, 2, 4, 5, 6}}, 2, 8)) ==
          std::vector<Cpus>{{3, 7}});
  }

  SUBCASE("Hardware threads") {
    // first the cores without a worker, as a whole; then the other threads of the workers' cores
    CHECK(Pinning::shareFreeCpus(makeNode({range(0, 2), range(4, 6)}, 1, 8, 2)) ==
          std::vector<Cpus>{{3, 11, 8, 9, 10}, {7, 15, 12, 13, 14}});
    CHECK(Pinning::shareFreeCpus(makeNode({{0, 5}, {1, 6}}, 1, 5, 2)) ==
          std::vector<Cpus>{{2, 7}, {3, 8, 4, 9}});
    // one core without a worker for both
    CHECK(Pinning::shareFreeCpus(makeNode({{0, 3}, {1, 4}}, 1, 3, 2)) ==
          std::vector<Cpus>{{2}, {5}});
  }

  SUBCASE("CPUs a process may not run on") {
    // cores 0 and 8 are for the operating system
    auto node = makeNode({range(1, 3), range(9, 11)}, 1, 16);
    auto allowed = range(1, 7);
    const auto second = range(9, 15);
    allowed.insert(allowed.end(), second.begin(), second.end());
    node.allowed = {allowed, allowed};
    CHECK(Pinning::shareFreeCpus(node) == std::vector<Cpus>{range(4, 7), range(12, 15)});

    // each process has CPUs of its own
    node.allowed = {range(0, 7), range(8, 15)};
    CHECK(Pinning::shareFreeCpus(node) == std::vector<Cpus>{{0, 4, 5, 6, 7}, {8, 12, 13, 14, 15}});

    node.allowed = {range(1, 3), range(9, 15)};
    CHECK(Pinning::shareFreeCpus(node) == std::vector<Cpus>{{}, range(12, 15)});
  }

  SUBCASE("Fewer CPUs than processes") {
    CHECK(Pinning::shareFreeCpus(makeNode({{0}, {1}, {2}, {3}}, 1, 6)) ==
          std::vector<Cpus>{{4}, {4}, {5}, {5}});
    CHECK(Pinning::shareFreeCpus(makeNode({range(0, 3), range(4, 7)}, 1, 8)) ==
          std::vector<Cpus>{{}, {}});
  }
}

TEST_CASE("CPUs for the threads that work now and then" * doctest::test_suite("parallel")) {
  using seissol::parallel::Pinning;
  using Cpus = std::vector<int>;
  // those without an OpenMP worker, but not that of the communication thread
  CHECK(Pinning::backgroundCpus({0, 1, 2}, {3, 4, 5}, true, {0}) == Cpus{4, 5});
  CHECK(Pinning::backgroundCpus({0, 1, 2}, {3, 4, 5}, false, {0}) == Cpus{3, 4, 5});
  // none left: with the workers, but not with the main thread
  CHECK(Pinning::backgroundCpus({0, 1, 2}, {3}, true, {0}) == Cpus{1, 2});
  CHECK(Pinning::backgroundCpus({0, 1, 2}, {}, false, {0}) == Cpus{1, 2});
  CHECK(Pinning::backgroundCpus({0}, {}, false, {0}).empty());
  // the main thread may run on all CPUs, and moves out of the way itself
  CHECK(Pinning::backgroundCpus({0, 1, 2}, {}, false, {0, 1, 2}).empty());
}

TEST_CASE("CPUs for a team besides that of the main thread" * doctest::test_suite("parallel")) {
  using seissol::parallel::Pinning;
  using Cpus = std::vector<int>;
  // as many free CPUs as workers: these alone, without the one of the communication thread
  CHECK(Pinning::teamCpus({0, 1, 2}, {3, 4, 5, 6}, true, {0}) == Cpus{4, 5, 6});
  CHECK(Pinning::teamCpus({0, 1, 2}, {3, 4, 5}, false, {0}) == Cpus{3, 4, 5});
  // fewer: also those of the workers, but not that of the main thread
  CHECK(Pinning::teamCpus({0, 1, 2}, {3, 4}, true, {0}) == Cpus{4, 1, 2});
  CHECK(Pinning::teamCpus({0, 1, 2}, {3}, true, {0}) == Cpus{1, 2});
  CHECK(Pinning::teamCpus({0, 1, 2}, {}, false, {0}) == Cpus{1, 2});
  CHECK(Pinning::teamCpus({0}, {1}, true, {0}).empty());
  // no thread bound: the workers may run on all CPUs, and the main thread as well
  CHECK(Pinning::teamCpus({0, 1, 2}, {}, false, {0, 1, 2}).empty());
}

TEST_CASE("CPUs for the thread that collects the output of a node" *
          doctest::test_suite("parallel")) {
  using seissol::parallel::Pinning;
  using Cpus = std::vector<int>;
  // those of the other processes, but not where their communication threads run
  const std::vector<Cpus> shares{{34, 35}, {70, 71}, {106, 107}, {142, 143}};
  CHECK(Pinning::collectorCpus(shares, 3, true) == Cpus{35, 71, 107});
  CHECK(Pinning::collectorCpus(shares, 0, true) == Cpus{71, 107, 143});
  CHECK(Pinning::collectorCpus(shares, 3, false) == Cpus{34, 35, 70, 71, 106, 107});
  // none left: one CPU per process, or one process per node
  CHECK(Pinning::collectorCpus({{6}, {7}}, 1, true).empty());
  CHECK(Pinning::collectorCpus({{6, 7}}, 0, true).empty());
  CHECK(Pinning::collectorCpus({{}, {}}, 1, true).empty());
  // CPUs that several processes share
  CHECK(Pinning::collectorCpus({{7}, {7}}, 1, false).empty());
  CHECK(Pinning::collectorCpus({{6, 7}, {8, 7}}, 1, true).empty());
}

#ifdef __linux__
TEST_CASE("First CPU of a mask" * doctest::test_suite("parallel")) {
  using namespace seissol::parallel;
  const auto maskOf = [](std::initializer_list<int> cpus) {
    async::as::CpuMask cpuMask{};
    CPU_ZERO(&cpuMask.set);
    for (const int cpu : cpus) {
      CPU_SET(cpu, &cpuMask.set);
    }
    return cpuMask;
  };

  CHECK(Pinning::firstCpu(maskOf({})) == std::nullopt);
  CHECK(Pinning::firstCpu(maskOf({0})) == std::optional<int>(0));
  CHECK(Pinning::firstCpu(maskOf({1})) == std::optional<int>(1));
  // ids above the number of CPUs in the mask, such as the last cores of a node
  CHECK(Pinning::firstCpu(maskOf({47})) == std::optional<int>(47));
  CHECK(Pinning::firstCpu(maskOf({46, 47})) == std::optional<int>(46));
  CHECK(Pinning::firstCpu(maskOf({3, 2})) == std::optional<int>(2));
  CHECK(Pinning::firstCpu(maskOf({CPU_SETSIZE - 1})) == std::optional<int>(CPU_SETSIZE - 1));
}
#endif // __linux__

} // namespace seissol::unit_test
