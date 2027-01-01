// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Parallel/Pin.h"

#include <async/as/Pin.h>
#include <initializer_list>
#include <optional>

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

#ifdef __linux__
inline async::as::CpuMask maskOf(std::initializer_list<int> cpus) {
  async::as::CpuMask cpuMask{};
  CPU_ZERO(&cpuMask.set);
  for (const int cpu : cpus) {
    CPU_SET(cpu, &cpuMask.set);
  }
  return cpuMask;
}

TEST_CASE("First CPU of a mask" * doctest::test_suite("parallel")) {
  using namespace seissol::parallel;

  CHECK(Pinning::firstCpu(maskOf({})) == std::nullopt);
  CHECK(Pinning::firstCpu(maskOf({0})) == std::optional<int>(0));
  CHECK(Pinning::firstCpu(maskOf({1})) == std::optional<int>(1));
  // ids above the number of CPUs in the mask, such as the last cores of a node
  CHECK(Pinning::firstCpu(maskOf({47})) == std::optional<int>(47));
  CHECK(Pinning::firstCpu(maskOf({46, 47})) == std::optional<int>(46));
  CHECK(Pinning::firstCpu(maskOf({3, 2})) == std::optional<int>(2));
  CHECK(Pinning::firstCpu(maskOf({CPU_SETSIZE - 1})) == std::optional<int>(CPU_SETSIZE - 1));
}

TEST_CASE("CPUs for a team besides that of the main thread" * doctest::test_suite("parallel")) {
  using Cpus = std::initializer_list<int>;
  const auto teamCpus = [](Cpus workers, Cpus freeCpus, Cpus mainThread) {
    return parallel::Pinning::teamCpus(maskOf(workers), maskOf(freeCpus), maskOf(mainThread));
  };
  const auto same = [](const async::as::CpuMask& mask, Cpus cpus) {
    const auto expected = maskOf(cpus);
    return CPU_EQUAL(&mask.set, &expected.set) != 0;
  };
  // as many free CPUs as workers: these alone
  CHECK(same(teamCpus({0, 1, 2}, {3, 4, 5}, {0}), {3, 4, 5}));
  CHECK(same(teamCpus({0, 1, 2}, {3, 4, 5, 6}, {0}), {3, 4, 5, 6}));
  // fewer: also those of the workers, but not that of the main thread
  CHECK(same(teamCpus({0, 1, 2}, {3, 4}, {0}), {1, 2, 3, 4}));
  CHECK(same(teamCpus({0, 1, 2}, {}, {0}), {1, 2}));
  CHECK(same(teamCpus({0}, {}, {0}), {}));
  // no thread bound: the workers may run on all CPUs, and the main thread as well
  CHECK(same(teamCpus({0, 1, 2}, {}, {0, 1, 2}), {}));
}
#endif // __linux__

} // namespace seissol::unit_test
