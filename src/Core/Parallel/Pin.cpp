// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Lukas Krenz

#include "Pin.h"

#include "Core/Common/IntegerMaskParser.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <async/as/Pin.h>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iterator>
#include <map>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

// the CPU masks (cf. async::as::CpuMask) are only available on Linux
#ifdef __linux__
#include <sched.h>
#include <sys/sysinfo.h>
#ifdef USE_NUMA_AWARE_PINNING
#include "numa.h"
#endif // USE_NUMA_AWARE_PINNING
#endif // __linux__

namespace seissol::parallel {

using namespace async::as;

#ifdef __linux__
namespace {

std::vector<int> cpusOf(const cpu_set_t& set) {
  std::vector<int> cpus;
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    if (CPU_ISSET(cpu, &set) != 0) {
      cpus.push_back(cpu);
    }
  }
  return cpus;
}

CpuMask maskOf(const std::vector<int>& cpus) {
  CpuMask mask{};
  CPU_ZERO(&mask.set);
  for (const auto cpu : cpus) {
    CPU_SET(cpu, &mask.set);
  }
  return mask;
}

/**
 * The CPUs the calling thread may run on.
 */
std::vector<int> cpusOfThisThread() {
  cpu_set_t set;
  CPU_ZERO(&set);
  sched_getaffinity(0, sizeof(cpu_set_t), &set);
  return cpusOf(set);
}

/**
 * The CPUs the operating system lets this process run on: of all online ones, those that are left
 * when a thread asks for all of them.
 */
cpu_set_t allowedCpus(const cpu_set_t& online) {
  cpu_set_t allowed = online;
  std::thread([&] {
    if (sched_setaffinity(0, sizeof(cpu_set_t), &online) != 0 ||
        sched_getaffinity(0, sizeof(cpu_set_t), &allowed) != 0) {
      allowed = online;
    }
  }).join();
  return allowed;
}

/**
 * Those of the CPUs that the operating system lets this process run on.
 */
std::vector<int> allowedOf(std::vector<int> cpus, const cpu_set_t& online) {
  const auto allowedMask = allowedCpus(online);
  std::erase_if(cpus, [&](int cpu) { return CPU_ISSET(cpu, &allowedMask) == 0; });
  return cpus;
}

/**
 * Per CPU: the first hardware thread of its core.
 */
std::vector<int> firstThreadsOfCores() {
  std::vector<int> cores(get_nprocs_conf());
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    // a list as for the online CPUs (none for an offline CPU)
    std::ifstream file("/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                       "/topology/thread_siblings_list");
    int first = cpu;
    cores[cpu] = file >> first ? first : cpu;
  }
  return cores;
}

} // namespace
#endif // __linux__

std::deque<bool> Pinning::parseOnlineCpuMask(std::string s, unsigned numberOfConfiguredCpus) {
  std::deque<bool> onlineMask(numberOfConfiguredCpus, false);

  // The file has the format e.g. 0-1,12-59
  // Possibly also on some systems 0,12
  // or just one range 0-7

  // Step 1: Split into tokens
  // E.g. 0-1, 12-59 into t1=0-1, t2=12-59
  std::vector<std::string> tokens;
  size_t pos = 0;
  std::string token;
  while ((pos = s.find(',')) != std::string::npos) {
    token = s.substr(0, pos);
    s.erase(0, pos + 1);
    tokens.push_back(token);
  }
  tokens.push_back(s);

  // Step 2: Set mask for each token
  for (auto& t : tokens) {
    pos = t.find('-');
    int beginRange = 0;
    int endRange = 0;
    if (pos == std::string::npos) {
      beginRange = std::stoi(t);
      endRange = beginRange;
    } else {
      beginRange = std::stoi(t.substr(0, pos));
      t.erase(0, pos + 1);
      endRange = std::stoi(t);
    }

    for (int cpu = beginRange; cpu <= endRange; ++cpu) {
      onlineMask[cpu] = true;
    }
  }
  return onlineMask;
}

CpuMask seissol::parallel::Pinning::computeOnlineCpuMask() {
#ifdef __linux__
  CPU_ZERO(&onlineMask_.set);
  std::deque<bool> mask;

  const std::string onlineFilePath = "/sys/devices/system/cpu/online";
  const std::ifstream file(onlineFilePath);

  if (file.good()) {
    std::stringstream buffer;
    buffer << file.rdbuf();
    mask = parseOnlineCpuMask(buffer.str(), get_nprocs_conf());

  } else {
    logWarning() << "Could not read" << onlineFilePath << "Assuming that all cpus are online.";
    mask = std::deque<bool>(get_nprocs_conf(), true);
  }

  assert(static_cast<int>(mask.size()) == get_nprocs_conf());
  for (unsigned cpu = 0; cpu < mask.size(); ++cpu) {
    if (mask[cpu]) {
      CPU_SET(cpu, &onlineMask_.set);
    }
  }
  return CpuMask{onlineMask_};
#else
  return {};
#endif
}

Pinning::Pinning() {
  // Affinity mask for the OpenMP workers
  openmpMask_ = getWorkerUnionMask();
  computeOnlineCpuMask();
#ifdef __linux__
  cores_ = firstThreadsOfCores();
#endif // __linux__
}

void Pinning::checkEnvVariables(utils::Env& env) {
#ifdef __linux__
  communicationThread_ = useCommThread(Mpi::mpi, env);

  const auto envVariable = env.getOptional<std::string>("FREE_CPUS_MASK");
  if (envVariable.has_value()) {
    auto parsedResult = seissol::IntegerMaskParser::parse(envVariable.value());
    if (parsedResult) {
      parsedFreeCPUsMask_ = parsedResult.value();

      bool isMaskGood{true};
      const auto numLocalProcesses = Mpi::mpi.sharedMemMpiSize();
      if (std::cmp_greater(numLocalProcesses, parsedFreeCPUsMask_.size())) {
        logInfo() << "There are more communication (and/or output-writing) threads"
                  << "to pin than locations defined in `SEISSOL_FREE_CPUS_MASK`";

        isMaskGood = false;
      } else {
        // of all CPUs, as those that are online need not come first
        const auto maxCpuId = get_nprocs_conf() - 1;
        for (auto localProcessId = 0; std::cmp_less(localProcessId, parsedFreeCPUsMask_.size());
             ++localProcessId) {
          for (const auto cpu : parsedFreeCPUsMask_[localProcessId]) {
            if (cpu > maxCpuId) {
              logInfo() << "Free cpu mask of the local process" << localProcessId
                        << "is out of bounds. CPU/core id" << cpu << "exceeds max. value"
                        << maxCpuId;
              isMaskGood = false;
              break;
            }
          }
        }
      }

      if (isMaskGood) {
        logInfo() << "Binding free cpus according to `SEISSOL_FREE_CPUS_MASK` env. variable.";
      } else {
        logWarning() << "Ignoring `SEISSOL_FREE_CPUS_MASK` env. variable.";
        logWarning() << "`SEISSOL_FREE_CPUS_MASK` Format:"
                     << "(<int>|<range: int-int>|<list: {int,+}>),+";
        parsedFreeCPUsMask_ = IntegerMaskParser::MaskType{};
      }
    } else {
      logWarning() << "Failed to parse `SEISSOL_FREE_CPUS_MASK` env. variable";
    }
  }
#endif // __linux__
}

CpuMask Pinning::getWorkerUnionMask() {
#ifdef __linux__
  cpu_set_t workerUnion;
  CPU_ZERO(&workerUnion);

#ifdef _OPENMP
#pragma omp parallel default(none) shared(workerUnion)
  {
    cpu_set_t worker;
    CPU_ZERO(&worker);
    sched_getaffinity(0, sizeof(cpu_set_t), &worker);
#pragma omp critical
    {
      CPU_OR(&workerUnion, &workerUnion, &worker);
    }
  }
#else
  sched_getaffinity(0, sizeof(cpu_set_t), &workerUnion);
#endif

  return CpuMask{workerUnion};

#else
  return CpuMask{};
#endif // __linux__
}

std::vector<std::vector<int>> Pinning::shareFreeCpus(const NodeCpus& node) {
  const auto cpuCount = node.domain.size();
  const auto processCount = node.workers.size();

  std::vector<bool> hasWorker(cpuCount);
  std::set<int> coresWithWorker;
  std::vector<std::set<int>> domains(processCount);
  std::vector<std::vector<bool>> allowed(processCount, std::vector<bool>(cpuCount));
  for (std::size_t process = 0; process < processCount; ++process) {
    for (const auto cpu : node.workers[process]) {
      hasWorker[cpu] = true;
      coresWithWorker.insert(node.core[cpu]);
      domains[process].insert(node.domain[cpu]);
    }
    for (const auto cpu : node.allowed[process]) {
      allowed[process][cpu] = true;
    }
  }

  // the processes in the order of their workers, so that each gets CPUs near its own ones
  std::vector<std::size_t> processes(processCount);
  std::iota(processes.begin(), processes.end(), 0);
  std::ranges::stable_sort(processes, {}, [&](std::size_t process) {
    const auto& workers = node.workers[process];
    return workers.empty() ? static_cast<int>(cpuCount) : *std::ranges::min_element(workers);
  });

  // the free CPUs by the processes they are for, core by core; those on cores without a worker
  // first
  std::vector<int> cpus(cpuCount);
  std::iota(cpus.begin(), cpus.end(), 0);
  std::ranges::stable_sort(cpus, {}, [&](int cpu) { return node.core[cpu]; });
  std::map<std::pair<bool, std::vector<std::size_t>>, std::vector<int>> groups;
  for (const auto cpu : cpus) {
    if (!hasWorker[cpu]) {
      std::vector<std::size_t> sharers;
      std::ranges::copy_if(processes, std::back_inserter(sharers), [&](std::size_t process) {
        return allowed[process][cpu] && domains[process].contains(node.domain[cpu]);
      });
      if (!sharers.empty()) {
        groups[{coresWithWorker.contains(node.core[cpu]), sharers}].push_back(cpu);
      }
    }
  }

  std::vector<std::vector<int>> shares(processCount);
  for (const auto& [key, members] : groups) {
    const auto& sharers = key.second;

    // whole cores, as long as there is one for each process
    std::vector<std::vector<int>> parts;
    for (const auto cpu : members) {
      if (parts.empty() || node.core[parts.back().back()] != node.core[cpu]) {
        parts.emplace_back();
      }
      parts.back().push_back(cpu);
    }
    if (parts.size() < sharers.size()) {
      parts.clear();
      for (const auto cpu : members) {
        parts.push_back({cpu});
      }
    }

    for (std::size_t i = 0; i < sharers.size(); ++i) {
      auto& share = shares[sharers[i]];
      const auto begin = i * parts.size() / sharers.size();
      auto end = (i + 1) * parts.size() / sharers.size();
      if (begin == end && share.empty()) {
        // too few CPUs: this one goes to several processes
        end = begin + 1;
      }
      for (auto part = begin; part < end; ++part) {
        share.insert(share.end(), parts[part].begin(), parts[part].end());
      }
    }
  }
  return shares;
}

std::vector<std::vector<int>> Pinning::freeCpusOfNode() const {
#ifdef __linux__
  const std::size_t process = Mpi::mpi.sharedMemMpiRank();
  const std::size_t processCount = Mpi::mpi.sharedMemMpiSize();
  const auto allowedMask = allowedCpus(onlineMask_.set);

  if (!parsedFreeCPUsMask_.empty()) {
    // (there may be more entries than processes)
    std::vector<std::vector<int>> shares(processCount);
    std::copy_n(parsedFreeCPUsMask_.begin(), processCount, shares.begin());
    std::vector<int> allowed;
    std::ranges::copy_if(shares[process], std::back_inserter(allowed), [&](int cpu) {
      return CPU_ISSET(cpu, &allowedMask) != 0;
    });
    if (!allowed.empty()) {
      shares[process] = allowed;
    }
    return shares;
  }

  const std::size_t cpuCount = get_nprocs_conf();
  // per process of the node: the CPUs in its mask
  const auto gather = [&](const cpu_set_t& mask) {
    // (unsigned char, as MPI defines the bitwise reductions for integer types only)
    std::vector<unsigned char> isSet(processCount * cpuCount, 0);
    for (const auto cpu : cpusOf(mask)) {
      isSet[(process * cpuCount) + cpu] = 1;
    }
    Mpi::mpi.allreduceContainer(isSet, MPI_BOR, Mpi::mpi.sharedMemComm());
    std::vector<std::vector<int>> cpus(processCount);
    for (std::size_t i = 0; i < isSet.size(); ++i) {
      if (isSet[i] != 0) {
        cpus[i / cpuCount].push_back(static_cast<int>(i % cpuCount));
      }
    }
    return cpus;
  };
  NodeCpus node{.workers = gather(openmpMask_.set),
                .allowed = gather(allowedMask),
                .domain = std::vector<int>(cpuCount, 0),
                .core = cores_};
#ifdef USE_NUMA_AWARE_PINNING
  for (std::size_t cpu = 0; cpu < cpuCount; ++cpu) {
    node.domain[cpu] = numa_node_of_cpu(static_cast<int>(cpu));
  }
#endif // USE_NUMA_AWARE_PINNING

  auto shares = shareFreeCpus(node);
  if (shares[process].empty()) {
    // the CPUs this process could use if the operating system let it run on them (see mayRunOn())
    const auto online = cpusOf(onlineMask_.set);
    std::ranges::fill(node.allowed, online);
    shares[process] = shareFreeCpus(node)[process];
  }
  return shares;
#else
  return {};
#endif // __linux__
}

std::vector<int> Pinning::ownFreeCpus() const {
#ifdef __linux__
  return freeCpusOfNode()[Mpi::mpi.sharedMemMpiRank()];
#else
  return {};
#endif // __linux__
}

CpuMask Pinning::getCommunicationCPUMask() const {
#ifdef __linux__
  auto cpus = ownFreeCpus();
  cpus.resize(std::min(cpus.size(), std::size_t{1}));
  return maskOf(cpus);
#else
  return {};
#endif // __linux__
}

std::vector<int> Pinning::outputCpus(std::vector<int> freeCpus) const {
#ifdef __linux__
  if (communicationThread_ && freeCpus.size() > 1) {
    freeCpus.erase(freeCpus.begin());
  } else if (communicationThread_ && freeCpus.size() == 1 && DeviceBuild) {
    // A thread that uses MPI must not share the CPU of the communication thread: whenever it takes
    // the turn of that one within MPI, it waits for the lock that the communication thread holds.
    // The workers have next to nothing to do.
    const auto background =
        backgroundCpus(cpusOf(openmpMask_.set), freeCpus, communicationThread_, cpusOfThisThread());
    if (!background.empty()) {
      return background;
    }
  }
#endif // __linux__
  return freeCpus;
}

CpuMask Pinning::getFreeCPUsMask() const {
#ifdef __linux__
  return maskOf(outputCpus(ownFreeCpus()));
#else
  return {};
#endif // __linux__
}

std::vector<int> Pinning::collectorCpus(const std::vector<std::vector<int>>& shares,
                                        std::size_t process,
                                        bool communicationThread) {
  std::set<int> taken(shares[process].begin(), shares[process].end());
  if (communicationThread) {
    for (const auto& share : shares) {
      if (!share.empty()) {
        taken.insert(share.front());
      }
    }
  }
  std::vector<int> cpus;
  for (const auto& share : shares) {
    std::ranges::copy_if(
        share, std::back_inserter(cpus), [&](int cpu) { return !taken.contains(cpu); });
  }
  return cpus;
}

CpuMask Pinning::getCollectorCPUMask() const {
#ifdef __linux__
  const auto shares = freeCpusOfNode();
  const std::size_t process = Mpi::mpi.sharedMemMpiRank();
  auto cpus = allowedOf(collectorCpus(shares, process, communicationThread_), onlineMask_.set);
  if (cpus.empty() && DeviceBuild) {
    // the workers have next to nothing to do
    cpus = backgroundCpus(cpusOf(openmpMask_.set), {}, false, cpusOfThisThread());
  }
  return maskOf(cpus.empty() ? outputCpus(shares[process]) : cpus);
#else
  return {};
#endif // __linux__
}

std::vector<int> Pinning::backgroundCpus(const std::vector<int>& workers,
                                         const std::vector<int>& freeCpus,
                                         bool communicationThread,
                                         const std::vector<int>& mainThread) {
  std::vector<int> cpus(freeCpus.begin() + (communicationThread && !freeCpus.empty() ? 1 : 0),
                        freeCpus.end());
  if (cpus.empty()) {
    std::ranges::copy_if(workers, std::back_inserter(cpus), [&](int cpu) {
      return std::ranges::find(mainThread, cpu) == mainThread.end();
    });
  }
  return cpus;
}

CpuMask Pinning::getBackgroundCPUMask() const {
#ifdef __linux__
  // (if no other CPU is free, ownFreeCpus() has those that this process may not run on)
  return maskOf(backgroundCpus(cpusOf(openmpMask_.set),
                               allowedOf(ownFreeCpus(), onlineMask_.set),
                               communicationThread_,
                               cpusOfThisThread()));
#else
  return {};
#endif // __linux__
}

std::vector<int> Pinning::teamCpus(const std::vector<int>& workers,
                                   const std::vector<int>& freeCpus,
                                   bool communicationThread,
                                   const std::vector<int>& mainThread) {
  auto cpus = backgroundCpus(workers, freeCpus, communicationThread, mainThread);
  if (cpus.size() < workers.size()) {
    for (const auto cpu : backgroundCpus(workers, {}, false, mainThread)) {
      if (std::ranges::find(cpus, cpu) == cpus.end()) {
        cpus.push_back(cpu);
      }
    }
  }
  return cpus;
}

CpuMask Pinning::getTeamCPUMask() const {
#ifdef __linux__
  // (as above)
  return maskOf(teamCpus(cpusOf(openmpMask_.set),
                         allowedOf(ownFreeCpus(), onlineMask_.set),
                         communicationThread_,
                         cpusOfThisThread()));
#else
  return {};
#endif // __linux__
}

bool Pinning::mayRunOn([[maybe_unused]] const CpuMask& mask) {
#ifdef __linux__
  bool success = false;
  std::thread([&] { success = sched_setaffinity(0, sizeof(cpu_set_t), &mask.set) == 0; }).join();
  return success;
#else
  return true;
#endif // __linux__
}

bool Pinning::freeCPUsMaskEmpty(const CpuMask& mask) {
#ifdef __linux__
  return CPU_COUNT(&(mask.set)) == 0;
#else
  return false;
#endif // __linux__
}

std::optional<int> Pinning::firstCpu(const CpuMask& mask) {
#ifdef __linux__
  // the ids in a mask range up to CPU_SETSIZE; CPU_COUNT is how many of them are set
  for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
    if (CPU_ISSET(cpu, &mask.set) != 0) {
      return cpu;
    }
  }
#endif // __linux__
  return {};
}

CpuMask Pinning::getOnlineMask() const { return onlineMask_; }

bool Pinning::areAllCpusOnline() {
#ifdef __linux__
  return get_nprocs_conf() == get_nprocs();
#else
  return true;
#endif
}

void Pinning::pinToFreeCPUs() const { pinCurrentThread(getFreeCPUsMask()); }

void Pinning::pinCurrentThread([[maybe_unused]] const CpuMask& mask) {
#ifdef __linux__
  sched_setaffinity(0, sizeof(cpu_set_t), &mask.set);
#endif // __linux__
}

std::string Pinning::maskToStringShort(const CpuMask& mask) {
#ifdef __linux__
  const auto& set = mask.set;
  std::stringstream st;
  std::optional<int> start = std::optional<int>();
  bool hasText = false;

  const auto printInterval = [&](int cpu) {
    if (start.has_value()) {
      if (hasText) {
        st << ",";
      }
      hasText = true;
      st << start.value();
      if (start.value() + 1 < cpu) {
        st << "-" << (cpu - 1);
      }
    }
  };

  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    const bool isset = CPU_ISSET(cpu, &set) != 0;
    if (isset && !start.has_value()) {
      start = cpu;
    } else if (!isset && start.has_value()) {
      printInterval(cpu);
      start = std::optional<int>();
    }
  }

  if (start.has_value()) {
    printInterval(get_nprocs_conf());
  }

  return st.str();

#else
  return "Affinity is not supported on this platform.";
#endif // __linux__
}

std::string Pinning::maskToString(const CpuMask& mask) {
#ifdef __linux__
  const auto& set = mask.set;
  std::stringstream st;
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    if (cpu % 10 == 0 && cpu != 0 && cpu != get_nprocs_conf() - 1) {
      st << '|';
    }
    if (CPU_ISSET(cpu, &set)) {
      st << cpu % 10;
    } else {
      st << '-';
    }
  }
  return st.str();

#else
  return "Affinity is not supported on this platform.";
#endif // __linux__
}

CpuMask Pinning::getNodeMask() {
#ifdef __linux__
  const auto workerMask = getWorkerUnionMask().set;

  // We have to use this due to the insanity of std::vector<bool>; and unsigned char rather than
  // char, as MPI defines the bitwise reductions for integer types only, of which char is none
  auto workerMaskArray = std::vector<unsigned char>(get_nprocs_conf(), 0);
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    workerMaskArray[cpu] = CPU_ISSET(cpu, &workerMask);
  }

  Mpi::mpi.allreduceContainer(workerMaskArray, MPI_BOR, Mpi::mpi.sharedMemComm());

  cpu_set_t nodeMask;
  CPU_ZERO(&nodeMask);
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    const auto isSet = workerMaskArray[cpu] != 0;
    if (isSet) {
      CPU_SET(cpu, &nodeMask);
    }
  }

  return CpuMask{nodeMask};
#else
  return {};
#endif // __linux__
}

} // namespace seissol::parallel
