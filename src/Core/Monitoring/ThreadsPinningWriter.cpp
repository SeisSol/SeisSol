// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Monitoring/ThreadsPinningWriter.h"

#include "Core/Common/RunId.h"
#include "Core/IO/Instance/Point/Csv.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/Pin.h"
#include "Core/Parallel/SystemInfo.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <sstream>
#include <string>
#include <utils/env.h>
#include <vector>

// the CPU masks (cf. async::as::CpuMask) are only available on Linux
#ifdef __linux__
#include <sched.h>
#include <sys/sysinfo.h>
#ifdef USE_NUMA_AWARE_PINNING
#include <numa.h>
#endif // USE_NUMA_AWARE_PINNING
#endif // __linux__

#ifdef __linux__
namespace {

using namespace seissol::parallel;

struct PinningInfo {
  std::string coreIds;
  std::string numaIds;
};

PinningInfo getPinningInfo(const cpu_set_t& set) {
  std::stringstream coreIdsStream;
  std::stringstream numaIdsStream;
  // (of all CPUs, as those that are online need not come first)
  for (int cpu = 0; cpu < get_nprocs_conf(); ++cpu) {
    if (CPU_ISSET(cpu, &set)) {
      coreIdsStream << cpu << ',';
#ifdef USE_NUMA_AWARE_PINNING
      numaIdsStream << numa_node_of_cpu(cpu) << ',';
#endif // USE_NUMA_AWARE_PINNING
    }
  }

  const auto trim = [](std::string& str, const char* whenEmpty) {
    if (str.empty()) {
      str = whenEmpty;
    } else {
      str.pop_back();
    }
  };

  PinningInfo pinningInfo;
  pinningInfo.coreIds = coreIdsStream.str();
  pinningInfo.numaIds = numaIdsStream.str();

  trim(pinningInfo.coreIds, "none");
#ifdef USE_NUMA_AWARE_PINNING
  trim(pinningInfo.numaIds, "none");
#else
  trim(pinningInfo.numaIds, "no-info");
#endif // USE_NUMA_AWARE_PINNING

  return pinningInfo;
}
} // namespace
#endif // __linux__

void seissol::writer::ThreadsPinningWriter::write(const seissol::parallel::Pinning& pinning,
                                                  utils::Env& env,
                                                  const SystemInfo& systemInfo,
                                                  io::WrittenFiles& files) {
#ifdef __linux__
  const auto workerInfo = getPinningInfo(seissol::parallel::Pinning::getWorkerUnionMask().set);

  PinningInfo commThreadInfo;
  if (seissol::useCommThread(seissol::Mpi::mpi, env)) {
    const auto freeCpus = pinning.getFreeCPUsMask();
    commThreadInfo = getPinningInfo(freeCpus.set);
  } else {
    cpu_set_t emptyUnion;
    CPU_ZERO(&emptyUnion);
    commThreadInfo = getPinningInfo(emptyUnion);
  }

  auto workerThreads = seissol::Mpi::mpi.collectContainer(workerInfo.coreIds);
  auto workerNumas = seissol::Mpi::mpi.collectContainer(workerInfo.numaIds);

  auto commThreads = seissol::Mpi::mpi.collectContainer(commThreadInfo.coreIds);
  auto commNumas = seissol::Mpi::mpi.collectContainer(commThreadInfo.numaIds);

  auto localRanks = seissol::Mpi::mpi.collect(seissol::Mpi::mpi.sharedMemMpiRank());
  auto numNProcs = seissol::Mpi::mpi.collect(get_nprocs());

  if (seissol::Mpi::mpi.rank() == 0) {
    const auto& hostNames = systemInfo.getHostNames();
    const auto& pcis = systemInfo.getPCIAddresses();
    const std::string nullstring;

    // the masks are a list of the cores a rank runs on, so how wide they get is a property of the
    // machine rather than something to guess at
    const auto widest = [](const std::vector<std::string>& values) {
      std::size_t width = 1;
      for (const auto& value : values) {
        width = std::max(width, value.size());
      }
      return width;
    };

    seissol::io::instance::point::Csv table("threadPinning");
    table.addTextColumn("hostname", widest(hostNames));
    table.addTextColumn("device", widest(pcis));
    table.addColumn<int>("rank");
    table.addColumn<int>("localRank");
    table.addTextColumn("workermask", widest(workerThreads));
    table.addTextColumn("workernuma", widest(workerNumas));
    table.addTextColumn("commthread_mask", widest(commThreads));
    table.addTextColumn("commthread_numa", widest(commNumas));
    table.addColumn<int>("nproc");
    table.addTextColumn("runId", seissol::RunIdLength);

    for (int rank = 0; rank < seissol::Mpi::mpi.size(); ++rank) {
      table.addText(hostNames[rank]);
      table.addText(pcis.empty() ? nullstring : pcis[rank]);
      table.addCell<int>(rank);
      table.addCell<int>(localRanks[rank]);
      table.addText(workerThreads[rank]);
      table.addText(workerNumas[rank]);
      table.addText(commThreads[rank]);
      table.addText(commNumas[rank]);
      table.addCell<int>(numNProcs[rank]);
      table.addText(runId_);
    }

    std::filesystem::path path(outputDirectory_);
    path += std::filesystem::path("-threadPinning.csv");
    files.add(path.string(), "threadPinning");
    table.writeFile(path.string());
  }
#else
  logWarning() << "ThreadsPinningWriter is not supported on this platform.";
#endif // __linux__
}
