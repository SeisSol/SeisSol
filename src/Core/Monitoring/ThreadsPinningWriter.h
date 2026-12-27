// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_THREADSPINNINGWRITER_H_
#define SEISSOL_SRC_CORE_MONITORING_THREADSPINNINGWRITER_H_

#include "Core/Parallel/Pin.h"
#include "Core/Parallel/SystemInfo.h"

#include <string>
#include <utility>
#include <utils/env.h>
#include <vector>

namespace seissol::io {
class WrittenFiles;
} // namespace seissol::io

namespace seissol::writer {
/// Writes on which CPUs the worker threads and the communication thread of every rank may run, with
/// their NUMA domains where the build knows them (USE_NUMA_AWARE_PINNING), to
/// `<prefix>-threadPinning.csv`.
class ThreadsPinningWriter {
  public:
  ThreadsPinningWriter(std::string outputDirectory, std::string runId)
      : outputDirectory_(std::move(outputDirectory)), runId_(std::move(runId)) {}
  /// Collective; only warns on systems other than Linux.
  void write(const seissol::parallel::Pinning& pinning,
             utils::Env& env,
             const SystemInfo& systemInfo,
             io::WrittenFiles& files);

  private:
  std::string outputDirectory_;
  std::string runId_;
};
} // namespace seissol::writer

#endif // SEISSOL_SRC_CORE_MONITORING_THREADSPINNINGWRITER_H_
