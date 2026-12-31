// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Helper.h"

#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utils/env.h>
#include <utils/logger.h>

namespace seissol {

void printCommThreadInfo(const Mpi& mpi, utils::Env& env) {
  const bool useThread = commThreadRequested(env);
  if (mpi.isSingleProcess()) {
    logInfo() << "Using polling for advancing MPI communication, due to having only "
                 "one MPI rank running.";
  } else if (useThread) {
    logInfo() << "Using a communication thread for advancing MPI communication.";
  } else {
    logInfo() << "Using polling for advancing MPI communication.";
  }
}

bool useCommThread(const Mpi& mpi, utils::Env& env) {
  const bool useThread = commThreadRequested(env);
  return useThread && !mpi.isSingleProcess();
}

std::optional<std::size_t>
    cellThreshold(utils::Env& env, const std::string& name, const std::string& defaultValue) {
  const auto setting = env.get(name, defaultValue);
  if (setting == "auto") {
    return std::nullopt;
  }
  auto threshold = std::numeric_limits<std::size_t>::max();
  if (setting != "off") {
    // the whole value as a number of cells: no sign, nothing after the digits
    const auto* end = setting.data() + setting.size();
    const auto [parsed, error] = std::from_chars(setting.data(), end, threshold);
    if (error != std::errc{} || parsed != end) {
      logError() << ("SEISSOL_" + name).c_str() << "has to be a number of cells, auto or off, not"
                 << setting;
    }
  }
  return threshold;
}

std::string_view dataTransferModeName(DataTransferMode mode) {
  switch (mode) {
  case DataTransferMode::Direct:
    return "direct";
  case DataTransferMode::CopyInCopyOutHost:
    return "host";
  }
  return "unknown";
}

DataTransferMode getDataTransferMode(utils::Env& env) {
  const auto envVariable = env.getOptional<std::string>("TRANSFER_MODE");
  const auto envVariableOld = env.getOptional<std::string>("PREFERRED_MPI_DATA_TRANSFER_MODE");
  if (!envVariable.has_value() && !envVariableOld.has_value()) {
    return DataTransferMode::Direct;
  }

  std::string option{envVariable.value_or(envVariableOld.value_or("direct"))};
  std::ranges::transform(option, option.begin(), [](unsigned char c) { return std::tolower(c); });

  auto mode = DataTransferMode::Direct;
  if (option == dataTransferModeName(DataTransferMode::CopyInCopyOutHost)) {
    mode = DataTransferMode::CopyInCopyOutHost;
  } else if (option != dataTransferModeName(DataTransferMode::Direct)) {
    logWarning() << "Ignoring `SEISSOL_TRANSFER_MODE`."
                 << "Expected values: direct, host.";
  }
  if (!DeviceBuild && mode != DataTransferMode::Direct) {
    logWarning() << "The CPU version of SeisSol supports"
                 << "only the `direct` transfer mode.";
    mode = DataTransferMode::Direct;
  }
  logInfo() << "Selected" << std::string(dataTransferModeName(mode))
            << "as data transfer mode between processes.";
  return mode;
}

} // namespace seissol
