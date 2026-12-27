// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Stream.h"

#include "Core/Common/BasicTypedefs.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Common/Typedefs.h"
#include "Core/Parallel/DeviceAux/AnchorAux.h"

#include <Device/device.h>
#endif

namespace {
#ifdef ACL_DEVICE
device::DeviceInstance& dev() { return device::DeviceInstance::instance(); }
#endif

/// the HSA queues of useHsaQueues(), the only one to change them
seissol::parallel::runtime::HsaQueues& hsaQueueSetup() {
  static seissol::parallel::runtime::HsaQueues queues;
  return queues;
}

/// the priorities of useStreamPriorities(), the only one to change them
seissol::parallel::runtime::StreamPriorities& streamPrioritySetup() {
  static seissol::parallel::runtime::StreamPriorities priorities;
  return priorities;
}
} // namespace

namespace seissol::parallel::runtime {

#ifdef ACL_DEVICE
ManagedStream::ManagedStream() : streamPtr_(dev().api().createStream()) {}

ManagedStream::ManagedStream(double priority) : streamPtr_(dev().api().createStream(priority)) {}

ManagedStream::ManagedStream(OnHsaQueue queue)
    : streamPtr_(dev().api().createStreamOnHardwareQueue(queue.queue, queue.priority)) {}
#else
ManagedStream::ManagedStream() = default;

ManagedStream::ManagedStream(double /*priority*/) {}

ManagedStream::ManagedStream(OnHsaQueue /*queue*/) {}
#endif

const HsaQueues& hsaQueues() { return hsaQueueSetup(); }

void useHsaQueues(const HsaQueues& queues) { hsaQueueSetup() = queues; }

int hsaQueueOf(HaloType halo, std::size_t cluster, bool faces) {
  const auto& queues = hsaQueues();
  if (queues.count <= 0) {
    return SharedHsaQueue;
  }
  const bool copy = halo == HaloType::Copy;
  if (faces && queues.faceCount > 0) {
    const auto layer = cluster * 2 + (copy ? 1 : 0);
    return FirstFaceHsaQueue - static_cast<int>(layer % static_cast<std::size_t>(queues.faceCount));
  }
  if (queues.layout == HsaQueueLayout::Halo) {
    return queues.count > 1 && !copy ? 2 : 1;
  }
  const auto layer = cluster * 2 + (copy ? 1 : 0);
  return 1 + static_cast<int>(layer % static_cast<std::size_t>(queues.count));
}

std::optional<double> hsaQueuePriorityOf(HaloType halo, bool faces) {
  const auto& queues = hsaQueues();
  if (queues.count <= 0) {
    return std::nullopt;
  }
  if (faces && queues.faceCount > 0) {
    return queues.priorities.faces ? std::optional<double>(1.0) : std::nullopt;
  }
  // (the queues of the layers hold either copy or interior layers: with an even number of them in
  // the layers layout, or with the halo layout)
  const bool byLayer = queues.layout == HsaQueueLayout::Halo
                           ? queues.count > 1
                           : queues.priorities.copy && queues.count % 2 == 0;
  if (!byLayer) {
    return std::nullopt;
  }
  return halo == HaloType::Copy ? 1.0 : 0.0;
}

std::optional<StreamPriorities> streamPrioritiesFromString(const std::string& value,
                                                           std::size_t clusterCount) {
  std::string option;
  for (const char c : value) {
    if (std::isspace(static_cast<unsigned char>(c)) == 0) {
      option.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    }
  }
  StreamPriorities priorities;
  priorities.clusterCount = clusterCount;
  if (option.empty() || option == "none" || option == "0") {
    return priorities;
  }
  if (option == "rate") {
    priorities.mode = StreamPriorityMode::Rate;
    return priorities;
  }
  if (option == "copy") {
    priorities.mode = StreamPriorityMode::Copy;
    return priorities;
  }
  if (option == "rate,copy" || option == "copy,rate") {
    priorities.mode = StreamPriorityMode::RateCopy;
    return priorities;
  }
  priorities.mode = StreamPriorityMode::List;
  priorities.perCluster.assign(clusterCount, 0.0);
  std::size_t begin = 0;
  while (begin <= option.size()) {
    const auto end = std::min(option.find(',', begin), option.size());
    const auto entry = option.substr(begin, end - begin);
    begin = end + 1;
    const auto colon = entry.find(':');
    if (colon == std::string::npos) {
      return std::nullopt;
    }
    const auto clusters = entry.substr(0, colon);
    const auto priorityText = entry.substr(colon + 1);
    const auto number = [](const std::string& text) -> std::optional<std::size_t> {
      if (text.empty() || text.size() > 9 ||
          !std::ranges::all_of(text, [](unsigned char c) { return std::isdigit(c) != 0; })) {
        return std::nullopt;
      }
      return std::stoul(text);
    };
    const auto dash = clusters.find('-');
    const auto first = number(clusters.substr(0, dash));
    std::optional<std::size_t> last = first;
    if (dash != std::string::npos) {
      const auto upper = clusters.substr(dash + 1);
      last = upper == "*" ? std::optional<std::size_t>(clusterCount > 0 ? clusterCount - 1 : 0)
                          : number(upper);
    }
    char* parsedEnd = nullptr;
    const double priority = std::strtod(priorityText.c_str(), &parsedEnd);
    if (!first.has_value() || !last.has_value() || priorityText.empty() ||
        parsedEnd != priorityText.c_str() + priorityText.size() || !(priority >= 0.0) ||
        priority > 1.0) {
      return std::nullopt;
    }
    for (std::size_t cluster = first.value(); cluster <= last.value() && cluster < clusterCount;
         ++cluster) {
      priorities.perCluster[cluster] = priority;
    }
  }
  return priorities;
}

std::string describeStreamPriorities(const StreamPriorities& priorities) {
  switch (priorities.mode) {
  case StreamPriorityMode::None:
    return "none";
  case StreamPriorityMode::Rate:
    return "by the time steps of the clusters, the shorter the higher";
  case StreamPriorityMode::Copy:
    return "the copy layers higher than the interior layers";
  case StreamPriorityMode::RateCopy:
    return "by the time steps of the clusters, the shorter the higher, and the copy layer of a "
           "cluster above its interior layer";
  case StreamPriorityMode::List: {
    std::string text = "per cluster";
    for (std::size_t cluster = 0; cluster < priorities.perCluster.size(); ++cluster) {
      text += (cluster == 0 ? " " : ", ") + std::to_string(cluster) + ": " +
              std::to_string(priorities.perCluster[cluster]).substr(0, 4);
    }
    return text;
  }
  }
  return "unknown";
}

const StreamPriorities& streamPriorities() { return streamPrioritySetup(); }

void useStreamPriorities(const StreamPriorities& priorities) { streamPrioritySetup() = priorities; }

std::optional<double> streamPriorityOf(HaloType halo, std::size_t cluster, bool faces) {
  if (hsaQueues().count > 0) {
    return hsaQueuePriorityOf(halo, faces);
  }
  const auto& priorities = streamPriorities();
  const bool copy = halo == HaloType::Copy;
  const auto count = priorities.clusterCount;
  // the clusters of the shortest time steps come first
  const auto fromSlowest = count - 1 - std::min(cluster, count > 0 ? count - 1 : 0);
  switch (priorities.mode) {
  case StreamPriorityMode::None:
    return std::nullopt;
  case StreamPriorityMode::Rate:
    if (count <= 1) {
      return std::nullopt;
    }
    return static_cast<double>(fromSlowest) / static_cast<double>(count - 1);
  case StreamPriorityMode::Copy:
    return copy ? 1.0 : 0.0;
  case StreamPriorityMode::RateCopy:
    if (count == 0) {
      return std::nullopt;
    }
    return static_cast<double>((2 * fromSlowest) + (copy ? 1 : 0)) /
           static_cast<double>((2 * count) - 1);
  case StreamPriorityMode::List:
    return cluster < priorities.perCluster.size() ? priorities.perCluster[cluster] : 0.0;
  }
  return std::nullopt;
}

auto ManagedStream::operator=(ManagedStream&& old) noexcept -> ManagedStream& {
  if (this != &old) {
#ifdef ACL_DEVICE
    if (streamPtr_ != nullptr) {
      dev().api().destroyGenericStream(streamPtr_);
    }
#endif
    streamPtr_ = std::exchange(old.streamPtr_, nullptr);
  }
  return *this;
}

ManagedStream::~ManagedStream() {
#ifdef ACL_DEVICE
  if (streamPtr_ != nullptr) {
    dev().api().destroyGenericStream(streamPtr_);
  }
#endif
}

#ifdef ACL_DEVICE
void StreamRuntime::addAnchor() {
  if (Backend == DeviceBackend::Cuda && parent_ == nullptr && children_.empty()) {
    lastNodes_ = {
        addNode(takeDependencies(), ownStream(), seissol::kernels::device::aux::anchor::launch)};
  }
}
#endif

} // namespace seissol::parallel::runtime
