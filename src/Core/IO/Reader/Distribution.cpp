// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Distribution.h"

#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Datatype/MPIType.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <mpi.h>
#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace {
int getRank(std::size_t id, std::size_t count, int commsize) {
  const std::size_t piece1 = (count + commsize - 1) / commsize;
  const std::size_t rest = count % commsize;
  const std::size_t part1 = piece1 * rest;
  if (id < part1) {
    return id / piece1;
  } else {
    const std::size_t piece2 = count / commsize;
    return (id - part1) / piece2 + rest;
  }
}

template <typename T>
std::vector<T> computeHistogram(const std::vector<T>& input) {
  std::vector<T> output(input.size() + 1);
  for (std::size_t i = 1; i < output.size(); ++i) {
    output[i] = output[i - 1] + input[i - 1];
  }
  return output;
}

template <typename T>
std::vector<std::pair<T, int>> distributeIds(const std::vector<std::pair<T, int>>& source,
                                             MPI_Comm comm,
                                             MPI_Datatype sizetype,
                                             MPI_Datatype datatype,
                                             int tag) {
  const int commsize = seissol::Mpi::sizeOf(comm);

  std::vector<std::size_t> sourceToSend(commsize);
  for (const auto& [_, j] : source) {
    ++sourceToSend[j];
  }
  std::vector<std::size_t> sourceToRecv(commsize);

  MPI_Alltoall(sourceToSend.data(), 1, sizetype, sourceToRecv.data(), 1, sizetype, comm);

  auto sourceToSendHistogram = computeHistogram(sourceToSend);

  std::vector<T> sortedSource(source.size());
  {
    auto tempHistogram = sourceToSendHistogram;
    for (const auto& [i, j] : source) {
      auto& position = tempHistogram[j];
      sortedSource[position] = i;
      ++position;
    }
  }

  auto sourceToRecvHistogram = computeHistogram(sourceToRecv);

  std::vector<T> intermediate(sourceToRecvHistogram.back());

  {
    std::vector<MPI_Request> requests(static_cast<std::size_t>(commsize) * 2, MPI_REQUEST_NULL);

    for (int i = 0; i < commsize; ++i) {
      if (sourceToSend[i] > 0) {
        MPI_Isend(sortedSource.data() + sourceToSendHistogram[i],
                  sourceToSend[i],
                  datatype,
                  i,
                  tag,
                  comm,
                  &requests[i]);
      }
      if (sourceToRecv[i] > 0) {
        MPI_Irecv(intermediate.data() + sourceToRecvHistogram[i],
                  sourceToRecv[i],
                  datatype,
                  i,
                  tag,
                  comm,
                  &requests[static_cast<std::size_t>(commsize) + i]);
      }
    }
    MPI_Waitall(requests.size(), requests.data(), MPI_STATUSES_IGNORE);
  }

  std::vector<std::pair<T, int>> outputIntermediate(intermediate.size());
  int rank = 0;
  for (std::size_t i = 0; i < intermediate.size(); ++i) {
    while (sourceToRecvHistogram[rank + 1] <= i) {
      ++rank;
    }
    outputIntermediate[i] = std::pair<T, int>(intermediate[i], rank);
  }

  return outputIntermediate;
}

std::pair<std::vector<std::size_t>, std::vector<std::size_t>> matchRanks(
    const std::vector<std::pair<std::pair<std::size_t, int>, int>>& sourceToTargetRankMap,
    const std::vector<std::size_t>& source,
    bool recv,
    MPI_Comm comm,
    MPI_Datatype sizetype,
    MPI_Datatype datatype,
    int tag) {
  const int commsize = seissol::Mpi::sizeOf(comm);

  std::vector<std::size_t> sendOffsets;
  std::vector<std::size_t> sendReorder;

  const auto sourceToTarget = distributeIds<std::pair<std::size_t, int>>(
      sourceToTargetRankMap, comm, sizetype, datatype, tag);
  {
    std::unordered_multimap<std::size_t, std::size_t> reorderMap;
    reorderMap.reserve(sourceToTarget.size());
    {
      std::vector<std::size_t> sourceCounter(commsize);
      for (const auto& entry : sourceToTarget) {
        ++sourceCounter[entry.first.second];
      }
      sendOffsets = computeHistogram(sourceCounter);
    }
    {
      std::vector<std::size_t> tempHistogram(sendOffsets.begin(), sendOffsets.end());
      for (const auto& entry : sourceToTarget) {
        auto& position = tempHistogram[entry.first.second];
        reorderMap.insert({entry.first.first, position});
        ++position;
      }
    }

    // TODO(David): a bit too hacky...
    if (recv) {
      sendReorder.resize(source.size());
      for (std::size_t i = 0; i < source.size(); ++i) {
        const auto it = reorderMap.find(source[i]);
        if (it == reorderMap.end()) {
          logError() << "Element requested for target" << source[i] << "but no source given.";
        }
        sendReorder[i] = it->second;
      }
    } else {
      sendReorder.resize(sendOffsets.back());
      for (std::size_t i = 0; i < source.size(); ++i) {
        for (auto it = reorderMap.find(source[i]); it != reorderMap.end() && it->first == source[i];
             ++it) {
          sendReorder[it->second] = i;
        }
      }
    }
  }

  return {sendOffsets, sendReorder};
}

} // namespace

namespace seissol::io::reader {
Distributor::Distributor(MPI_Comm comm) : comm_(comm) {}

Distributor::~Distributor() = default;

Distributor::Distributor(const Distributor&) = default;
auto Distributor::operator=(const Distributor&) -> Distributor& = default;

void Distributor::setup(const std::vector<std::size_t>& sourceIds,
                        const std::vector<std::size_t>& targetIds) {

  constexpr int TagToIntermediateSource = 20;
  constexpr int TagToIntermediateTarget = 21;
  constexpr int TagFromIntermediateSource = 22;
  constexpr int TagFromIntermediateTarget = 23;

  const int commsize = seissol::Mpi::sizeOf(comm_);

  MPI_Datatype sizetype =
      seissol::io::datatype::convertToMPI(seissol::io::datatype::inferDatatype<std::size_t>());
  MPI_Datatype pairtype = seissol::io::datatype::convertToMPI(
      seissol::io::datatype::inferDatatype<std::pair<std::size_t, int>>());

  std::size_t localMax = 0;
  for (const auto& sourceId : sourceIds) {
    localMax = std::max(localMax, sourceId);
  }
  for (const auto& targetId : targetIds) {
    localMax = std::max(localMax, targetId);
  }
  const auto globalMax = seissol::Mpi::mpi.allreduce(localMax, MPI_MAX, comm_);
  const auto globalCount = globalMax + 1;

  // note that the following operations all need to be stable (i.e. order-preserving) for these
  // methods to work correctly right now

  // TODO: split data more evenly (not go by getRank, but by total count?)

  std::vector<std::pair<std::size_t, int>> source;
  std::vector<std::pair<std::size_t, int>> target;

  source.reserve(sourceIds.size());
  target.reserve(targetIds.size());

  {
    std::unordered_set<std::size_t> seenIds;
    seenIds.reserve(sourceIds.size());
    for (const auto sourceId : sourceIds) {
      if (!seenIds.contains(sourceId)) {
        seenIds.insert(sourceId);
        source.emplace_back(sourceId, getRank(sourceId, globalCount, commsize));
      }
    }
  }
  {
    std::unordered_set<std::size_t> seenIds;
    seenIds.reserve(targetIds.size());
    for (const auto targetId : targetIds) {
      if (!seenIds.contains(targetId)) {
        seenIds.insert(targetId);
        target.emplace_back(targetId, getRank(targetId, globalCount, commsize));
      }
    }
  }

  auto intermediateSource =
      distributeIds<std::size_t>(source, comm_, sizetype, sizetype, TagToIntermediateSource);
  auto intermediateTarget =
      distributeIds<std::size_t>(target, comm_, sizetype, sizetype, TagToIntermediateTarget);

  // we need the same ordering, to transfer the IDs in the right order
  // TODO(David): may be removable
  std::ranges::sort(intermediateSource);
  std::ranges::sort(intermediateTarget);

  std::vector<std::pair<std::pair<std::size_t, int>, int>> sourceToTargetRankMap;
  std::vector<std::pair<std::pair<std::size_t, int>, int>> targetToSourceRankMap;

  sourceToTargetRankMap.resize(intermediateTarget.size());
  targetToSourceRankMap.resize(intermediateTarget.size());

  {
    std::size_t iSource = 0;
    for (std::size_t i = 0; i < intermediateTarget.size(); ++i) {
      const auto id = intermediateTarget[i].first;
      while (iSource < intermediateSource.size() && intermediateSource[iSource].first < id) {
        ++iSource;
      }
      if (iSource == intermediateSource.size() || intermediateSource[iSource].first != id) {
        logError() << "There is no data for the ID" << id
                   << "; the data may belong to another mesh, or to a run whose cells compute in "
                      "other configurations.";
      }
      targetToSourceRankMap[i] = {intermediateSource[iSource], intermediateTarget[i].second};
      sourceToTargetRankMap[i] = {intermediateTarget[i], intermediateSource[iSource].second};
    }
  }

  const auto sendResult = matchRanks(sourceToTargetRankMap,
                                     sourceIds,
                                     false,
                                     comm_,
                                     sizetype,
                                     pairtype,
                                     TagFromIntermediateSource);
  sendOffsets_ = sendResult.first;
  sendReorder_ = sendResult.second;

  const auto recvResult = matchRanks(
      targetToSourceRankMap, targetIds, true, comm_, sizetype, pairtype, TagFromIntermediateTarget);
  recvOffsets_ = recvResult.first;
  recvReorder_ = recvResult.second;

  // selftest
  {
    std::vector<std::size_t> targetCompare(targetIds.size());
    distribute(targetCompare.data(), sourceIds.data()).complete();
    for (std::size_t i = 0; i < targetIds.size(); ++i) {
      assert(targetIds[i] == targetCompare[i]);
      if (targetIds[i] != targetCompare[i]) {
        logError() << "Global ID redistribution mismatch. Checkpoint loading failed.";
      }
    }
  }
}

Distributor::DistributionInstance Distributor::distributeRaw(
    void* target,
    const void* source,
    MPI_Datatype datatype,
    MPI_Datatype datatypeTarget,
    const std::optional<std::function<void(void*, const void*)>>& transform) {
  constexpr int Tag = 30;

  const int commsize = seissol::Mpi::sizeOf(comm_);

  int typesizeInt = 0;
  MPI_Type_size(datatype, &typesizeInt);
  const std::size_t typesize = typesizeInt;

  int typesizeTargetInt = 0;
  MPI_Type_size(datatypeTarget, &typesizeTargetInt);
  const std::size_t typesizeTarget = typesizeTargetInt;

  std::vector<MPI_Request> requests(static_cast<std::size_t>(commsize) * 2, MPI_REQUEST_NULL);

  const char* sourceChar = reinterpret_cast<const char*>(source);
  char* targetChar = reinterpret_cast<char*>(target);

  char* sourceReordered = reinterpret_cast<char*>(std::malloc(typesize * sendReorder_.size()));
  char* targetReordered = reinterpret_cast<char*>(std::malloc(typesize * recvReorder_.size()));

#pragma omp parallel for schedule(static)
  for (std::size_t i = 0; i < sendReorder_.size(); ++i) {
    std::memcpy(sourceReordered + i * typesize, sourceChar + sendReorder_[i] * typesize, typesize);
  }

  for (int i = 0; i < commsize; ++i) {
    if (sendOffsets_[i + 1] > sendOffsets_[i]) {
      MPI_Isend(sourceReordered + sendOffsets_[i] * typesize,
                sendOffsets_[i + 1] - sendOffsets_[i],
                datatype,
                i,
                Tag,
                comm_,
                &requests[i]);
    }
    if (recvOffsets_[i + 1] > recvOffsets_[i]) {
      MPI_Irecv(targetReordered + recvOffsets_[i] * typesize,
                recvOffsets_[i + 1] - recvOffsets_[i],
                datatype,
                i,
                Tag,
                comm_,
                &requests[static_cast<std::size_t>(commsize) + i]);
    }
  }

  const auto copyFn = transform.value_or([typesize](void* targetData, const void* sourceData) {
    std::memcpy(targetData, sourceData, typesize);
  });

  const auto completion = [this,
                           requests,
                           targetChar,
                           sourceReordered,
                           targetReordered,
                           // a copy named typesize makes NVHPC (24.9, 26.9) hand the OpenMP region
                           // above that copy, uninitialized there, in place of typesize
                           elementSize = typesize,
                           typesizeTarget,
                           copyFn] {
    // temporary hack to make requests non-const (as it will not matter)
    auto requests2 = requests;
    MPI_Waitall(requests2.size(), requests2.data(), MPI_STATUSES_IGNORE);

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < recvReorder_.size(); ++i) {
      copyFn(targetChar + i * typesizeTarget, targetReordered + recvReorder_[i] * elementSize);
    }

    std::free(sourceReordered);
    std::free(targetReordered);
  };
  return DistributionInstance(completion);
}

void Distributor::DistributionInstance::complete() {
  if (!completed_) {
    completed_ = true;
    std::invoke(completion_);
  }
}

Distributor::DistributionInstance::DistributionInstance(const std::function<void()>& completion)
    : completion_(completion) {}

} // namespace seissol::io::reader
