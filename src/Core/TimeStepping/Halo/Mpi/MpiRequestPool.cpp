// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MpiRequestPool.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mpi.h>
#include <numeric>
#include <utility>
#include <vector>

namespace seissol::solver {

void MpiRequestPool::add(MPI_Request request, Completed completed) {
  requests_.push_back(request);
  completed_.push_back(std::move(completed));
}

void MpiRequestPool::look(std::uint64_t& seen) {
  if (seen == looks_) {
    ++looks_;
    int emptyTests = 0;
    for (int tests = 0; tests < MostTests && emptyTests < EmptyTests && !requests_.empty();
         ++tests) {
      emptyTests = test() ? 0 : emptyTests + 1;
    }
  }
  seen = looks_;
}

bool MpiRequestPool::test() {
  indices_.resize(requests_.size());
  int count = 0;
  MPI_Testsome(static_cast<int>(requests_.size()),
               requests_.data(),
               &count,
               indices_.data(),
               MPI_STATUSES_IGNORE);
  if (count == MPI_UNDEFINED) {
    // no request is active any more, so none can be pending
    count = static_cast<int>(requests_.size());
    std::iota(indices_.begin(), indices_.end(), 0);
  }
  if (count == 0) {
    return false;
  }

  // from the back, so that the last request can take the place of a completed one
  std::sort(indices_.begin(), indices_.begin() + count, std::greater<>());
  std::vector<Completed> finished;
  finished.reserve(count);
  for (int i = 0; i < count; ++i) {
    const auto index = static_cast<std::size_t>(indices_[i]);
    finished.push_back(std::move(completed_[index]));
    if (index + 1 < requests_.size()) {
      requests_[index] = requests_.back();
      completed_[index] = std::move(completed_.back());
    }
    requests_.pop_back();
    completed_.pop_back();
  }
  // (which may add requests)
  for (const auto& completed : finished) {
    completed();
  }
  return true;
}

} // namespace seissol::solver
