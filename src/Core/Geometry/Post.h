// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_POST_H_
#define SEISSOL_SRC_CORE_GEOMETRY_POST_H_

#include "Core/Parallel/MPI.h"

#include <PUML/Exchange.h>
#include <PUML/Types.h>
#include <cstddef>
#include <mpi.h>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::geometry {

/// Items that each go to the rank which looks after them, and which may answer them; an item that
/// several ranks need is there once for each.
template <typename T>
class Post {
  public:
  /// Sends every item to the rank `rankOf(item)`. Collective.
  template <typename F>
  Post(const std::vector<T>& items, const F& rankOf) : places_(items.size()) {
    std::vector<int> ranks(items.size());
    std::vector<PUML::Size> counts(Mpi::mpi.size());
    for (std::size_t i = 0; i < items.size(); ++i) {
      ranks[i] = rankOf(items[i]);
      ++counts[ranks[i]];
    }
    exchange_ = PUML::internal::Exchange::ofSendCounts(std::move(counts), Mpi::mpi.comm());

    std::vector<PUML::Size> next(Mpi::mpi.size());
    for (int rank = 0; rank < Mpi::mpi.size(); ++rank) {
      next[rank] = exchange_.sendOffset(rank);
    }
    std::vector<T> sent(items.size());
    for (std::size_t i = 0; i < items.size(); ++i) {
      places_[i] = next[ranks[i]]++;
      sent[places_[i]] = items[i];
    }
    received_ = transfer(exchange_, sent);
  }

  /// the items for this rank
  [[nodiscard]] const std::vector<T>& received() const { return received_; }

  /// Sends the answer `given[i]` to where the item i of received() came from, and returns the
  /// answers to the items sent, in their order. Collective.
  template <typename R>
  [[nodiscard]] std::vector<R> answers(const std::vector<R>& given) const {
    const auto returned = transfer(exchange_.reversed(), given);
    std::vector<R> result(places_.size());
    for (std::size_t i = 0; i < places_.size(); ++i) {
      result[i] = returned[places_[i]];
    }
    return result;
  }

  private:
  /// Hands the blocks of `sent` to their ranks as `exchange` says. Collective.
  template <typename R>
  static std::vector<R> transfer(const PUML::internal::Exchange& exchange,
                                 const std::vector<R>& sent) {
    static_assert(std::is_trivially_copyable_v<R>);
    MPI_Datatype type = MPI_DATATYPE_NULL;
    MPI_Type_contiguous(static_cast<int>(sizeof(R)), MPI_BYTE, &type);
    MPI_Type_commit(&type);
    std::vector<R> received(exchange.recvTotal());
    exchange.alltoallv(sent.data(), received.data(), type, Mpi::mpi.comm());
    MPI_Type_free(&type);
    return received;
  }

  /// where the items are in what gets sent
  std::vector<std::size_t> places_;
  PUML::internal::Exchange exchange_;
  std::vector<T> received_;
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_POST_H_
