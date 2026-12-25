// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Real.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/Mpi/MpiHaloTransport.h"
#include "Core/TimeStepping/Halo/Mpi/MpiRequestPool.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mpi.h>
#include <vector>

namespace seissol::unit_test {

namespace mpirequestpooltest {

/// looks at the pool on behalf of one caller until a condition holds
template <typename F>
void lookUntil(solver::MpiRequestPool& requests, const F& condition) {
  std::uint64_t seen = 0;
  while (!condition()) {
    requests.look(seen);
  }
}

} // namespace mpirequestpooltest

using namespace mpirequestpooltest;

TEST_CASE("The pool of MPI requests reports each message once" * doctest::test_suite("mpi")) {
  // messages to this rank itself, in an order of their own on each side
  constexpr int Count = 40;
  const int rank = seissol::Mpi::mpi.rank();
  std::vector<int> sent(Count);
  std::vector<int> received(Count, -1);
  std::vector<int> completedSends(Count, 0);
  std::vector<int> completedReceives(Count, 0);
  std::vector<int> valueAtCompletion(Count, -1);
  int completed = 0;

  solver::MpiRequestPool requests;
  for (int i = 0; i < Count; ++i) {
    MPI_Request request = MPI_REQUEST_NULL;
    MPI_Irecv(&received[i], 1, MPI_INT, rank, i, seissol::Mpi::mpi.comm(), &request);
    requests.add(request, [&, i] {
      ++completedReceives[i];
      valueAtCompletion[i] = received[i];
      ++completed;
    });
  }
  CHECK(requests.size() == Count);
  std::uint64_t seen = 0;
  requests.look(seen);
  CHECK(requests.size() == Count);

  for (int i = Count - 1; i >= 0; --i) {
    sent[i] = 100 * rank + i;
    MPI_Request request = MPI_REQUEST_NULL;
    MPI_Isend(&sent[i], 1, MPI_INT, rank, i, seissol::Mpi::mpi.comm(), &request);
    requests.add(request, [&, i] {
      ++completedSends[i];
      ++completed;
    });
  }
  lookUntil(requests, [&] { return completed == 2 * Count; });

  CHECK(requests.size() == 0);
  for (int i = 0; i < Count; ++i) {
    CAPTURE(i);
    CHECK(completedSends[i] == 1);
    CHECK(completedReceives[i] == 1);
    CHECK(valueAtCompletion[i] == 100 * rank + i);
  }
}

TEST_CASE("What a completed MPI request starts may add further requests" *
          doctest::test_suite("mpi")) {
  // a message that goes around through this rank itself, each time started by its arrival
  constexpr int Rounds = 10;
  const int rank = seissol::Mpi::mpi.rank();
  solver::MpiRequestPool requests;
  int value = 0;
  int arrived = -1;
  int rounds = 0;
  std::function<void()> start = [&] {
    MPI_Request receive = MPI_REQUEST_NULL;
    MPI_Irecv(&arrived, 1, MPI_INT, rank, 7, seissol::Mpi::mpi.comm(), &receive);
    requests.add(receive, [&] {
      CHECK(arrived == rounds);
      ++rounds;
      if (rounds < Rounds) {
        value = rounds;
        start();
      }
    });
    MPI_Request send = MPI_REQUEST_NULL;
    MPI_Isend(&value, 1, MPI_INT, rank, 7, seissol::Mpi::mpi.comm(), &send);
    requests.add(send, [] {});
  };
  start();
  lookUntil(requests, [&] { return requests.size() == 0; });
  CHECK(rounds == Rounds);
}

TEST_CASE("In a round over several exchanges, the MPI requests get looked at once" *
          doctest::test_suite("mpi")) {
  solver::MpiRequestPool requests;
  std::array<std::uint64_t, 3> seen{};
  for (std::uint64_t round = 1; round <= 5; ++round) {
    for (auto& mine : seen) {
      requests.look(mine);
      CHECK(requests.looks() == round);
      CHECK(mine == round);
    }
  }
  // one that waits alone looks each time, and the others profit from that, once
  requests.look(seen[1]);
  requests.look(seen[1]);
  CHECK(requests.looks() == 7);
  requests.look(seen[0]);
  requests.look(seen[2]);
  CHECK(requests.looks() == 7);
  requests.look(seen[2]);
  CHECK(requests.looks() == 8);
}

TEST_CASE("Several MPI transports with a common pool exchange around a ring" *
          doctest::test_suite("mpi")) {
  // each transport sends to the right neighbor and receives from the left one; they take their
  // steps on their own, so that the exchanges of different steps are in flight together
  constexpr std::size_t TransportCount = 5;
  constexpr int StepCount = 20;
  const int rank = seissol::Mpi::mpi.rank();
  const int size = seissol::Mpi::mpi.size();
  const int right = (rank + 1) % size;
  const int left = (rank + size - 1) % size;
  const auto value = [](int sender, std::size_t transport, int step, std::size_t index) {
    return 1.0e6 * sender + 1.0e5 * static_cast<double>(transport) + 100.0 * step +
           static_cast<double>(index % 100);
  };

  for (const bool persistent : {true, false}) {
    CAPTURE(persistent);
    struct Exchange {
      std::vector<double> copy;
      std::vector<double> ghost;
      solver::RemoteClusterPair regions;
      std::unique_ptr<solver::MpiHaloTransport> transport;
      int sends{0};
      int receives{0};
      bool sending{false};
      bool receiving{false};
    };
    solver::MpiRequestPool requests;
    std::array<Exchange, TransportCount> exchanges;
    for (std::size_t i = 0; i < TransportCount; ++i) {
      auto& exchange = exchanges[i];
      // the larger ones do not go out eagerly
      const std::size_t values = 10UL << (3 * i);
      exchange.copy.resize(values);
      exchange.ghost.resize(values, -1.0);
      const auto tag = static_cast<int>(i);
      exchange.regions.copy.emplace_back(exchange.copy.data(), values, RealType::F64, right, tag);
      exchange.regions.ghost.emplace_back(exchange.ghost.data(), values, RealType::F64, left, tag);
      exchange.transport =
          std::make_unique<solver::MpiHaloTransport>(exchange.regions, persistent, requests);
    }

    std::size_t wrong = 0;
    bool done = false;
    while (!done) {
      done = true;
      for (std::size_t i = 0; i < TransportCount; ++i) {
        auto& exchange = exchanges[i];
        if (exchange.receiving && exchange.transport->testReceive()) {
          exchange.receiving = false;
          for (std::size_t j = 0; j < exchange.ghost.size(); ++j) {
            wrong += exchange.ghost[j] == value(left, i, exchange.receives, j) ? 0 : 1;
          }
          ++exchange.receives;
        }
        if (!exchange.receiving && exchange.receives < StepCount) {
          exchange.receiving = true;
          exchange.transport->startReceive();
        }
        if (exchange.sending && exchange.transport->testSend()) {
          exchange.sending = false;
          ++exchange.sends;
        }
        if (!exchange.sending && exchange.sends < StepCount) {
          for (std::size_t j = 0; j < exchange.copy.size(); ++j) {
            exchange.copy[j] = value(rank, i, exchange.sends, j);
          }
          exchange.sending = true;
          exchange.transport->startSend();
        }
        done = done && exchange.sends == StepCount && exchange.receives == StepCount;
      }
    }
    CHECK(wrong == 0);
    CHECK(requests.size() == 0);
    for (auto& exchange : exchanges) {
      CHECK(exchange.transport->testSend());
      CHECK(exchange.transport->testReceive());
      exchange.transport->finalize();
    }
  }
}

} // namespace seissol::unit_test
