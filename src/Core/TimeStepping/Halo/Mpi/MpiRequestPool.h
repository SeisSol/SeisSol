// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_MPIREQUESTPOOL_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_MPIREQUESTPOOL_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <mpi.h>
#include <vector>

namespace seissol::solver {

/**
 * The requests of the messages in flight, of all transports of a process, which get tested
 * together.
 *
 * MPI gets ahead with the messages mostly while it is called, and with few of them at a time: UCX
 * handles at most one completion of each network card per call, and MPI_Testsome of Open MPI looks
 * at the requests only before it makes progress, so that it reports what completes in a call with
 * the next one. If each exchange tests its own requests once per round, a message shows up some
 * rounds late. Hence, a look at this pool tests all requests, again and again, until nothing
 * completes any more.
 *
 * Several of the steps of a larger message do not complete any request: its announcement, the data
 * from the first of two network cards, or a free send queue for the next message. With many other
 * ranks, there can be hundreds of such steps in a row, while a look that ends after two tests in
 * vain takes two of them. (With 45 other ranks and a look every 12 us, an exchange took three to
 * ten times as long as with the rule below.) So each test lets MPI get ahead several times first,
 * by means of a single request, which is cheaper than to test all of them; and a look tests longer
 * while there is traffic, i.e. for some looks after the last request has been added or has
 * completed.
 *
 * For one thread at a time.
 */
class MpiRequestPool {
  public:
  using Completed = std::function<void()>;

  /**
   * Takes a request that has been started. Once it has completed, `completed` gets called, and the
   * pool forgets about it. (A persistent request can then be started and added again.)
   */
  void add(MPI_Request request, Completed completed);

  /**
   * Looks which requests have completed, unless somebody has looked since `seen`, the number of the
   * look that the caller knows; it becomes the number of the latest one.
   *
   * So all exchanges may ask for their messages in turn, and only the first one in each round
   * causes a look, while one that waits alone looks each time it asks.
   */
  void look(std::uint64_t& seen);

  /// The number of the requests that have not been found completed yet.
  [[nodiscard]] std::size_t size() const { return requests_.size(); }

  /// The number of the looks so far.
  [[nodiscard]] std::uint64_t looks() const { return looks_; }

  private:
  /// The calls for one request alone before all of them get tested.
  static constexpr int ProgressCalls = 8;
  /// A look ends after that many tests in a row which find nothing, if there is traffic, ...
  static constexpr int EmptyTests = 4;
  /// ... otherwise after the first one, ...
  static constexpr int EmptyTestsWhenQuiet = 1;
  /// ... and after that many tests in any case.
  static constexpr int MostTests = 64;
  /// So many looks that find nothing in a row mean that there is no traffic.
  static constexpr int LooksUntilQuiet = 8;

  /// Lets MPI get ahead, and tests all requests; returns whether any has completed.
  bool test();

  /// Forgets about a request that has completed, and returns what to do.
  Completed take(std::size_t index);

  // the requests, in one piece for MPI, and what to do once they have completed
  std::vector<MPI_Request> requests_;
  std::vector<Completed> completed_;
  std::vector<int> indices_;
  std::uint64_t looks_{0};
  int looksInVain_{0};
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_MPIREQUESTPOOL_H_
