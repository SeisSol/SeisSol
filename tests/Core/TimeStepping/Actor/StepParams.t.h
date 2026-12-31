// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Actor/StepParams.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <vector>

namespace seissol::unit_test {
using namespace seissol::solver;

namespace stepparams {

inline ClusterTimes clusterTimes(double maxTimeStepSize, long timeStepRate) {
  ClusterTimes times;
  times.maxTimeStepSize = maxTimeStepSize;
  times.timeStepRate = timeStepRate;
  return times;
}

/**
 * A cluster that records the step parameters of each prediction, together with what the
 * progress of its neighbors says about the same step at that moment.
 */
class RecordingCluster : public AbstractTimeCluster {
  public:
  struct Record {
    StepParams params;
    bool resetFromProgress{true};
    double subTimeStartFromProgress{0};
    double neighborSizeFromProgress{0};
    bool hasLargerNeighbor{false};
  };

  RecordingCluster(double maxTimeStepSize, long timeStepRate)
      : AbstractTimeCluster(maxTimeStepSize, timeStepRate) {}

  [[nodiscard]] const std::vector<Record>& records() const { return records_; }

  protected:
  void start() override {}

  void predict() override {
    Record record{};
    record.params = stepParams();
    for (const auto& neighbor : neighbors_) {
      if (neighbor.ct.timeStepRate > ct_.timeStepRate) {
        // the larger neighbor cannot correct its current step before this cluster has predicted
        // all of its steps inside it; hence its correction time is the start of that step
        record.hasLargerNeighbor = true;
        record.subTimeStartFromProgress = ct_.correctionTime - neighbor.ct.correctionTime;
        record.neighborSizeFromProgress =
            std::min(syncTime_ - neighbor.ct.correctionTime, neighbor.ct.maxTimeStepSize);
        if (ct_.stepsSinceLastSync > neighbor.ct.stepsSinceLastSync) {
          record.resetFromProgress = false;
        }
      }
    }
    records_.push_back(record);
  }

  void correct() override {}
  void handleNeighborPrediction(const NeighborCluster& /*neighborCluster*/) override {}
  void handleNeighborCorrection(const NeighborCluster& /*neighborCluster*/) override {}
  void printTimeoutMessage(std::chrono::seconds /*timeSinceLastUpdate*/) override {}

  private:
  std::vector<Record> records_;
};

inline void advanceTo(const std::vector<RecordingCluster*>& clusters, double syncTime) {
  for (auto* cluster : clusters) {
    cluster->setSyncTime(syncTime);
    // dereference first due to a clang-tidy recommendation
    (*cluster).reset();
  }
  bool finished = false;
  std::size_t iterations = 0;
  while (!finished) {
    REQUIRE(iterations < 10000);
    ++iterations;
    finished = true;
    for (auto* cluster : clusters) {
      cluster->act();
      finished = finished && cluster->synced();
    }
  }
}

} // namespace stepparams

using namespace stepparams;

TEST_CASE("computeStepContext" * doctest::test_suite("solver")) {
  const auto times = clusterTimes(2.0, 2);

  SUBCASE("No neighbors") {
    const auto context = computeStepContext(times, {});
    CHECK(context.largerNeighborRate == 0);
    CHECK(context.largestTimeStepSize == 2.0);
    CHECK(context.smallerNeighborRate == 0);
    CHECK(context.smallestTimeStepSize == 2.0);
  }

  SUBCASE("Smaller, equal and larger neighbors") {
    std::vector<NeighborCluster> neighbors;
    neighbors.emplace_back(1.0, 1);
    neighbors.emplace_back(2.0, 2);
    neighbors.emplace_back(4.0, 4);
    const auto context = computeStepContext(times, neighbors);
    CHECK(context.largerNeighborRate == 4);
    CHECK(context.largestTimeStepSize == 4.0);
    CHECK(context.smallerNeighborRate == 1);
    CHECK(context.smallestTimeStepSize == 1.0);
  }

  SUBCASE("Only smaller neighbors") {
    std::vector<NeighborCluster> neighbors;
    neighbors.emplace_back(1.0, 1);
    const auto context = computeStepContext(times, neighbors);
    CHECK(context.largerNeighborRate == 0);
    CHECK(context.largestTimeStepSize == 2.0);
    CHECK(context.smallerNeighborRate == 1);
    CHECK(context.smallestTimeStepSize == 1.0);
  }
}

TEST_CASE("computeStepParams" * doctest::test_suite("solver")) {
  SUBCASE("Without a larger neighbor, every step starts anew") {
    auto times = clusterTimes(0.5, 1);
    times.stepsUntilSync = 20;
    const StepContext context{.largerNeighborRate = 0, .largestTimeStepSize = 0.5};
    for (long step = 0; step < 4; ++step) {
      times.stepsSinceLastSync = step;
      times.correctionTime = 0.5 * static_cast<double>(step);
      const auto params = computeStepParams(times, 10.0, context);
      CHECK(params.resetBuffers);
      CHECK(params.subTimeStart == 0.0);
      CHECK(params.time == times.correctionTime);
      CHECK(params.timeStepSize == 0.5);
      CHECK(params.neighborTimeStepSize == 0.5);
      CHECK(params.recurring);
      CHECK(params.substep == 0);
      CHECK(params.neighborSubstepCount == 0);
    }
  }

  SUBCASE("Position inside the step of a neighbor with rate ratio 3") {
    auto times = clusterTimes(0.25, 2);
    times.stepsUntilSync = 80;
    const StepContext context{.largerNeighborRate = 6, .largestTimeStepSize = 0.75};
    for (long step = 0; step < 7; ++step) {
      times.stepsSinceLastSync = 2 * step;
      const auto params = computeStepParams(times, 10.0, context);
      const auto substep = step % 3;
      CHECK(params.resetBuffers == (substep == 0));
      CHECK(params.substep == static_cast<std::size_t>(substep));
      CHECK(params.subTimeStart == 0.25 * static_cast<double>(substep));
      CHECK(params.neighborTimeStepSize == 0.75);
      CHECK(params.recurring);
    }
  }

  SUBCASE("The steps of a smaller neighbor") {
    auto times = clusterTimes(0.75, 6);
    times.stepsSinceLastSync = 6;
    times.stepsUntilSync = 12;
    times.correctionTime = 0.75;
    const StepContext context{
        .largestTimeStepSize = 0.75, .smallerNeighborRate = 2, .smallestTimeStepSize = 0.25};

    // all of them in a whole step
    const auto whole = computeStepParams(times, 1.5, context);
    REQUIRE(whole.neighborSubstepCount == 3);
    for (std::size_t substep = 0; substep < 3; ++substep) {
      CHECK(whole.neighborSubsteps[substep].start == 0.25 * static_cast<double>(substep));
      CHECK(whole.neighborSubsteps[substep].end == 0.25 * static_cast<double>(substep + 1));
    }

    // the last one of a step that a synchronization point cuts off ends there, with none after it
    times.stepsUntilSync = 10;
    const auto cut = computeStepParams(times, 1.125, context);
    CHECK(cut.timeStepSize == doctest::Approx(0.375));
    REQUIRE(cut.neighborSubstepCount == 3);
    CHECK(cut.neighborSubsteps[0].start == 0.0);
    CHECK(cut.neighborSubsteps[0].end == 0.25);
    CHECK(cut.neighborSubsteps[1].start == 0.25);
    CHECK(cut.neighborSubsteps[1].end == doctest::Approx(0.375));
    CHECK(cut.neighborSubsteps[2].start == 0.0);
    CHECK(cut.neighborSubsteps[2].end == 0.0);
  }

  SUBCASE("More steps than a neighbor writes integrals for") {
    constexpr long Rate = MaxSubsteps + 1;
    auto times = clusterTimes(1.0, 1);
    times.stepsUntilSync = 2 * Rate;
    times.stepsSinceLastSync = 2;
    const auto small = computeStepParams(
        times, 2.0 * Rate, StepContext{.largerNeighborRate = Rate, .largestTimeStepSize = Rate});
    CHECK(small.substep == 0);
    CHECK(small.subTimeStart == 2.0);

    auto largeTimes = clusterTimes(Rate, Rate);
    largeTimes.stepsUntilSync = 2 * Rate;
    const auto large = computeStepParams(largeTimes,
                                         2.0 * Rate,
                                         StepContext{.largestTimeStepSize = Rate,
                                                     .smallerNeighborRate = 1,
                                                     .smallestTimeStepSize = 1.0});
    CHECK(large.neighborSubstepCount == 0);
  }

  SUBCASE("The step before the synchronization time is cut off") {
    auto times = clusterTimes(1.0, 1);
    times.correctionTime = 6.5;
    times.stepsSinceLastSync = 1;
    times.stepsUntilSync = 2;
    const auto params = computeStepParams(
        times, 7.0, StepContext{.largerNeighborRate = 2, .largestTimeStepSize = 2.0});
    CHECK(params.timeStepSize == doctest::Approx(0.5));
    CHECK(params.subTimeStart == 1.0);
    CHECK_FALSE(params.resetBuffers);
    // so is the step of the neighbor, which began at 5.5
    CHECK(params.neighborTimeStepSize == doctest::Approx(1.5));
    CHECK_FALSE(params.recurring);
  }

  SUBCASE("The neighbor's step may be cut off inside its first part") {
    auto times = clusterTimes(1.0, 1);
    times.correctionTime = 8.0;
    times.stepsSinceLastSync = 4;
    times.stepsUntilSync = 5;
    const auto params = computeStepParams(
        times, 8.25, StepContext{.largerNeighborRate = 2, .largestTimeStepSize = 2.0});
    CHECK(params.timeStepSize == doctest::Approx(0.25));
    CHECK(params.subTimeStart == 0.0);
    CHECK(params.neighborTimeStepSize == doctest::Approx(0.25));
    CHECK_FALSE(params.recurring);
  }

  SUBCASE("Before the last step of the neighbor, its steps are complete") {
    auto times = clusterTimes(1.0, 1);
    times.stepsUntilSync = 5;
    for (long step = 0; step < 4; ++step) {
      times.stepsSinceLastSync = step;
      times.correctionTime = static_cast<double>(step);
      const auto params = computeStepParams(
          times, 4.5, StepContext{.largerNeighborRate = 2, .largestTimeStepSize = 2.0});
      CHECK(params.neighborTimeStepSize == 2.0);
      CHECK(params.recurring);
    }
  }

  SUBCASE("A complete step does not recur inside a step of the neighbor that is cut off") {
    auto times = clusterTimes(1.0, 1);
    times.stepsUntilSync = 4;
    times.stepsSinceLastSync = 2;
    times.correctionTime = 2.0;
    const auto params = computeStepParams(
        times, 3.5, StepContext{.largerNeighborRate = 2, .largestTimeStepSize = 2.0});
    CHECK(params.timeStepSize == 1.0);
    CHECK(params.neighborTimeStepSize == 1.5);
    CHECK_FALSE(params.recurring);
  }
}

TEST_CASE("Step parameters follow the progress of the neighbors" * doctest::test_suite("solver")) {
  // For each prediction, the step parameters must say the same as the progress of the larger
  // neighbor at that moment. Several synchronization intervals are covered, including ones that
  // do not end on a step boundary of the larger cluster.
  const auto check = [](double dt, long ratio, const std::vector<double>& syncTimes) {
    RecordingCluster small(dt, 1);
    RecordingCluster large(dt * static_cast<double>(ratio), ratio);
    small.connect(large);
    const std::vector<RecordingCluster*> clusters{&small, &large};
    for (const auto syncTime : syncTimes) {
      advanceTo(clusters, syncTime);
    }

    REQUIRE_FALSE(small.records().empty());
    for (const auto& record : small.records()) {
      REQUIRE(record.hasLargerNeighbor);
      CHECK(record.params.resetBuffers == record.resetFromProgress);
      CHECK(record.params.subTimeStart ==
            doctest::Approx(record.subTimeStartFromProgress).epsilon(1e-12));
      CHECK(record.params.neighborTimeStepSize ==
            doctest::Approx(record.neighborSizeFromProgress).epsilon(1e-12));
    }
    std::size_t smallSteps = 0;
    for (const auto& record : large.records()) {
      CHECK_FALSE(record.hasLargerNeighbor);
      CHECK(record.params.resetBuffers);
      CHECK(record.params.subTimeStart == 0.0);
      CHECK(record.params.neighborTimeStepSize == record.params.timeStepSize);

      // the steps of the small cluster, as it makes them
      REQUIRE(record.params.neighborSubstepCount == static_cast<std::size_t>(ratio));
      for (std::size_t substep = 0; substep < record.params.neighborSubstepCount; ++substep) {
        const auto& [start, end] = record.params.neighborSubsteps[substep];
        if (start == end) {
          // cut off
          REQUIRE(substep > 0);
          continue;
        }
        REQUIRE(smallSteps < small.records().size());
        const auto& step = small.records()[smallSteps].params;
        CHECK(step.substep == substep);
        CHECK(record.params.time + start == doctest::Approx(step.time).epsilon(1e-12));
        CHECK(end - start == doctest::Approx(step.timeStepSize).epsilon(1e-12));
        CHECK(start == doctest::Approx(step.subTimeStart).epsilon(1e-12));
        ++smallSteps;
      }
    }
    CHECK(smallSteps == small.records().size());
  };

  SUBCASE("Ratio 2") { check(1.0, 2, {3.0, 7.0, 7.5}); }
  SUBCASE("Ratio 3") { check(1.0, 3, {4.0, 10.0}); }
  SUBCASE("Ratio 4") { check(1.0, 4, {5.0, 7.5, 17.0}); }
  SUBCASE("Ratio 2, inexact time step") { check(0.1, 2, {0.3, 0.7, 1.35}); }
}

} // namespace seissol::unit_test
