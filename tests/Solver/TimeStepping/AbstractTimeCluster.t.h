// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Solver/TimeStepping/AbstractTimeCluster.h"
#include "TestHelper.h"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <vector>
namespace seissol::unit_test {
using namespace time_stepping;

class MockTimeCluster : public time_stepping::AbstractTimeCluster {
  public:
  MockTimeCluster(double maxTimeStepSize, long timeStepRate)
      : AbstractTimeCluster(maxTimeStepSize, timeStepRate, Executor::Host) {}

  // NOLINTNEXTLINE
  MAKE_MOCK0(start, void(void), override);
  // NOLINTNEXTLINE
  MAKE_MOCK0(predict, void(void), override);
  // NOLINTNEXTLINE
  MAKE_MOCK0(correct, void(void), override);
  // NOLINTNEXTLINE
  MAKE_MOCK1(handleAdvancedPredictionTimeMessage, void(const NeighborCluster&), override);
  // NOLINTNEXTLINE
  MAKE_MOCK1(handleAdvancedCorrectionTimeMessage, void(const NeighborCluster&), override);
  // NOLINTNEXTLINE
  MAKE_MOCK1(printTimeoutMessage, void(std::chrono::seconds), override);
};

TEST_CASE("TimeCluster") {
  auto cluster = MockTimeCluster(1.0, 1);
  cluster.setSyncTime(10);
  cluster.reset();

  SUBCASE("Cluster start synced") {
    REQUIRE(cluster.synced());
    REQUIRE(cluster.getState() == ActorState::Synced);
  }

  SUBCASE("Cluster predicts after sync") {
    REQUIRE(cluster.getNextLegalAction() == ActorAction::RestartAfterSync);
    REQUIRE_CALL(cluster, start());
    auto result = cluster.act();
    REQUIRE(result.isStateChanged);
    REQUIRE(cluster.getState() == ActorState::Corrected);

    REQUIRE(cluster.getNextLegalAction() == ActorAction::Predict);
    REQUIRE_CALL(cluster, predict());
    result = cluster.act();
    REQUIRE(result.isStateChanged);
    REQUIRE(cluster.getState() == ActorState::Predicted);
  }
}

TEST_CASE("GTS Timesteping works") {
  const double dt = 1.0;
  const auto numberOfIterations = 10;
  const double endTime = dt * numberOfIterations;
  auto cluster1 = MockTimeCluster(dt, 1);
  auto cluster2 = MockTimeCluster(dt, 1);
  auto clusters = std::vector<MockTimeCluster*>{
      &cluster1,
      &cluster2,
  };

  cluster1.connect(cluster2);

  for (auto* cluster : clusters) {
    cluster->setSyncTime(endTime);

    // derefernce first due to a clang-tidy recommendation
    (*cluster).reset();
  }

  // First, move from synced -> corrected
  for (auto& cluster : clusters) {
    REQUIRE_CALL(*cluster, start());
    cluster->act();
    REQUIRE(cluster->getState() == ActorState::Corrected);
  }

  bool isFinished = false;
  auto iteration = 0;
  while (!isFinished) {
    isFinished = true;

    ALLOW_CALL(cluster1, handleAdvancedCorrectionTimeMessage(ANY(NeighborCluster)));
    ALLOW_CALL(cluster2, handleAdvancedCorrectionTimeMessage(ANY(NeighborCluster)));
    ALLOW_CALL(cluster1, handleAdvancedPredictionTimeMessage(ANY(NeighborCluster)));
    ALLOW_CALL(cluster2, handleAdvancedPredictionTimeMessage(ANY(NeighborCluster)));

    for (auto& cluster : clusters) {
      REQUIRE(cluster->getState() == ActorState::Corrected);
      if (iteration < numberOfIterations) {
        REQUIRE(cluster->getNextLegalAction() == ActorAction::Predict);
        REQUIRE_CALL(*cluster, predict());
        cluster->act();
        REQUIRE(cluster->getState() == ActorState::Predicted);
      } else {
        REQUIRE(cluster->getNextLegalAction() == ActorAction::Sync);
        cluster->act();
        REQUIRE(cluster->getState() == ActorState::Synced);
      }
    }
    for (auto& cluster : clusters) {
      if (!cluster->synced()) {
        REQUIRE_CALL(*cluster, correct());
        REQUIRE(cluster->getNextLegalAction() == ActorAction::Correct);
        cluster->act();
        REQUIRE(cluster->getState() == ActorState::Corrected);
        isFinished = false;
      }
    }
    ++iteration;
  }

  for (auto& cluster : clusters) {
    REQUIRE(cluster->synced());
  }
}

TEST_CASE("LTS Timesteping works") {
  const double dt = 1.0;
  const auto numberOfIterations = 2;
  const double endTime = dt * numberOfIterations;
  auto cluster1 = MockTimeCluster(dt, 1);
  auto cluster2 = MockTimeCluster(2 * dt, 2);
  auto clusters = std::vector<MockTimeCluster*>{
      &cluster1,
      &cluster2,
  };

  cluster1.connect(cluster2);

  for (auto* cluster : clusters) {
    cluster->setSyncTime(endTime);

    // derefernce first due to a clang-tidy recommendation
    (*cluster).reset();
  }

  ALLOW_CALL(cluster1, handleAdvancedCorrectionTimeMessage(ANY(NeighborCluster)));
  ALLOW_CALL(cluster2, handleAdvancedCorrectionTimeMessage(ANY(NeighborCluster)));
  ALLOW_CALL(cluster1, handleAdvancedPredictionTimeMessage(ANY(NeighborCluster)));
  ALLOW_CALL(cluster2, handleAdvancedPredictionTimeMessage(ANY(NeighborCluster)));

  // First, move from synced -> corrected -> predicted
  for (auto& cluster : clusters) {
    REQUIRE_CALL(*cluster, start());
    cluster->act();
    REQUIRE(cluster->getState() == ActorState::Corrected);

    REQUIRE_CALL(*cluster, predict());
    cluster->act();
    REQUIRE(cluster->getState() == ActorState::Predicted);

    // Cluster should now be blocked by progress of other cluster
    REQUIRE(cluster->getNextLegalAction() == ActorAction::Nothing);
  }

  // Now, the second cluster should not be able to predict.
  REQUIRE(cluster2.getNextLegalAction() == ActorAction::Nothing);

  // The first should do: correction -> prediction -> correction
  REQUIRE_CALL(cluster1, correct());
  cluster1.act();
  REQUIRE(cluster1.getState() == ActorState::Corrected);

  REQUIRE_CALL(cluster1, predict());
  cluster1.act();
  REQUIRE(cluster1.getState() == ActorState::Predicted);

  REQUIRE_CALL(cluster1, correct());
  cluster1.act();
  REQUIRE(cluster1.getState() == ActorState::Corrected);

  cluster1.act();
  REQUIRE(cluster1.getState() == ActorState::Synced);

  REQUIRE_CALL(cluster2, correct());
  cluster2.act();
  REQUIRE(cluster2.getState() == ActorState::Corrected);

  cluster2.act();
  REQUIRE(cluster2.getState() == ActorState::Synced);
}

/**
 * Records its steps, and for each of them the start and the size of the step of a larger neighbor,
 * which it takes from the messages of the neighbor as TimeCluster does.
 */
class RecordingTimeCluster : public time_stepping::AbstractTimeCluster {
  public:
  struct Step {
    double start;
    double size;
    double neighborStart;
    double neighborSize;
  };

  RecordingTimeCluster(double maxTimeStepSize, long timeStepRate)
      : AbstractTimeCluster(maxTimeStepSize, timeStepRate, Executor::Host) {}

  [[nodiscard]] const std::vector<Step>& steps() const { return steps_; }

  protected:
  void start() override {}
  void predict() override {}
  void correct() override {
    steps_.push_back(Step{ct_.correctionTime, timeStepSize(), neighborStart_, neighborSize_});
  }
  void handleAdvancedPredictionTimeMessage(const NeighborCluster& neighborCluster) override {
    if (neighborCluster.ct.maxTimeStepSize > ct_.maxTimeStepSize) {
      neighborStart_ = neighborCluster.ct.correctionTime;
      neighborSize_ = neighborCluster.ct.timeStepSize(syncTime_);
    }
  }
  void handleAdvancedCorrectionTimeMessage(const NeighborCluster& /*neighborCluster*/) override {}
  void printTimeoutMessage(std::chrono::seconds /*timeSinceLastUpdate*/) override {}

  private:
  std::vector<Step> steps_;
  double neighborStart_{0};
  double neighborSize_{0};
};

TEST_CASE("A cluster knows the step of a larger neighbor, also where it is cut off") {
  // the synchronization points cut off the last steps of the clusters
  const auto check = [](double dt, long ratio, const std::vector<double>& syncTimes) {
    auto small = RecordingTimeCluster(dt, 1);
    auto large = RecordingTimeCluster(static_cast<double>(ratio) * dt, ratio);
    small.connect(large);

    for (const auto syncTime : syncTimes) {
      for (auto* cluster : {&small, &large}) {
        cluster->setSyncTime(syncTime);
        cluster->reset();
      }
      // the clusters are synchronized at first, too
      int round = 0;
      do {
        small.act();
        large.act();
        ++round;
      } while (!(small.synced() && large.synced()) && round < 1000);
      REQUIRE(small.synced());
      REQUIRE(large.synced());
    }

    const auto cutOff = std::count_if(large.steps().begin(), large.steps().end(), [&](auto& step) {
      return step.size < 0.99 * static_cast<double>(ratio) * dt;
    });
    REQUIRE(cutOff > 0);

    for (const auto& step : small.steps()) {
      // the step of the neighbor in which this one lies
      const auto middle = step.start + step.size / 2;
      const auto neighborStep =
          std::find_if(large.steps().begin(), large.steps().end(), [&](const auto& other) {
            return other.start < middle && middle < other.start + other.size;
          });
      REQUIRE(neighborStep != large.steps().end());
      CHECK(step.neighborStart == neighborStep->start);
      CHECK(step.neighborSize == neighborStep->size);
    }
  };

  SUBCASE("Rate 2") { check(1.0, 2, {3.0, 7.0, 7.5}); }
  SUBCASE("Rate 3") { check(1.0, 3, {4.0, 10.0}); }
  SUBCASE("Rate 2, rounded times") { check(0.1, 2, {0.3, 0.7, 1.35}); }
}

} // namespace seissol::unit_test
