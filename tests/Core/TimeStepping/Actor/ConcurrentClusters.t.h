// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Plan/TimeSteppingPlan.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <memory>
#include <random>
#include <set>
#include <utility>
#include <vector>

namespace seissol::unit_test {
using namespace seissol::solver;

namespace concurrentclusters {

/**
 * A device with one stream per cluster. The clusters only enqueue their actions; the device runs
 * them later, in any order that keeps the order of each stream and the event waits. Whenever an
 * action runs, the rules of the actor model are checked against what the device has run so far.
 */
class SimulatedDevice {
  public:
  struct Cluster {
    long rate;
    long stepsUntilSync{0};
    DataReadiness readiness;
    std::vector<std::size_t> neighbors;
    long predictions{0};
    long corrections{0};
    //! the corrections whose first part, which only needs the cells, has run
    long begun{0};
  };

  //! the parts of the work of an action: a correction of cells may start before the faces are done
  enum class Part { All, WithoutFaces, Faces };

  std::vector<Cluster> clusters;
  std::size_t violations{0};
  //! the corrections of cells that began before their faces were done
  std::size_t ahead{0};

  void enqueue(std::size_t cluster,
               ActorAction action,
               std::vector<std::uintptr_t> waits,
               std::uintptr_t event,
               Part part = Part::All,
               bool outputs = false) {
    queues_.resize(clusters.size());
    queues_[cluster].push_back({.action = action,
                                .waits = std::move(waits),
                                .event = event,
                                .part = part,
                                .outputs = outputs});
  }

  /**
   * Runs one action whose waits have completed, chosen at random. Returns false if there is none.
   */
  bool runOne(std::mt19937& random) {
    std::vector<std::size_t> runnable;
    for (std::size_t cluster = 0; cluster < queues_.size(); ++cluster) {
      if (!queues_[cluster].empty() &&
          std::all_of(queues_[cluster].front().waits.begin(),
                      queues_[cluster].front().waits.end(),
                      [&](auto event) { return completed_.count(event) > 0; })) {
        runnable.push_back(cluster);
      }
    }
    if (runnable.empty()) {
      return false;
    }
    const auto cluster =
        runnable[std::uniform_int_distribution<std::size_t>(0, runnable.size() - 1)(random)];
    const auto item = queues_[cluster].front();
    queues_[cluster].pop_front();
    run(cluster, item);
    completed_.insert(item.event);
    return true;
  }

  void drain(std::mt19937& random) {
    while (runOne(random)) {
    }
  }

  void resetInterval() {
    for (auto& cluster : clusters) {
      cluster.predictions = 0;
      cluster.corrections = 0;
      cluster.begun = 0;
    }
  }

  private:
  struct Item {
    ActorAction action;
    std::vector<std::uintptr_t> waits;
    std::uintptr_t event;
    Part part;
    //! the work samples outputs on the faces, which read the unknowns of the cells next to them
    bool outputs;
  };

  void run(std::size_t index, const Item& item) {
    const auto action = item.action;
    auto& cluster = clusters[index];
    // the prediction of a face cluster does nothing; its correction (the face work) writes the data
    // of the faces, which the corrections of the cells read
    const bool face = cluster.readiness == DataReadiness::AfterCorrection;
    if (action == ActorAction::Predict && face) {
      cluster.predictions += cluster.rate;
    } else if (action == ActorAction::Predict) {
      // the neighbors must have read what this prediction overwrites
      for (const auto neighbor : cluster.neighbors) {
        const auto& other = clusters[neighbor];
        const auto next = std::min(other.corrections + other.rate, other.stepsUntilSync);
        if (cluster.predictions >= next) {
          ++violations;
        }
      }
      cluster.predictions += cluster.rate;
    } else {
      // the cells must have read the face data of the step before, which the face work overwrites
      for (const auto neighbor : face ? cluster.neighbors : std::vector<std::size_t>{}) {
        const auto& other = clusters[neighbor];
        if (other.corrections < cluster.corrections && other.stepsUntilSync > other.corrections) {
          ++violations;
        }
        // the unknowns at the start of the step, before the cells begin to correct it
        if (item.outputs && other.begun > cluster.corrections) {
          ++violations;
        }
      }
      // the neighbors must have provided what this correction reads
      for (const auto neighbor : cluster.neighbors) {
        const auto& other = clusters[neighbor];
        const bool cells = other.readiness == DataReadiness::AfterPrediction;
        const auto provided = cells ? other.predictions : other.corrections;
        if (other.stepsUntilSync > provided && cluster.predictions > provided) {
          if (item.part == Part::All || cells == (item.part == Part::WithoutFaces)) {
            ++violations;
          } else if (item.part == Part::WithoutFaces) {
            ++ahead;
          }
        }
      }
      if (item.part != Part::Faces) {
        cluster.begun += cluster.rate;
      }
      if (item.part != Part::WithoutFaces) {
        cluster.corrections += cluster.rate;
      }
    }
  }

  std::vector<std::deque<Item>> queues_;
  std::set<std::uintptr_t> completed_;
};

class EnqueueingCluster : public AbstractTimeCluster {
  public:
  /// with `nodes`, the events are the nodes of a graph that is being built (as while recording);
  /// with `ahead`, the corrections of cells start before the faces are done
  EnqueueingCluster(std::size_t index,
                    long timeStepRate,
                    DataReadiness readiness,
                    SimulatedDevice& device,
                    std::uintptr_t& nextEvent,
                    bool nodes,
                    bool ahead)
      : AbstractTimeCluster(static_cast<double>(timeStepRate), timeStepRate), index_(index),
        readiness_(readiness), device_(device), nextEvent_(nextEvent), nodes_(nodes),
        ahead_(ahead) {
    setConcurrent(true);
  }

  [[nodiscard]] DataReadiness dataReadiness() const override { return readiness_; }

  protected:
  void start() override {}
  void predict() override {
    action_ = ActorAction::Predict;
    if (actionAccess(ActorAction::Predict) == DataAccess::None) {
      // the device keeps the books of the prediction, which neither waits nor has an event
      device_.enqueue(index_, action_, {}, nextEvent_++);
    }
  }
  void correct() override {
    action_ = ActorAction::Correct;
    if (correctsAheadOfFaces()) {
      device_.enqueue(index_, action_, waits_, nextEvent_++, SimulatedDevice::Part::WithoutFaces);
      waits_.clear();
      waitForFaces();
      part_ = SimulatedDevice::Part::Faces;
    } else {
      part_ = SimulatedDevice::Part::All;
    }
  }

  [[nodiscard]] bool correctsAheadOfFaces() const override {
    return ahead_ && readiness_ == DataReadiness::AfterPrediction && !facesSampleOutputs();
  }

  // every third step samples outputs
  StepWork prepare(ActorAction action) override {
    StepWork work;
    work.outputs = action == ActorAction::Correct && numberOfTimeSteps_ % 3 == 1;
    return work;
  }

  // as the face clusters of the solver (see FaceCluster)
  [[nodiscard]] DataAccess dataAccess(ActorAction action) const override {
    if (readiness_ == DataReadiness::AfterCorrection) {
      return action == ActorAction::Predict ? DataAccess::None : DataAccess::ReadWrite;
    }
    return AbstractTimeCluster::dataAccess(action);
  }

  void handleNeighborPrediction(const NeighborCluster& /*neighbor*/) override {}
  void handleNeighborCorrection(const NeighborCluster& /*neighbor*/) override {}
  void printTimeoutMessage(std::chrono::seconds /*timeSinceLastUpdate*/) override {}

  ActorEvent recordActionEvent() override {
    const auto event = nextEvent_++;
    const bool correction = action_ == ActorAction::Correct;
    device_.enqueue(index_,
                    action_,
                    waits_,
                    event,
                    correction ? part_ : SimulatedDevice::Part::All,
                    stepWork_.outputs);
    waits_.clear();
    if (nodes_) {
      // a node, which has no device event (see parallel::runtime::Event)
      return ActorEvent(&device_, event);
    }
    // the simulated device names its events by numbers
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    return ActorEvent(reinterpret_cast<void*>(event));
  }

  void waitForEvent(const ActorEvent& event) override {
    waits_.push_back(event.graph() != nullptr ? event.node()
                                              : reinterpret_cast<std::uintptr_t>(event.get()));
  }

  private:
  std::size_t index_;
  DataReadiness readiness_;
  SimulatedDevice& device_;
  std::uintptr_t& nextEvent_;
  ActorAction action_{ActorAction::Nothing};
  std::vector<std::uintptr_t> waits_;
  SimulatedDevice::Part part_{SimulatedDevice::Part::All};
  bool nodes_{false};
  bool ahead_{false};
};

/**
 * Cell and face clusters of one process, connected as the time manager connects them.
 */
struct ConcurrentLayout {
  SimulatedDevice device;
  std::uintptr_t nextEvent{1};
  std::vector<std::unique_ptr<EnqueueingCluster>> clusters;
  bool nodes{false};
  bool ahead{false};

  ConcurrentLayout(std::size_t clusterCount,
                   long ratio,
                   std::mt19937& random,
                   bool accessEvents = false,
                   bool nodes = false,
                   bool ahead = false)
      : nodes(nodes), ahead(ahead) {
    std::bernoulli_distribution withFaces(0.6);
    std::vector<std::size_t> cells;
    std::vector<long> cellCluster;
    long rate = 1;
    for (std::size_t cluster = 0; cluster < clusterCount; ++cluster) {
      const auto interior = add(rate, DataReadiness::AfterPrediction, ActorPriority::Low);
      const auto copy = add(rate, DataReadiness::AfterPrediction, ActorPriority::High);
      for (const auto cell : {interior, copy}) {
        for (std::size_t i = 0; i < cells.size(); ++i) {
          if (static_cast<long>(cluster) - cellCluster[i] <= 1) {
            connect(cell, cells[i]);
          }
        }
        cells.push_back(cell);
        cellCluster.push_back(static_cast<long>(cluster));
      }
      if (withFaces(random)) {
        const auto face = add(rate, DataReadiness::AfterCorrection, ActorPriority::Low);
        connect(face, interior);
        connect(face, copy);
      }
      if (withFaces(random)) {
        const auto face = add(rate, DataReadiness::AfterCorrection, ActorPriority::High);
        connect(face, copy);
      }
      rate *= ratio;
    }
    for (auto& cluster : clusters) {
      cluster->setAccessEvents(accessEvents);
    }
  }

  std::size_t add(long rate, DataReadiness readiness, ActorPriority priority) {
    const auto index = clusters.size();
    clusters.push_back(std::make_unique<EnqueueingCluster>(
        index, rate, readiness, device, nextEvent, nodes, ahead));
    clusters.back()->setPriority(priority);
    device.clusters.push_back(
        {.rate = rate, .stepsUntilSync = 0, .readiness = readiness, .neighbors = {}});
    return index;
  }

  void connect(std::size_t a, std::size_t b) {
    clusters[a]->connect(*clusters[b]);
    device.clusters[a].neighbors.push_back(b);
    device.clusters[b].neighbors.push_back(a);
  }
};

/**
 * Enqueues all steps up to each synchronization point, either along the plan or whenever a cluster
 * is ready (in random order), while the simulated device runs behind at random. Returns the number
 * of actions the device ran before their data was ready or while it was still being read.
 */
inline std::size_t runConcurrently(ConcurrentLayout& layout,
                                   const std::vector<long>& syncTimes,
                                   bool alongPlan,
                                   std::mt19937& random) {
  std::bernoulli_distribution deviceRuns(0.5);
  auto& device = layout.device;
  for (const auto syncTime : syncTimes) {
    for (auto& cluster : layout.clusters) {
      cluster->setSyncTime(static_cast<double>(syncTime));
      (*cluster).reset();
    }
    device.resetInterval();
    std::vector<PlannedCluster> planned;
    for (std::size_t i = 0; i < layout.clusters.size(); ++i) {
      auto& cluster = *layout.clusters[i];
      REQUIRE(cluster.getNextLegalAction() == ActorAction::RestartAfterSync);
      cluster.act();
      device.clusters[i].stepsUntilSync = cluster.getStepsUntilSync();
      planned.push_back({.timeStepRate = cluster.getTimeStepRate(),
                         .stepsUntilSync = cluster.getStepsUntilSync(),
                         .dataReadiness = cluster.dataReadiness(),
                         .priority = cluster.getPriority()});
    }

    if (alongPlan) {
      for (const auto& step : planTimeSteps(planned)) {
        auto& cluster = *layout.clusters[step.cluster];
        REQUIRE(cluster.getNextLegalAction() == step.action);
        cluster.act();
        while (deviceRuns(random) && device.runOne(random)) {
        }
      }
    } else {
      std::vector<std::size_t> order(layout.clusters.size());
      for (std::size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
      }
      bool acted = true;
      while (acted) {
        acted = false;
        std::shuffle(order.begin(), order.end(), random);
        for (const auto i : order) {
          auto& cluster = *layout.clusters[i];
          const auto action = cluster.getNextLegalAction();
          if (action == ActorAction::Predict || action == ActorAction::Correct) {
            cluster.act();
            acted = true;
          }
          while (deviceRuns(random) && device.runOne(random)) {
          }
        }
      }
    }

    for (auto& cluster : layout.clusters) {
      REQUIRE(cluster->getNextLegalAction() == ActorAction::Sync);
      cluster->act();
    }
    // the synchronization point waits for the device
    device.drain(random);
  }
  return device.violations;
}

class CountingCluster : public AbstractTimeCluster {
  public:
  explicit CountingCluster(long timeStepRate)
      : AbstractTimeCluster(static_cast<double>(timeStepRate), timeStepRate) {}

  std::size_t prepared{0};
  std::size_t enqueued{0};

  protected:
  StepWork prepare(ActorAction /*action*/) override {
    ++prepared;
    return {};
  }
  void start() override {}
  void predict() override { ++enqueued; }
  void correct() override { ++enqueued; }
  void handleNeighborPrediction(const NeighborCluster& /*neighbor*/) override {}
  void handleNeighborCorrection(const NeighborCluster& /*neighbor*/) override {}
  void printTimeoutMessage(std::chrono::seconds /*timeSinceLastUpdate*/) override {}
};

} // namespace concurrentclusters

using namespace concurrentclusters;

TEST_CASE("Without device work, the clusters only keep the books" * doctest::test_suite("solver")) {
  CountingCluster small(1);
  CountingCluster large(2);
  small.connect(large);
  std::vector<CountingCluster*> clusters{&small, &large};

  for (const auto& [syncTime, deviceWork] :
       std::vector<std::pair<long, bool>>{{5, false}, {9, true}}) {
    for (auto* cluster : clusters) {
      cluster->setSyncTime(static_cast<double>(syncTime));
      cluster->reset();
      cluster->setDeviceWork(deviceWork);
      cluster->prepared = 0;
      cluster->enqueued = 0;
    }
    std::vector<PlannedCluster> planned;
    for (auto* cluster : clusters) {
      REQUIRE(cluster->getNextLegalAction() == ActorAction::RestartAfterSync);
      cluster->act();
      planned.push_back({.timeStepRate = cluster->getTimeStepRate(),
                         .stepsUntilSync = cluster->getStepsUntilSync(),
                         .dataReadiness = cluster->dataReadiness(),
                         .priority = cluster->getPriority()});
    }
    for (const auto& step : planTimeSteps(planned)) {
      auto& cluster = *clusters[step.cluster];
      REQUIRE(cluster.getNextLegalAction() == step.action);
      cluster.act();
    }
    for (auto* cluster : clusters) {
      REQUIRE(cluster->getNextLegalAction() == ActorAction::Sync);
      cluster->act();
      CHECK(cluster->synced());
      // two actions per step, each with its host part; the device part only with device work
      const auto steps = (cluster->getStepsUntilSync() + cluster->getTimeStepRate() - 1) /
                         cluster->getTimeStepRate();
      CHECK(cluster->prepared == static_cast<std::size_t>(2 * steps));
      CHECK(cluster->enqueued == (deviceWork ? cluster->prepared : 0));
    }
  }
}

TEST_CASE("Concurrent clusters wait for their neighbors on the device" *
          doctest::test_suite("solver")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 random(2468);
  // waiting for the latest action of each neighbor, or only for its latest writes before reading
  // and for its latest reads before writing; with events of the device, or with the nodes of a
  // graph that is being built (as while recording super-timesteps); and with corrections of cells
  // that start before their faces are done, unless these sample outputs
  struct Variant {
    bool accessEvents;
    bool nodes;
    bool ahead;
  };
  for (const auto& variant : {Variant{.accessEvents = false, .nodes = false, .ahead = false},
                              Variant{.accessEvents = true, .nodes = false, .ahead = false},
                              Variant{.accessEvents = true, .nodes = true, .ahead = false},
                              Variant{.accessEvents = false, .nodes = false, .ahead = true},
                              Variant{.accessEvents = true, .nodes = false, .ahead = true},
                              Variant{.accessEvents = true, .nodes = true, .ahead = true}}) {
    // no structured binding: Clang 18 cannot capture one where OpenMP is on, as CAPTURE does
    const bool accessEvents = variant.accessEvents;
    const bool nodes = variant.nodes;
    const bool ahead = variant.ahead;
    for (const auto alongPlan : {true, false}) {
      std::size_t violations = 0;
      std::size_t begunAhead = 0;
      for (int trial = 0; trial < 200; ++trial) {
        std::uniform_int_distribution<std::size_t> clusterCount(1, 4);
        std::uniform_int_distribution<long> ratio(2, 3);
        std::uniform_int_distribution<long> interval(1, 30);
        ConcurrentLayout layout(
            clusterCount(random), ratio(random), random, accessEvents, nodes, ahead);
        std::vector<long> syncTimes;
        long time = 0;
        for (int i = 0; i < 3; ++i) {
          time += interval(random);
          syncTimes.push_back(time);
        }
        CAPTURE(accessEvents);
        CAPTURE(nodes);
        CAPTURE(ahead);
        CAPTURE(alongPlan);
        CAPTURE(trial);
        const auto trialViolations = runConcurrently(layout, syncTimes, alongPlan, random);
        CHECK(trialViolations == 0);
        violations += trialViolations;
        begunAhead += layout.device.ahead;
      }
      CHECK(violations == 0);
      CHECK((begunAhead > 0) == ahead);
    }
  }
}

} // namespace seissol::unit_test
