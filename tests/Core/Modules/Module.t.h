// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "TestHelper.h"

#include <cstddef>
#include <cstdint>
#include <vector>
namespace seissol::unit_test {

class TestModule : public seissol::Module {
  public:
  ModuleHook state{ModuleHook::NullHook};
  double time{0};

  void postMPIInit() override { state = ModuleHook::PostMPIInit; }

  void preMesh() override { state = ModuleHook::PreMesh; }

  void postMesh() override { state = ModuleHook::PostMesh; }

  void preModel() override { state = ModuleHook::PreModel; }

  void postModel() override { state = ModuleHook::PostModel; }

  void simulationStart(std::optional<double> time) override {
    state = ModuleHook::SimulationStart;
    this->time = time.value_or(0);
  }

  void syncPoint(double time) override {
    state = ModuleHook::SynchronizationPoint;
    this->time = time;
  }

  void simulationEnd() override { state = ModuleHook::SimulationEnd; }

  void shutdown() override { state = ModuleHook::Shutdown; }

  TestModule(Modules& modules, bool regAll, double interval) {
    setSyncInterval(interval);

    if (regAll) {
      modules.registerHook(*this, ModuleHook::PostMPIInit);
      modules.registerHook(*this, ModuleHook::PreMesh);
    }

    modules.registerHook(*this, ModuleHook::PostMesh);

    if (regAll) {
      modules.registerHook(*this, ModuleHook::PreModel);
      modules.registerHook(*this, ModuleHook::PostModel);
    }

    modules.registerHook(*this, ModuleHook::SimulationStart);
    modules.registerHook(*this, ModuleHook::SynchronizationPoint);
    modules.registerHook(*this, ModuleHook::SimulationEnd);
    modules.registerHook(*this, ModuleHook::Shutdown);
  }
};

class SyncOnlyModule : public seissol::Module {
  public:
  ModuleHook state{ModuleHook::NullHook};
  double time{0};
  SyncOnlyModule(Modules& modules, double interval) {
    setSyncInterval(interval);
    modules.registerHook(*this, ModuleHook::SynchronizationPoint);
  }
  void syncPoint(double time) override {
    state = ModuleHook::SynchronizationPoint;
    this->time = time;
  }
};

TEST_CASE("Module runthrough" * doctest::test_suite("modules")) {
  // declared first, so that it outlives every module registered with it
  Modules modules;

  TestModule mod1(modules, true, 2);
  TestModule mod2(modules, false, 3);
  SyncOnlyModule syncOnly(modules, 1000);
  SyncOnlyModule syncOnlyShort(modules, 2);

  modules.callHook<ModuleHook::PostMPIInit>();
  CHECK(mod1.state == ModuleHook::PostMPIInit);
  CHECK(mod2.state == ModuleHook::NullHook);

  modules.callHook<ModuleHook::PreMesh>();
  CHECK(mod1.state == ModuleHook::PreMesh);
  CHECK(mod2.state == ModuleHook::NullHook);

  modules.callHook<ModuleHook::PostMesh>();
  CHECK(mod1.state == ModuleHook::PostMesh);
  CHECK(mod2.state == ModuleHook::PostMesh);

  modules.callHook<ModuleHook::PreModel>();
  CHECK(mod1.state == ModuleHook::PreModel);
  CHECK(mod2.state == ModuleHook::PostMesh);

  modules.callHook<ModuleHook::PostModel>();
  CHECK(mod1.state == ModuleHook::PostModel);
  CHECK(mod2.state == ModuleHook::PostMesh);

  const auto startTime = 1.4;

  modules.callSimulationStartHook(startTime);
  CHECK(mod1.state == ModuleHook::SimulationStart);
  CHECK(mod2.state == ModuleHook::SimulationStart);

  // exact comparison is ok here
  CHECK(mod1.time == startTime);
  CHECK(mod2.time == startTime);
  CHECK(mod1.state == ModuleHook::SimulationStart);
  CHECK(mod2.state == ModuleHook::SimulationStart);
  CHECK(syncOnly.state == ModuleHook::NullHook);
  CHECK(syncOnlyShort.state == ModuleHook::NullHook);

  // exact comparison is ok here
  CHECK(mod1.time == startTime);
  CHECK(mod2.time == startTime);
  CHECK(syncOnly.time == 0);
  CHECK(syncOnlyShort.time == 0);

  // Regression check: modules that register only for synchronization points
  // must still receive their initial schedule via setSimulationStartTime().
  // Without that, nextSyncPoint_ would remain at 0 and could cause a 0s->0s step.
  CHECK(syncOnly.potentialSyncPoint(startTime, 1e-14, false) == AbsApprox(1000));
  CHECK(syncOnlyShort.potentialSyncPoint(startTime, 1e-14, false) == AbsApprox(2.0));
  CHECK(syncOnly.state == ModuleHook::NullHook);
  CHECK(syncOnlyShort.state == ModuleHook::NullHook);
  CHECK(syncOnly.time == 0);
  CHECK(syncOnlyShort.time == 0);

  const std::vector<int32_t> expectedTimes{2, 3, 4, 6, 8, 9, 10, 12, 14, 15};

  double time = startTime;
  double mod1Time = startTime;
  double mod2Time = startTime;
  double syncOnlyShortTime = 0;

  // first check; noone will be called
  time = modules.callSyncHook(time, 1e-14, false);
  REQUIRE(syncOnly.state == ModuleHook::NullHook);
  REQUIRE(syncOnlyShort.state == ModuleHook::NullHook);
  REQUIRE(syncOnly.time == 0);
  REQUIRE(syncOnlyShort.time == 0);

  for (const auto expectedTime : expectedTimes) {
    CHECK(time == AbsApprox(expectedTime));

    if (expectedTime % 2 == 0) {
      mod1Time = expectedTime;
    }
    if (expectedTime % 3 == 0) {
      mod2Time = expectedTime;
    }
    if (expectedTime % 2 == 0) {
      syncOnlyShortTime = expectedTime;
    }

    time = modules.callSyncHook(time, 1e-14, false);

    // exact comparison is ok here (or rather, _should_ be)

    CHECK(mod1.time == mod1Time);
    CHECK(mod2.time == mod2Time);

    if (mod1Time > startTime) {
      CHECK(mod1.state == ModuleHook::SynchronizationPoint);
    }
    if (mod2Time > startTime) {
      CHECK(mod2.state == ModuleHook::SynchronizationPoint);
    }

    REQUIRE(syncOnly.state == ModuleHook::NullHook);
    REQUIRE(syncOnly.time == 0);

    REQUIRE(syncOnlyShort.time == AbsApprox(syncOnlyShortTime));
    if (syncOnlyShortTime > 0) {
      REQUIRE(syncOnlyShort.state == ModuleHook::SynchronizationPoint);
    } else {
      REQUIRE(syncOnlyShort.state == ModuleHook::NullHook);
    }
  }

  modules.callHook<ModuleHook::SimulationEnd>();
  CHECK(mod1.state == ModuleHook::SimulationEnd);
  CHECK(mod2.state == ModuleHook::SimulationEnd);

  modules.callHook<ModuleHook::Shutdown>();
  CHECK(mod1.state == ModuleHook::Shutdown);
  CHECK(mod2.state == ModuleHook::Shutdown);
}

// a module that does not register for any hook, so that the hooks of the other test cases are left
// alone
class UnregisteredSyncModule : public seissol::Module {
  public:
  int calls{0};
  explicit UnregisteredSyncModule(double interval) { setSyncInterval(interval); }
  void syncPoint(double /*time*/) override { ++calls; }
};

TEST_CASE("Module: dueAt decides as potentialSyncPoint, without side effects" *
          doctest::test_suite("modules")) {
  constexpr double Tolerance = 1e-12;
  UnregisteredSyncModule module(2);
  module.setSimulationStartTime(0);

  // between two synchronization points
  CHECK_FALSE(module.dueAt(1, Tolerance, false));
  module.potentialSyncPoint(1, Tolerance, false);
  CHECK(module.calls == 0);

  // at one, as often as asked
  CHECK(module.dueAt(2, Tolerance, false));
  CHECK(module.dueAt(2, Tolerance, false));
  CHECK(module.calls == 0);
  module.potentialSyncPoint(2, Tolerance, false);
  CHECK(module.calls == 1);

  // a second time at the same point is none
  CHECK_FALSE(module.dueAt(2, Tolerance, false));
  CHECK_FALSE(module.dueAt(2, Tolerance, true));
  module.potentialSyncPoint(2, Tolerance, false);
  CHECK(module.calls == 1);

  // forced in between, and the next one
  CHECK_FALSE(module.dueAt(3, Tolerance, false));
  CHECK(module.dueAt(3, Tolerance, true));
  CHECK(module.dueAt(4, Tolerance, false));

  // a module that does not say what it reads reads everything
  CHECK(module.hostData().isEverything());
}

namespace modulestest {
// a module with synchronization points besides those of its interval, which notes when it had one
class ExtraSyncModule : public seissol::Module {
  public:
  std::vector<double> times;
  ExtraSyncModule(double interval, const std::vector<double>& extra) {
    setSyncInterval(interval);
    addExtraSyncPoints(extra);
  }
  void syncPoint(double time) override { times.push_back(time); }

  // goes from one synchronization point to the next, as the simulator does
  void run(double startTime, double endTime, double tolerance) {
    setSimulationStartTime(startTime);
    double time = potentialSyncPoint(startTime, 0, false);
    while (time < endTime) {
      const double next = potentialSyncPoint(time, tolerance, false);
      // (or else the simulator stops with an error)
      REQUIRE(next > time + tolerance);
      time = next;
    }
  }
};
} // namespace modulestest

TEST_CASE("Module: synchronization points besides those of the interval" *
          doctest::test_suite("modules")) {
  constexpr double Tolerance = 1e-9;
  const auto check = [](const std::vector<double>& times, const std::vector<double>& expected) {
    REQUIRE(times.size() == expected.size());
    for (std::size_t i = 0; i < times.size(); ++i) {
      CHECK(times[i] == AbsApprox(expected[i]));
    }
  };

  // in any order, and without moving the points of the interval
  modulestest::ExtraSyncModule between(1, {2.75, 0.5, 2.25});
  between.run(0, 4.5, Tolerance);
  check(between.times, {0.5, 1, 2, 2.25, 2.75, 3, 4});

  // one next to a point of the interval, or to another one, makes no second one; 0.1 + 0.1 + 0.1 is
  // not 0.3
  modulestest::ExtraSyncModule same(0.1, {0.3, 0.15, 0.15, 0.15 + 1e-12, 0});
  same.run(0, 0.45, Tolerance);
  check(same.times, {0.1, 0.15, 0.2, 0.3, 0.4});

  // without an interval in reach
  modulestest::ExtraSyncModule only(1e100, {0.5, 2});
  only.run(0, 10, Tolerance);
  check(only.times, {0.5, 2});

  // a run that goes on from a checkpoint has those up to it behind it, also if the checkpoint is a
  // rounding error off
  modulestest::ExtraSyncModule resumed(1, {0.5, 1.5, 1.75});
  resumed.run(1.5 - 1e-13, 2.5, Tolerance);
  check(resumed.times, {1.75, 2});
}

/// A module that takes part in the synchronization points of the others.
class FollowingModule : public seissol::Module {
  public:
  std::vector<double> times;

  explicit FollowingModule(Modules& modules) {
    followSyncPoints();
    modules.registerHook(*this, ModuleHook::SynchronizationPoint);
  }

  void syncPoint(double time) override { times.push_back(time); }
};

TEST_CASE("A module follows the synchronization points of others and adds none" *
          doctest::test_suite("modules")) {
  Modules modules;
  FollowingModule follower(modules);
  SyncOnlyModule leader(modules, 2);

  constexpr double Tolerance = 1e-14;
  modules.callSimulationStartHook({});
  // not at the start
  CHECK(modules.callSyncHook(0, Tolerance, false) == AbsApprox(2));
  CHECK(follower.times.empty());

  CHECK(modules.callSyncHook(2, Tolerance, false) == AbsApprox(4));
  CHECK(modules.callSyncHook(4, Tolerance, false) == AbsApprox(6));
  CHECK(follower.times == std::vector<double>{2, 4});
  CHECK(leader.time == AbsApprox(4));

  // at the end of the run, once
  modules.callSyncHook(5, Tolerance, true);
  modules.callSyncHook(5, Tolerance, true);
  CHECK(follower.times == std::vector<double>{2, 4, 5});
  CHECK(leader.time == AbsApprox(5));
}

} // namespace seissol::unit_test
