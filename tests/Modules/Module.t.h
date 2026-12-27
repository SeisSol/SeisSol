// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Modules/Module.h"
#include "Modules/Modules.h"
#include "TestHelper.h"

#include <cstdint>
namespace seissol::unit_test {

class TestModule : public seissol::Module {
  public:
  ModuleHook state{ModuleHook::NullHook};
  double time{0};

  void postMPIInit() override { state = ModuleHook::PostMPIInit; }

  void preMesh() override { state = ModuleHook::PreMesh; }

  void postMesh() override { state = ModuleHook::PostMesh; }

  void preLtsInit() override { state = ModuleHook::PreLtsInit; }

  void postLtsInit() override { state = ModuleHook::PostLtsInit; }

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
      modules.registerHook(*this, ModuleHook::PreLtsInit);
      modules.registerHook(*this, ModuleHook::PostLtsInit);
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

  modules.callHook<ModuleHook::PreLtsInit>();
  CHECK(mod1.state == ModuleHook::PreLtsInit);
  CHECK(mod2.state == ModuleHook::PostMesh);

  modules.callHook<ModuleHook::PostLtsInit>();
  CHECK(mod1.state == ModuleHook::PostLtsInit);
  CHECK(mod2.state == ModuleHook::PostMesh);

  modules.callHook<ModuleHook::PreModel>();
  CHECK(mod1.state == ModuleHook::PreModel);
  CHECK(mod2.state == ModuleHook::PostMesh);

  modules.callHook<ModuleHook::PostModel>();
  CHECK(mod1.state == ModuleHook::PostModel);
  CHECK(mod2.state == ModuleHook::PostMesh);

  const auto startTime = 1.4;

  modules.callSimulationStartHook(startTime, 1e-14);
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
  module.setSimulationStartTime(0, Tolerance);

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

TEST_CASE("Module: a run that starts later has the synchronization points of one from the start" *
          doctest::test_suite("modules")) {
  constexpr double Tolerance = 1e-9;
  double seventh = 0;
  for (int i = 0; i < 7; ++i) {
    seventh += 0.1;
  }
  CHECK(Module::syncPointAfter(0, 0.1, Tolerance) == 0.1);
  CHECK(Module::syncPointAfter(0.65, 0.1, Tolerance) == seventh);
  // one is over for a run that starts there, up to the tolerance of the run, and none that is
  // still to come
  CHECK(Module::syncPointAfter(seventh, 0.1, Tolerance) == seventh + 0.1);
  CHECK(Module::syncPointAfter(seventh - 1e-10, 0.1, Tolerance) == seventh + 0.1);
  CHECK(Module::syncPointAfter(seventh - 1e-7, 0.1, Tolerance) == seventh);
  // an interval of less than a microsecond, as in a laboratory
  CHECK(Module::syncPointAfter(0, 1e-7, 1e-14) == 1e-7);
  CHECK(Module::syncPointAfter(1e-7, 1e-7, 1e-14) == 2e-7);
  // without an interval, the time itself
  CHECK(Module::syncPointAfter(1.5, 0, Tolerance) == 1.5);

  UnregisteredSyncModule module(0.1);
  module.setSimulationStartTime(0.65, Tolerance);
  CHECK(module.nextSyncPoint() == seventh);
  CHECK_FALSE(module.dueAt(0.65, Tolerance, false));
  CHECK(module.dueAt(0.7, Tolerance, false));
}

} // namespace seissol::unit_test
