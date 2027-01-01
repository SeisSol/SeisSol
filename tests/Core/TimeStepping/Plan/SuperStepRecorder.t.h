// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Memory/MemoryAllocator.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Plan/SuperStepRecorder.h"

#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::unit_test {

#ifdef ACL_DEVICE

namespace supersteprecorder {

/// The device work of a super-timestep: copies `source` to `target`, through a stream runtime.
class CopyOnDevice {
  public:
  CopyOnDevice()
      : api_(::device::DeviceInstance::instance().api()),
        source_(static_cast<int*>(api_.allocGlobMem(sizeof(int)))),
        target_(static_cast<int*>(api_.allocGlobMem(sizeof(int)))) {
    set(source_, 0);
    set(target_, 0);
  }
  ~CopyOnDevice() {
    api_.syncDevice();
    api_.freeGlobMem(source_);
    api_.freeGlobMem(target_);
    runtime_.dispose();
  }
  CopyOnDevice(const CopyOnDevice&) = delete;
  CopyOnDevice(CopyOnDevice&&) = delete;
  CopyOnDevice& operator=(const CopyOnDevice&) = delete;
  CopyOnDevice& operator=(CopyOnDevice&&) = delete;

  void setSource(int value) { set(source_, value); }

  void enqueue() { api_.copyBetweenAsync(target_, source_, sizeof(int), runtime_.stream()); }

  /// the target, once the device is past everything
  [[nodiscard]] int target() {
    api_.syncDevice();
    int value = -1;
    api_.copyFrom(&value, target_, sizeof(int));
    return value;
  }

  [[nodiscard]] solver::SuperStepRecorder::Runtimes runtimes() { return {&runtime_}; }

  /// whether the work enqueued next waits for the event first (see StreamRuntime::deferWait())
  [[nodiscard]] bool defersWaitFor(const parallel::runtime::Event& event) const {
    return runtime_.defersWaitFor(event);
  }

  /// lets go of the event of the latest replay, as at the end of an epoch
  void enqueueDeferredWait() { runtime_.enqueueDeferredWait(); }

  private:
  static void set(int* target, int value) {
    memory::memcopyTyped(
        target, &value, 1, memory::Memkind::DeviceGlobalMemory, memory::Memkind::Standard);
  }

  ::device::AbstractAPI& api_;
  parallel::runtime::StreamRuntime runtime_;
  int* source_{nullptr};
  int* target_{nullptr};
};

} // namespace supersteprecorder

TEST_CASE("A recorded super-timestep replays its work, on the data of the time of the replay" *
          doctest::test_suite("solver")) {
  using namespace supersteprecorder;
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
  if (!solver::SuperStepRecorder::available()) {
    MESSAGE("this device cannot record graphs; not tested");
    return;
  }

  CopyOnDevice work;
  parallel::runtime::HostActor hostActor;
  solver::SuperStepRecorder recorder(hostActor);
  const solver::SuperStepRecorder::Key key{0.5, 1.0};
  const solver::SuperStepRecorder::Key otherKey{0.25, 1.0};
  CHECK_FALSE(recorder.has(key));

  // a recording only runs once replayed
  work.setSource(1);
  recorder.beginRecording({}, work.runtimes());
  work.enqueue();
  recorder.endRecording(key);
  CHECK(recorder.has(key));
  CHECK_FALSE(recorder.has(otherKey));
  CHECK(work.target() == 0);
  recorder.replay(key, {}, work.runtimes());
  CHECK(work.target() == 1);

  // the work of the runtime waits for the replay only once it gets some
  CHECK(work.defersWaitFor(recorder.lastEvent()));

  // a replay takes the data as it is then
  work.setSource(2);
  recorder.beginReplay(work.runtimes());
  recorder.replay(key, {}, work.runtimes());
  CHECK(work.target() == 2);

  // the next work of the runtime waits for the replay
  CHECK(work.defersWaitFor(recorder.lastEvent()));
  work.enqueue();
  CHECK_FALSE(work.defersWaitFor(recorder.lastEvent()));
  CHECK(work.target() == 2);

  // launched once, a recording runs, but is not kept
  work.setSource(3);
  recorder.beginRecording({}, work.runtimes());
  work.enqueue();
  recorder.endRecordingAndLaunch({}, work.runtimes());
  CHECK(work.target() == 3);
  CHECK_FALSE(recorder.has(otherKey));

  // an epoch that has replayed a recording keeps it; the next one without a replay lets it go
  work.enqueueDeferredWait();
  recorder.forgetUnused();
  CHECK(recorder.has(key));
  recorder.forgetUnused();
  CHECK_FALSE(recorder.has(key));

  recorder.dispose();
}

#endif

} // namespace seissol::unit_test
