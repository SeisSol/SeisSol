// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_MODULES_MODULES_H_
#define SEISSOL_SRC_CORE_MODULES_MODULES_H_

#include "Core/Memory/HostData.h"
#include "Module.h"

#include <array>
#include <async/as/Pin.h>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <utils/logger.h>
#include <vector>

namespace seissol {

class OutputWorker;

/// The order in which a hook calls its modules: from the smallest value (`Max`) to the largest
/// (`Min`), and those of the same priority in the order they registered in.
enum class ModulePriority : int {
  Max = std::numeric_limits<int>::min(),
  Highest = -10000,
  Higher = -1000,
  High = -100,
  Default = 0,
  Low = 100,
  Lower = 1000,
  Lowest = 10000,
  Min = std::numeric_limits<int>::max()
};

/**
 * Possible hooks for modules
 *
 * To add a new hook, add an additional enum entry here, add the corresponding function to Module,
 * add an instance of `Modules::call` for it (MODULES_CALL_INSTANCE in Modules.cpp), and update
 * `Modules::strHook`.
 *
 * @warning The order of the hooks has to be the same they are called in SeisSol.
 */
enum class ModuleHook : int {
  NullHook = -1,
  PostMPIInit = 0,
  PreMesh = 1,
  PostMesh = 2,
  PreLtsInit = 3,
  PostLtsInit = 4,
  PreModel = 5,
  PostModel = 6,
  /**
   * Called when the simulation starts, also from a checkpoint (see Module::simulationStart()).
   */
  SimulationStart = 7,
  /**
   * Global synchronization point during simulation
   *
   * Registering for this hook requires setting the update interval.
   */
  SynchronizationPoint = 8,
  SimulationEnd = 9,
  Shutdown = 10,
  FirstHook = PostMPIInit,
  MaxInitHooks = SimulationStart + 1,
  MaxHooks = Shutdown + 1
};

/**
 * The modules of a run, and the hooks that call them.
 *
 * It holds non-owning pointers to the modules that register with it, so they have to live for as
 * long as hooks get called, and as the thread of the outputs runs.
 */
class Modules {
  public:
  Modules();
  ~Modules();

  /**
   * Register a module for a hook.
   *
   * Only permitted before the initialization phase has passed the hook in question.
   */
  void registerHook(Module& module,
                    ModuleHook hook,
                    ModulePriority priority = ModulePriority::Default);

  template <ModuleHook Hook>
  void callHook() {
    for (auto& [_, module] : hooks_[static_cast<size_t>(Hook)]) {
      call<Hook>(module);
    }

    nextHook_ = static_cast<ModuleHook>(static_cast<int>(Hook) + 1);
  }

  /**
   * Calls the modules that have a synchronization point at `currentTime`; on the thread of the
   * outputs, if there is one and all of them can (see startOutputWorker()).
   *
   * @param currentTime The current simulation time.
   * @param timeTolerance The time tolerance for time comparison
   * @param forceSyncPoint Whether all modules have a synchronization point here, also those whose
   * next one is later (e.g. at the end of the simulation); one that had a synchronization point
   * here already has no second one.
   * @param awaitHostData What completes the copies of the data to the host (see hostDataAt()), if
   * anything; called before the synchronization point gets processed, on the thread that does that.
   * @return The next synchronization point
   *
   * @todo The time tolerance is global constant, maybe not necessary to pass it here
   */
  double callSyncHook(double currentTime,
                      double timeTolerance,
                      bool forceSyncPoint = false,
                      const std::function<void()>& awaitHostData = {});

  /**
   * Whether the modules due at a synchronization point process it on the thread of the outputs
   * (see startOutputWorker()); for the same arguments as callSyncHook(), before it.
   */
  [[nodiscard]] bool processesAsynchronouslyAt(double currentTime,
                                               double timeTolerance,
                                               bool forceSyncPoint = false) const;

  /**
   * The variables of the storages that the modules due at a synchronization point read on the
   * host there; for the same arguments as callSyncHook(), before it.
   */
  [[nodiscard]] initializer::HostData
      hostDataAt(double currentTime, double timeTolerance, bool forceSyncPoint = false) const;

  /**
   * Starts a thread on `cpus`, on which the modules due at a synchronization point process it
   * (see Module::processSyncPoint()) while the time stepping goes on, if all of them can; with up
   * to `ompThreads` threads in its OpenMP regions.
   */
  void startOutputWorker(const async::as::CpuMask& cpus, int ompThreads);

  /** Waits until the synchronization points so far are processed. */
  void waitForOutputs();

  /** Whether the outputs have a thread of their own. */
  [[nodiscard]] bool outputWorkerRunning() const;

  /**
   * Runs `task` on the thread of the outputs, after all that was enqueued there before (e.g. work
   * on the host for the device, see parallel::runtime::HostActor); only while it runs.
   */
  void enqueueOnOutputThread(std::function<void()> task);

  /** Waits for the outputs, and ends the thread they are processed on. */
  void stopOutputWorker();

  /**
   * Calls the modules registered for the start of the simulation, and sets the start time of those
   * with synchronization points; `checkpointTime` is the time of the checkpoint the run starts
   * from, if it starts from one.
   */
  void callSimulationStartHook(std::optional<double> checkpointTime);

  private:
  std::array<std::multimap<ModulePriority, Module*>, static_cast<size_t>(ModuleHook::MaxHooks)>
      hooks_;

  /** The hook that should be called next */
  ModuleHook nextHook_{ModuleHook::FirstHook};

  /** The thread the outputs may process their synchronization points on */
  std::unique_ptr<OutputWorker> worker_;

  [[nodiscard]] std::vector<Module*>
      dueAt(double currentTime, double timeTolerance, bool forceSyncPoint) const;

  /**
   * Whether the modules `due` at a synchronization point process it on the thread of the outputs.
   */
  [[nodiscard]] bool asynchronous(const std::vector<Module*>& due) const;

  template <ModuleHook Hook>
  static void call(Module* module);

  static const char* strHook(ModuleHook hook);
};

template <>
inline void seissol::Modules::callHook<ModuleHook::SimulationStart>() {
  logError() << "Simulation start hooks have to be called with \"callSimulationStartHook\"";
}

template <>
inline void seissol::Modules::callHook<ModuleHook::SynchronizationPoint>() {
  logError() << "Synchronization point hooks have to be called with \"callSyncHook\"";
}

} // namespace seissol

#endif // SEISSOL_SRC_CORE_MODULES_MODULES_H_
