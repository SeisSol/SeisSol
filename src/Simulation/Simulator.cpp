// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Sebastian Rettenberger

#include "Simulator.h"

#include "Core/Common/Instrumentation.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/InitialConditions/Output/AnalysisWriter.h"
#include "Simulation/EnergyOutput.h"
#include "Simulation/SeisSol.h"

#include <algorithm>
#include <cassert>
#include <optional>
#include <utils/logger.h>

namespace seissol {

Simulator::Simulator() = default;

void Simulator::setFinalTime(double finalTime) {
  assert(finalTime > 0);
  this->finalTime_ = finalTime;
}

void Simulator::setUsePlasticity(bool plasticity) { usePlasticity_ = plasticity; }

void Simulator::setCurrentTime(double currentTime) {
  assert(currentTime >= 0);
  this->currentTime_ = currentTime;
  checkpoint_ = true;
}

void Simulator::abort() { aborted_ = true; }

void Simulator::simulate(SeisSol& seissolInstance) {
  SCOREP_USER_REGION("simulate", SCOREP_USER_REGION_TYPE_FUNCTION)

  auto* faultOutputManager = seissolInstance.timeManager().faultOutputManager();
  faultOutputManager->writePickpointOutput(0.0, 0.0);

  Stopwatch simulationStopwatch;
  if (checkpoint_) {
    logInfo() << "The simulation will run from" << currentTime_ << "s (checkpoint time) until"
              << finalTime_ << "s.";
  } else {
    logInfo() << "The simulation will run until" << finalTime_ << "s.";
  }
  simulationStopwatch.start();

  Stopwatch computeStopwatch;
  Stopwatch ioStopwatch;

  ioStopwatch.start();

  // Set start time (required when loading a check)
  seissolInstance.timeManager().setInitialTimes(currentTime_);

  const double timeTolerance = seissolInstance.timeManager().getTimeTolerance();

  // Write initial wave field snapshot
  if (checkpoint_) {
    Modules::callSimulationStartHook(currentTime_);
  } else {
    Modules::callSimulationStartHook(std::optional<double>{});
  }

  // derive next synchronization time
  double upcomingTime = finalTime_;
  // NOTE: This will not call the module specific implementation of the synchronization hook
  // since the current time is the simulation start time. We only use this function here to
  // get correct upcoming time. To be on the safe side, we use zero time tolerance.
  upcomingTime = std::min(upcomingTime, Modules::callSyncHook(currentTime_, 0.0));

  double lastSplit = 0;

  ioStopwatch.pause();

  Stopwatch::print("Time spent for initial IO:", ioStopwatch.split());

  // use an empty log message as visual separator
  logInfo() << "";

  while (finalTime_ > currentTime_ + timeTolerance) {
    if (upcomingTime < currentTime_ + timeTolerance) {
      logError() << "Simulator did not advance in time from" << currentTime_ << "s to"
                 << upcomingTime << "s.";
    }
    if (aborted_) {
      logInfo() << "Aborting simulation.";
      break;
    }

    // update the DOFs
    logInfo() << "Start simulation epoch. (from" << currentTime_ << "s to" << upcomingTime << "s)";

    computeStopwatch.start();
    seissolInstance.timeManager().advanceInTime(upcomingTime);
    computeStopwatch.pause();

    const auto rateDone = upcomingTime / finalTime_;
    const auto percentageDone = rateDone * 100;
    logInfo() << "End simulation epoch. (at" << upcomingTime << "s; total" << percentageDone
              << "% done)";

    ioStopwatch.start();

    // update current time
    currentTime_ = upcomingTime;

    // Synchronize data (TODO(David): synchronize lazily)
    seissolInstance.timeManager().synchronizeTo(initializer::AllocationPlace::Host);

    // Check all synchronization point hooks and set the new upcoming time
    upcomingTime = std::min(finalTime_, Modules::callSyncHook(currentTime_, timeTolerance));

    ioStopwatch.pause();

    const double currentSplit = simulationStopwatch.split();
    Stopwatch::print("Time spent this epoch (total):", currentSplit - lastSplit);
    Stopwatch::print("Time spent this epoch (compute):", computeStopwatch.split());
    Stopwatch::print("Time spent this epoch (blocking IO):", ioStopwatch.split());

    seissolInstance.flopCounter().printPerformanceUpdate(currentSplit);
    lastSplit = currentSplit;

    Stopwatch::print("Total time spent:", currentSplit);
    Stopwatch::print("Expected time until finish:", currentSplit / rateDone * (1.0 - rateDone));

    // use an empty log message as visual separator
    logInfo() << "";
  }

  // synchronize data (TODO(David): synchronize lazily)
  seissolInstance.timeManager().synchronizeTo(initializer::AllocationPlace::Host);

  Modules::callSyncHook(currentTime_, timeTolerance, true);

  const double wallTime = simulationStopwatch.pause();
  simulationStopwatch.printTime("Simulation time (total):");
  computeStopwatch.printTime("Simulation time (compute):");
  ioStopwatch.printTime("Simulation time (blocking IO):");

  Modules::callHook<ModuleHook::SimulationEnd>();

  const auto& outputParams = seissolInstance.parameters().output;

  const bool isLoopStatisticsNetcdfOutputOn = outputParams.loopStatisticsNetcdfOutput;
  const auto& outputPrefix = outputParams.prefix;
  seissolInstance.timeManager().printComputationTime(outputPrefix, isLoopStatisticsNetcdfOutputOn);

  seissolInstance.analysisWriter().printAnalysis(currentTime_);

  seissolInstance.flopCounter().printPerformanceSummary(wallTime);
}

} // namespace seissol
