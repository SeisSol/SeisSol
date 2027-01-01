// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Sebastian Rettenberger

#include "Simulator.h"

#include "Alignment.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/Json.h"
#include "Core/Common/Unit.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Memory/HostData.h"
#include "Core/Modules/Modules.h"
#include "Core/Modules/OutputWorker.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/DeviceTimeline.h"
#include "Core/Monitoring/Energy/Sensor.h"
#include "Core/Monitoring/EnergyMeter.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Monitoring/Watchdog.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/OpenMP.h"
#include "Core/Parallel/Pin.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Trace.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredWeights.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureFeature.h"
#include "Features/InitialConditions/Output/AnalysisWriter.h"
#include "Simulation/EnergyOutput.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/StateCheck.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>

namespace seissol {

Simulator::Simulator() = default;

void Simulator::setFinalTime(double finalTime) {
  assert(finalTime > 0);
  this->finalTime_ = finalTime;
}

void Simulator::setCurrentTime(double currentTime) {
  assert(currentTime >= 0);
  this->currentTime_ = currentTime;
  checkpoint_ = true;
}

void Simulator::abort() { abortRequested_ = true; }

namespace {
/**
 * Lets the outputs process their synchronization points on a thread of their own, if asked for
 * and possible: the host has to keep copies of the data (see SEISSOL_USM), which the device does
 * not touch in the next epoch.
 */
void startOutputThread(SeisSol& seissolInstance) {
  if (!useOutputThread(seissolInstance.env())) {
    return;
  }
  // with unified memory, only the snapshots keep what the host reads apart from the device
  if (!isDeviceOn() || (useUSM() && !keepOutputSnapshots(seissolInstance.env()))) {
    logWarning() << "SEISSOL_OUTPUT_THREAD needs a device, with SEISSOL_USM=1 also the snapshots"
                 << "(SEISSOL_OUTPUT_SNAPSHOT=1); the outputs are processed on the main thread.";
    return;
  }
  // the CPUs the OpenMP threads of the main thread do not use; if they are too few, also those of
  // its workers, which are idle while the device computes
  auto cpus = seissolInstance.pinning().getTeamCPUMask();
  if (parallel::Pinning::freeCPUsMaskEmpty(cpus)) {
    cpus = parallel::Pinning::getWorkerUnionMask();
  }
  const auto threads =
      std::min(OutputWorker::cpuCount(cpus), static_cast<int>(OpenMP::threadCount()));
  seissolInstance.modules().startOutputWorker(cpus, threads);
  logInfo() << "The outputs are processed on a thread of their own, with" << threads
            << "OpenMP threads, on the CPUs" << parallel::Pinning::maskToString(cpus).c_str();

  // the work on the host for the device goes there as well, unless the threads of the main thread
  // take it as tasks
  if (useHostActor(seissolInstance.env()) &&
      parallel::runtime::HostRuntime::scheduling() == parallel::runtime::HostScheduling::Static) {
    auto& modules = seissolInstance.modules();
    // (e.g. the initial samples of the fault receivers are there already)
    seissolInstance.hostActor().drain();
    seissolInstance.hostActor().setExecutor(
        [&modules](std::function<void()> task) { modules.enqueueOnOutputThread(std::move(task)); });
    logInfo() << "The work on the host for the device (e.g. the receiver samples) runs on the"
              << "thread of the outputs.";
  }
}

/**
 * Prints how busy the threads and the device (if it times its work, `deviceTimed`) were in an
 * epoch, and records it in the epoch. Collective.
 */
void printActivity(const solver::EpochActivity& activity,
                   bool deviceTimed,
                   monitoring::EpochRecord& epoch) {
  const double capacity = activity.threads * activity.wall;
  epoch.threadLoops =
      statistics::parallelSummary(capacity > 0 ? activity.threadLoops / capacity : 0.0);
  // with a device, the threads may run no loops at all
  if (!deviceTimed || epoch.threadLoops.max > 0) {
    logInfo() << "Time the threads spent in loops this epoch:" << 100 * epoch.threadLoops.mean
              << "% (mean over all ranks; minimum" << 100 * epoch.threadLoops.min << "%)";
  }
  if (!deviceTimed) {
    return;
  }
  const double span = activity.device.span;
  const auto share = [&](double time) {
    return statistics::parallelSummary(span > 0 ? time / span : 0.0);
  };
  epoch.deviceTimed = true;
  epoch.deviceComputing = share(activity.device.computing);
  epoch.deviceExchanges = share(activity.device.busyWith(DeviceTimeline::Kind::Exchanges));
  epoch.deviceIdle = share(span - activity.device.busy);
  logInfo() << "Time the device computed this epoch:" << 100 * epoch.deviceComputing.mean
            << "% (mean over all ranks; minimum" << 100 * epoch.deviceComputing.min
            << "%), exchanged the halo" << 100 * epoch.deviceExchanges.mean << "%, and was idle"
            << 100 * epoch.deviceIdle.mean << "%";
}

/**
 * Splits the time the loops took over the cells of this rank, and writes it to
 * <prefix>-vertexweights.h5, for a later run to partition by (discretization.vertexweightfile).
 * Collective.
 */
json::Value writeVertexWeights(SeisSol& seissolInstance, double simulatedTime) {
  json::Value section;
  const bool write = seissolInstance.parameters().output.vertexWeightOutput;
  const auto file = seissolInstance.outputPrefix() + "-vertexweights.h5";
  auto& engine = seissolInstance.engine();
  auto costs = initializer::measureCellCosts(engine.timeManager().loopStatistics(),
                                             engine.ltsStorage(),
                                             engine.backmap(),
                                             engine.feature<dr::DynamicRuptureFeature>().backmap(),
                                             seissolInstance.meshReader(),
                                             simulatedTime,
                                             Mpi::mpi.comm());
  if (!costs.has_value()) {
    if (seissolInstance.measuringSteps().has_value()) {
      logError() << "The run measured nothing of what the cells cost, as the loops were not timed "
                    "on all ranks (not within recorded super-timesteps, and on HSA queues only "
                    "with DEVICE_HSA_QUEUE_TIMING=1).";
    }
    logWarning() << "The costs of the cells are not known, as the loops were not timed on all "
                    "ranks (not within recorded super-timesteps, and on HSA queues only with "
                    "DEVICE_HSA_QUEUE_TIMING=1). There are no vertex weights to write to"
                 << file;
    section["written"] = false;
    return section;
  }
  if (write) {
    seissolInstance.writtenFiles().add(file, "vertexweights");
    initializer::writeCellCosts(file, costs.value(), simulatedTime, Mpi::mpi.comm());
  }

  // what the ranks cost, as measured: what partitioning by it would even out (with concurrent
  // clusters on a device, that is only what is not fixed; see initializer::MeasuredWeights)
  const auto rankCost = std::accumulate(costs->costs.begin(), costs->costs.end(), 0.0);
  const auto fixedCost = std::accumulate(costs->fixedCosts.begin(), costs->fixedCosts.end(), 0.0);
  const auto summary = statistics::parallelSummary(rankCost);
  const auto variableSummary = statistics::parallelSummary(rankCost - fixedCost);
  logInfo() << "Per rank, the cells cost" << summary.mean
            << "s per simulated s on average, and up to" << summary.max << "("
            << summary.max / summary.mean
            << "times the mean), as measured; without the fixed costs of the loops,"
            << variableSummary.mean << "s on average, and up to" << variableSummary.max << "("
            << variableSummary.max / variableSummary.mean << "times the mean).";
  if (write) {
    logInfo() << "The measured costs of the cells (vertex weights) went to" << file;
  }
  section["written"] = write;
  if (write) {
    section["file"] = file;
  }
  section["rankCost"] = monitoring::toJson(summary);
  section["rankCostWithoutFixed"] = monitoring::toJson(variableSummary);
  // for the partition of the run after this one
  if (seissolInstance.measuringSteps().has_value()) {
    seissolInstance.cellCosts() = std::move(costs);
  }
  return section;
}
} // namespace

void Simulator::simulate(SeisSol& seissolInstance) {
  SCOREP_USER_REGION("simulate", SCOREP_USER_REGION_TYPE_FUNCTION)

  auto& timeManager = seissolInstance.engine().timeManager();

  // e.g. the receivers on the faults keep the state at the start for the samples of the first step
  for (const auto& feature : seissolInstance.engine().features()) {
    feature->startOutputs(currentTime_);
  }

  auto& summary = seissolInstance.runSummary();
  summary["simulation"]["startTime"] = currentTime_;
  summary["simulation"]["endTime"] = finalTime_;
  const double startTime = currentTime_;

  // the loops of each layer, for the vertex weights a later run may partition by
  const bool vertexWeightOutput = seissolInstance.parameters().output.vertexWeightOutput ||
                                  seissolInstance.measuringSteps().has_value();
  if (vertexWeightOutput) {
    timeManager.loopStatistics().recordLayers();
  }
  // (the measuring runs before the actual one take the steps one after another anyway)
  if (seissolInstance.parameters().output.vertexWeightOutput &&
      !seissolInstance.measuringSteps().has_value() && isDeviceOn() &&
      useConcurrentClusters(seissolInstance.env())) {
    logWarning()
        << "The costs of the cells for output.vertexweightoutput get measured with "
           "concurrent clusters, whose loops also count the time they share the device "
           "with those of other clusters; a later run partitioned by them can be slower. "
           "Measure with SEISSOL_CONCURRENT_CLUSTERS=0 and SEISSOL_TIMESTEPPING_PLAN=0, or "
           "with discretization.vertexweightcycles.";
  }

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
  timeManager.setInitialTimes(currentTime_);

  const double timeTolerance = timeManager.getTimeTolerance();

  auto& modules = seissolInstance.modules();
  startOutputThread(seissolInstance);
  const bool snapshots =
      modules.outputWorkerRunning() && keepOutputSnapshots(seissolInstance.env());

  // Infinite values and NaNs in the waves end the run, before an output or a checkpoint takes them
  // up; what the run has written until then is finished first.
  const auto& cells = seissolInstance.engine().ltsStorage();
  writer::StateCheck stateCheck(cells,
                                seissolInstance.meshReader(),
                                seissolInstance.engine().simulationSettings().simulationCount);
  const auto checkState = [&stateCheck, &modules](double time, bool onHost) {
    const auto broken = stateCheck.check(time, onHost);
    if (!broken.has_value()) {
      return;
    }
    modules.callHook<ModuleHook::SimulationEnd>();
    Mpi::mpi.leaveErrorToFirstRank();
    logError() << broken->c_str()
               << "The section \"Inf and NaN\" of the known issues in the documentation says what "
                  "can cause them. Aborting.";
  };
  // on a device, the host has the waves only where something reads them
  const auto wavesOnHost = [&cells](const initializer::HostData& hostData) {
    return !isDeviceOn() || hostData.contains<LTS::Dofs>(cells);
  };
  checkState(currentTime_, true);

  // Write initial wave field snapshot
  if (checkpoint_) {
    modules.callSimulationStartHook(currentTime_);
  } else {
    modules.callSimulationStartHook(std::optional<double>{});
  }

  // derive next synchronization time
  double upcomingTime = finalTime_;
  // NOTE: This will not call the module specific implementation of the synchronization hook
  // since the current time is the simulation start time. We only use this function here to
  // get correct upcoming time. To be on the safe side, we use zero time tolerance.
  upcomingTime = std::min(upcomingTime, modules.callSyncHook(currentTime_, 0.0));

  // The times of an epoch are the differences of what the stopwatches accumulated (pause returns
  // that); split measures from the last start, through any pause since, so after the IO of an
  // epoch the split of the compute stopwatch would hold the IO as well.
  double lastIo = ioStopwatch.pause();
  double lastCompute = 0;

  summary.setRankValue("simulationInitialIo", lastIo);
  summary["time"]["simulation"]["initialIo"] =
      monitoring::toJson(Stopwatch::print("Time spent for initial IO:", lastIo));

  double lastSplit = simulationStopwatch.split();

  // the counters of the run, read at the end of every epoch; the rates of an epoch are taken over
  // its time on each rank, like its wall time
  auto& counters = seissolInstance.counters();
  auto lastCounters = counters.snapshot(lastSplit);
  const auto firstCounters = lastCounters;

  // use an empty log message as visual separator
  logInfo() << "";

  // the time stepping is where a trace starts (SEISSOL_TRACE)
  monitoring::Trace::start(monitoring::Trace::settingsFromEnv(seissolInstance.env()),
                           seissol::Mpi::mpi.comm());
  auto& deviceTimeline = timeManager.deviceTimeline();
  deviceTimeline.startKernelTrace(seissolInstance.env().get<bool>("TRACE_KERNELS", false));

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
    const double epochStart = currentTime_;

    computeStopwatch.start();
    timeManager.advanceInTime(upcomingTime);
    const double compute = computeStopwatch.pause();

    const auto rateDone = upcomingTime / finalTime_;
    const auto percentageDone = rateDone * 100;
    logInfo() << "End simulation epoch. (at" << upcomingTime << "s; total" << percentageDone
              << "% done)";

    ioStopwatch.start();

    // update current time
    currentTime_ = upcomingTime;

    // the outputs of the last synchronization point may still read the host copies of the data;
    // once they are done, what they decided (see abort()) is the same on all ranks
    timeManager.setWatchdogPhase(monitoring::Watchdog::Phase::Other,
                                 "the outputs of the last epoch");
    modules.waitForOutputs();
    aborted_ = aborted_ || abortRequested_;
    timeManager.setWatchdogPhase(monitoring::Watchdog::Phase::Other, "a synchronization point");

    // the data the modules due now read on the host; where their thread processes the
    // synchronization point, it copies the data there from the snapshots, while the device goes on
    // with the next epoch
    const bool fromSnapshot =
        snapshots && modules.processesAsynchronouslyAt(currentTime_, timeTolerance);
    const auto hostData = modules.hostDataAt(currentTime_, timeTolerance);
    timeManager.synchronizeToHost(hostData, fromSnapshot);

    // Check all synchronization point hooks and set the new upcoming time
    upcomingTime = std::min(
        finalTime_,
        modules.callSyncHook(
            currentTime_,
            timeTolerance,
            false,
            [&timeManager, &checkState, time = currentTime_, onHost = wavesOnHost(hostData)] {
              timeManager.copySnapshotToHost();
              checkState(time, onHost);
            }));
    if (!modules.outputWorkerRunning()) {
      aborted_ = aborted_ || abortRequested_;
    }

    const double io = ioStopwatch.pause();

    const double currentSplit = simulationStopwatch.split();
    monitoring::EpochRecord epoch;
    epoch.timeFrom = epochStart;
    epoch.timeTo = currentTime_;
    epoch.wall = Stopwatch::print("Time spent this epoch (total):", currentSplit - lastSplit);
    epoch.compute = Stopwatch::print("Time spent this epoch (compute):", compute - lastCompute);
    epoch.io = Stopwatch::print("Time spent this epoch (blocking IO):", io - lastIo);
    lastCompute = compute;
    lastIo = io;

    seissolInstance.flopCounter().printPerformanceUpdate(currentSplit);
    // all ranks leave out the counters that take too long to read for this epoch, by rank 0
    double stretch = currentSplit - lastSplit;
    Mpi::mpi.broadcast(&stretch, 0);
    const auto currentCounters = counters.snapshot(currentSplit, stretch);
    epoch.counters = counters.reduce(lastCounters, currentCounters);
    lastCounters = currentCounters;
    lastSplit = currentSplit;
    // the cost of the epoch, which the FLOP counter does not print
    for (std::size_t counter = 0; counter < counters.size(); ++counter) {
      const auto& info = counters.info(counter);
      if (info.perStage && epoch.counters.counted(counter)) {
        logInfo() << (info.name + " last epoch:").c_str()
                  << info.unit->formatPrefix(epoch.counters.amounts[counter]).c_str() << "("
                  << info.rateUnit->formatPrefix(epoch.counters.rates[counter]).c_str() << ")";
      }
    }
    printActivity(timeManager.lastEpochActivity(), deviceTimeline.active(), epoch);

    summary["time"]["simulation"]["elapsed"] =
        monitoring::toJson(Stopwatch::print("Total time spent:", currentSplit));
    Stopwatch::print("Expected time until finish:", currentSplit / rateDone * (1.0 - rateDone));
    summary.addEpoch(epoch, finalTime_);

    // use an empty log message as visual separator
    logInfo() << "";
  }

  // the counters over all epochs need those that the last epoch was too short for
  counters.complete(lastCounters);

  // the outputs whose interval does not end at the final time write here
  ioStopwatch.start();

  timeManager.setWatchdogPhase(monitoring::Watchdog::Phase::Other, "the outputs at the end");
  modules.waitForOutputs();
  // the data the outputs due at the end and the analysis read on the host, as they say (see
  // Module::hostData(); everything for a module that does not); nothing without them, where a copy
  // of all data into unified-memory snapshots took up to a minute per run
  auto hostData = modules.hostDataAt(currentTime_, timeTolerance, true);
  hostData.merge(seissolInstance.analysisWriter().hostData());
  timeManager.synchronizeToHost(hostData, false);
  checkState(currentTime_, wavesOnHost(hostData));

  modules.callSyncHook(currentTime_, timeTolerance, true);
  // the outputs end on the main thread, and so does the work on the host for the device
  seissolInstance.hostActor().drain();
  seissolInstance.hostActor().setExecutor({});
  modules.stopOutputWorker();

  // and the writes still under way finish
  modules.callHook<ModuleHook::SimulationEnd>();
  timeManager.setWatchdogPhase(monitoring::Watchdog::Phase::Idle, "the end");

  const double ioTime = ioStopwatch.pause();

  const double wallTime = simulationStopwatch.pause();
  auto& times = summary["time"]["simulation"];
  summary.setRankValue("simulationTotal", wallTime);
  summary.setRankValue("simulationCompute", lastCompute);
  summary.setRankValue("simulationIo", ioTime);
  const auto totalTime = simulationStopwatch.printTime("Simulation time (total):");
  times["total"] = monitoring::toJson(totalTime);
  times["compute"] = monitoring::toJson(computeStopwatch.printTime("Simulation time (compute):"));
  times["io"] = monitoring::toJson(ioStopwatch.printTime("Simulation time (blocking IO):"));
  summary["simulation"]["currentTime"] = currentTime_;
  summary["simulation"]["aborted"] = aborted_;

  summary["kernels"] = timeManager.printComputationTime();
  if (vertexWeightOutput) {
    summary["vertexWeights"] = writeVertexWeights(seissolInstance, currentTime_ - startTime);
  }
  if (timeManager.kernelTimesKnown()) {
    const double kernelTime = timeManager.kernelTime();
    summary.setRankValue("kernels", kernelTime);
    // what the compute time holds besides the kernels: waiting for the other clusters and ranks,
    // the communication on the main thread, and the scheduling of the clusters
    times["outsideKernels"] = summary.overRanks("outsideKernels", lastCompute - kernelTime);
  }
  if (deviceTimeline.active()) {
    // which ranks waited for others: with concurrent clusters, the times of the kernels overlap, so
    // the kernels above do not tell
    const auto& device = timeManager.totalEpochActivity().device;
    const auto share = [&](double time) { return device.span > 0 ? time / device.span : 0.0; };
    summary.setRankValue("deviceComputing", share(device.computing));
    summary.setRankValue("deviceIdle", share(device.span - device.busy));
  }

  seissolInstance.analysisWriter().printAnalysis(currentTime_);

  summary["performance"] = seissolInstance.flopCounter().printPerformanceSummary(wallTime);

  // the work the simulation did, over all ranks: cell updates, which compare across orders,
  // equations and machines where FLOP do not
  auto updates = timeManager.updates();
  double localCellUpdates = 0;
  double localDuplicateUpdates = 0;
  double localFaceUpdates = 0;
  for (std::size_t cluster = 0; cluster < updates.cells.size(); ++cluster) {
    localCellUpdates += updates.cells[cluster];
    localDuplicateUpdates += updates.duplicateCells[cluster];
    localFaceUpdates += updates.dynamicRuptureFaces[cluster];
  }
  summary.setRankValue("cellUpdates", localCellUpdates);
  summary.setRankValue("duplicateCellUpdates", localDuplicateUpdates);
  summary.setRankValue("dynamicRuptureFaceUpdates", localFaceUpdates);
  for (auto* counts : {&updates.cells, &updates.duplicateCells, &updates.dynamicRuptureFaces}) {
    Mpi::mpi.allreduceContainer(*counts, MPI_SUM);
  }
  double cellUpdates = 0;
  double duplicateUpdates = 0;
  double faceUpdates = 0;
  auto& clusters = summary["lts"]["clusters"];
  for (std::size_t cluster = 0; cluster < updates.cells.size(); ++cluster) {
    cellUpdates += updates.cells[cluster];
    duplicateUpdates += updates.duplicateCells[cluster];
    faceUpdates += updates.dynamicRuptureFaces[cluster];
    if (cluster < clusters.size()) {
      clusters.at(cluster)["cellUpdates"] = updates.cells[cluster];
      clusters.at(cluster)["duplicateCellUpdates"] = updates.duplicateCells[cluster];
      clusters.at(cluster)["dynamicRuptureFaceUpdates"] = updates.dynamicRuptureFaces[cluster];
    }
  }
  summary["simulation"]["cellUpdates"] = cellUpdates;
  summary["simulation"]["duplicateCellUpdates"] = duplicateUpdates;
  summary["simulation"]["dynamicRuptureFaceUpdates"] = faceUpdates;
  // the slowest rank decides how long the simulation takes
  summary["performance"]["cellUpdatesPerSecond"] = cellUpdates / totalTime.max;
  logInfo() << "Cell updates:" << cellUpdates << "(" << cellUpdates / totalTime.max
            << "per second); duplicate updates of copy cells:" << duplicateUpdates;

  // the work per energy, over the epochs: on the energy of the nodes where all of them count it,
  // else on the sum of what all of them count of their CPUs, memory and GPUs (energy::basisParts)
  const auto simulated = counters.reduce(firstCounters, lastCounters);
  const int nodes = Mpi::mpi.allreduce(Mpi::mpi.sharedMemMpiRank() == 0 ? 1 : 0, MPI_SUM);
  const auto everywhere = [&](monitoring::energy::Part part) -> std::optional<double> {
    const auto energy = counters.find(monitoring::EnergyMeter::counterName(part));
    if (!energy.has_value() || simulated.contributors[energy.value()] != nodes ||
        simulated.amounts[energy.value()] <= 0) {
      return {};
    }
    return simulated.amounts[energy.value()];
  };
  const auto parts = monitoring::energy::basisParts(
      [&](monitoring::energy::Part part) { return everywhere(part).has_value(); });
  std::string basis;
  double joules = 0;
  for (const auto part : parts) {
    basis += (basis.empty() ? "" : "+") + std::string(monitoring::EnergyMeter::counterName(part));
    joules += everywhere(part).value();
  }
  if (basis.empty()) {
    return;
  }
  auto& performance = summary["performance"];
  performance["energyBasis"] = basis;
  performance["energy"] = joules;
  for (const auto* work : {"cellUpdates", "hardwareFlop", "nonzeroFlop"}) {
    if (const auto counter = counters.find(work); counter.has_value()) {
      performance[std::string(work) + "PerJoule"] = simulated.amounts[counter.value()] / joules;
    }
  }
  logInfo() << "Energy of the simulation (" << basis
            << "):" << UnitEnergy.formatPrefix(joules).c_str()
            << "; cell updates per joule:" << cellUpdates / joules;
}

} // namespace seissol
