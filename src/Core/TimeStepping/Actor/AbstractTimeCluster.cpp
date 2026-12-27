// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AbstractTimeCluster.h"

#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Parallel/Trace.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Actor/StepParams.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <utils/logger.h>
#include <vector>

namespace seissol::solver {
double AbstractTimeCluster::timeStepSize() const { return ct_.timeStepSize(syncTime_); }

StepParams AbstractTimeCluster::stepParams() const {
  return computeStepParams(ct_, syncTime_, stepContext_);
}

AbstractTimeCluster::AbstractTimeCluster(double maxTimeStepSize, long timeStepRate)
    : timeOfLastStageChange_(std::chrono::steady_clock::now()), timeStepRate_(timeStepRate) {
  ct_.maxTimeStepSize = maxTimeStepSize;
  ct_.timeStepRate = timeStepRate;
}

ActorAction AbstractTimeCluster::getNextLegalAction() {
  refreshNeighbors();
  switch (state_) {
  case ActorState::Corrected: {
    if (maySync()) {
      return ActorAction::Sync;
    } else if (mayPredict()) {
      return ActorAction::Predict;
    }
    break;
  }
  case ActorState::Predicted: {
    if (mayCorrect()) {
      return ActorAction::Correct;
    }
    break;
  }
  case ActorState::Synced: {
    if (ct_.stepsSinceLastSync == 0) {
      return ActorAction::RestartAfterSync;
    }
    break;
  }
  default:
    logError() << "Invalid actor state in getNextLegalAction()" << static_cast<int>(state_);
  }
  return ActorAction::Nothing;
}

void AbstractTimeCluster::unsafePerformAction(ActorAction action) {
  switch (action) {
  case ActorAction::Nothing:
    break;
  case ActorAction::Correct: {
    assert(state_ == ActorState::Predicted);
    // every step advances the time; a step count too large for the synchronization point would
    // leave a step of size 0
    assert(timeStepSize() > 0);
    const auto traceStart = traceBegin();
    stepWork_ = prepare(ActorAction::Correct);
    if (deviceWork_) {
      beforeCorrection();
      const auto access = actionAccess(ActorAction::Correct);
      if (correctsAheadOfFaces()) {
        // correct() waits for the others itself
        waitForNeighbors(access, DataReadiness::AfterPrediction);
      } else {
        waitForNeighbors(access);
      }
      correct();
      publishEvent(access);
      afterCorrection();
    }
    traceEnd(ActorAction::Correct, traceStart);
    ct_.correctionTime += timeStepSize();
    ++numberOfTimeSteps_;
    ct_.stepsSinceLastSync += ct_.timeStepRate;
    ct_.stepsSinceStart += ct_.timeStepRate;
    publishProgress();
    state_ = ActorState::Corrected;
    break;
  }
  case ActorAction::Predict: {
    assert(state_ == ActorState::Corrected);
    assert(timeStepSize() > 0);
    const auto traceStart = traceBegin();
    stepWork_ = prepare(ActorAction::Predict);
    if (deviceWork_) {
      const auto access = actionAccess(ActorAction::Predict);
      waitForNeighbors(access);
      predict();
      publishEvent(access);
    }
    traceEnd(ActorAction::Predict, traceStart);
    ct_.predictionsSinceLastSync += ct_.timeStepRate;
    ct_.predictionsSinceStart += ct_.timeStepRate;
    ct_.predictionTime += timeStepSize();
    publishProgress();
    state_ = ActorState::Predicted;
    break;
  }
  case ActorAction::Sync:
    assert(state_ == ActorState::Corrected);
    // the last step has ended at the synchronization point
    assert(std::abs(ct_.correctionTime - syncTime_) <= ClusterTimes::TickTolerance *
                                                           ct_.maxTimeStepSize /
                                                           static_cast<double>(ct_.timeStepRate));
    logDebug() << "synced at" << syncTime_ << ", corrTime =" << ct_.correctionTime
               << "stepsSinceLastSync" << ct_.stepsSinceLastSync << "stepsUntilLastSync"
               << ct_.stepsUntilSync << '\n';
    state_ = ActorState::Synced;
    break;
  case ActorAction::RestartAfterSync:
    start();
    state_ = ActorState::Corrected;
    break;
  default:
    logError() << "Invalid actor action in getNextLegalAction()" << static_cast<int>(state_);
    break;
  }
}

double AbstractTimeCluster::traceBegin() {
  if (!monitoring::Trace::recording()) {
    return -1;
  }
  if (!traceNamed_) {
    const auto name = description();
    traceNames_ = {monitoring::Trace::name(name + ": predict"),
                   monitoring::Trace::name(name + ": correct")};
    // before the work of the first action gets handed over
    hostRuntime_.setTraceName(monitoring::Trace::name(name + ": work"));
    for (auto* runtime : runtimes()) {
      runtime->nameStreams(name);
    }
    traceNamed_ = true;
  }
  return monitoring::Trace::now();
}

void AbstractTimeCluster::traceEnd(ActorAction action, double begin) {
  if (begin >= 0 && monitoring::Trace::recording()) {
    monitoring::Trace::span(traceNames_[action == ActorAction::Correct ? 1 : 0],
                            monitoring::Trace::threadTrack(),
                            begin,
                            monitoring::Trace::now());
  }
}

ActResult AbstractTimeCluster::act() {
  ActResult result;
  const auto stateBefore = state_;
  const auto nextAction = getNextLegalAction();
  unsafePerformAction(nextAction);

  result.isStateChanged = stateBefore != state_;
  trackProgress(result.isStateChanged);
  return result;
}

void AbstractTimeCluster::trackProgress(bool progressed) {
  if (reportWanted_.exchange(false)) {
    reportState();
  }
  const auto currentTime = std::chrono::steady_clock::now();
  if (!progressed) {
    const auto timeSinceLastUpdate = currentTime - timeOfLastStageChange_;
    if (timeSinceLastUpdate > progressTimeout_ && !alreadyPrintedTimeOut_) {
      alreadyPrintedTimeOut_ = true;
      printTimeoutMessage(std::chrono::duration_cast<std::chrono::seconds>(timeSinceLastUpdate));
    }
  } else {
    timeOfLastStageChange_ = currentTime;
    alreadyPrintedTimeOut_ = false;
  }
}

DataAccess AbstractTimeCluster::actionAccess(ActorAction action) const {
  return accessEvents_ ? dataAccess(action) : DataAccess::ReadWrite;
}

ActorEvent AbstractTimeCluster::writesOf(const NeighborCluster& neighbor) const {
  return accessEvents_ ? neighbor.progress->writerEvent() : neighbor.progress->event();
}

ActorEvent AbstractTimeCluster::readsOf(const NeighborCluster& neighbor) const {
  return accessEvents_ ? neighbor.progress->readerEvent() : neighbor.progress->event();
}

void AbstractTimeCluster::waitForNeighbors(DataAccess access) {
  waitForNeighbors(access, DataReadiness::AfterPrediction);
  waitForNeighbors(access, DataReadiness::AfterCorrection);
}

void AbstractTimeCluster::waitForFaces() {
  waitForNeighbors(actionAccess(ActorAction::Correct), DataReadiness::AfterCorrection);
}

bool AbstractTimeCluster::facesSampleOutputs() const {
  // (the progress of the step has been read already, see refreshNeighbors(), and what it includes
  // stays until this cluster has corrected the step)
  return std::ranges::any_of(neighbors_, [](const auto& neighbor) {
    return neighbor.dataReadiness == DataReadiness::AfterCorrection &&
           neighbor.progress->outputs.load(std::memory_order_relaxed);
  });
}

void AbstractTimeCluster::waitForNeighbors(DataAccess access, DataReadiness readiness) {
  if (!concurrent_) {
    return;
  }
  // everything a neighbor did before this action has been enqueued before it
  for (const auto& neighbor : neighbors_) {
    if (neighbor.dataReadiness != readiness) {
      continue;
    }
    // before reading what the neighbor writes, and before overwriting what it reads
    const auto written = reads(access) ? writesOf(neighbor) : ActorEvent();
    const auto read = writes(access) ? readsOf(neighbor) : ActorEvent();
    if (written) {
      waitForEvent(written);
    }
    // (the events of a recording are nodes, which have no device event to compare)
    if (read && read != written) {
      waitForEvent(read);
    }
  }
}

void AbstractTimeCluster::publishEvent(DataAccess access) {
  if (concurrent_ && access != DataAccess::None) {
    progress_.publishEvent(recordActionEvent(), access);
  }
}

void AbstractTimeCluster::publishProgress() {
  progress_.outputs.store(samplesOutputs(), std::memory_order_relaxed);
  progress_.predictionTime.store(ct_.predictionTime, std::memory_order_relaxed);
  progress_.correctionTime.store(ct_.correctionTime, std::memory_order_relaxed);
  progress_.stepsUntilSync.store(ct_.stepsUntilSync, std::memory_order_relaxed);
  progress_.stepsSinceLastSync.store(ct_.stepsSinceLastSync, std::memory_order_release);
  progress_.predictionsSinceLastSync.store(ct_.predictionsSinceLastSync, std::memory_order_release);
}

void AbstractTimeCluster::refreshNeighbors() {
  for (auto& neighbor : neighbors_) {
    const auto predictions =
        neighbor.progress->predictionsSinceLastSync.load(std::memory_order_acquire);
    const auto corrections = neighbor.progress->stepsSinceLastSync.load(std::memory_order_acquire);

    // a cluster corrects a step only after it has predicted it; the correction thus concerns an
    // older step and is handled first. The times of a neighbor grow with its steps; but a time read
    // here may belong to a later step than the count read before it, so the time read with the
    // next count may be the same.
    if (corrections > neighbor.ct.stepsSinceLastSync) {
      const auto correctionTime = neighbor.progress->correctionTime.load(std::memory_order_relaxed);
      assert(correctionTime >= neighbor.ct.correctionTime);
      neighbor.ct.stepsSinceLastSync = corrections;
      neighbor.ct.correctionTime = correctionTime;
      handleNeighborCorrection(neighbor);
    }
    if (predictions > neighbor.ct.predictionsSinceLastSync) {
      const auto predictionTime = neighbor.progress->predictionTime.load(std::memory_order_relaxed);
      assert(predictionTime >= neighbor.ct.predictionTime);
      neighbor.ct.predictionsSinceLastSync = predictions;
      neighbor.ct.predictionTime = predictionTime;
      handleNeighborPrediction(neighbor);
    }
  }
}

bool AbstractTimeCluster::mayPredict() {
  // We can predict, if our prediction time is smaller/equals than the next correction time of all
  // neighbors.
  bool stepBasedPredict = true;
  for (const auto& neighbor : neighbors_) {
    stepBasedPredict =
        stepBasedPredict && ct_.predictionsSinceLastSync < neighbor.ct.nextCorrectionSteps();
  }
  return stepBasedPredict;
}

bool AbstractTimeCluster::mayCorrect() {
  // We can correct, if our prediction time is smaller than the one of all neighbors.
  bool stepBasedCorrect = true;
  for (const auto& neighbor : neighbors_) {
    // the progress up to which the neighbor has made its data available
    const auto provided = neighbor.dataReadiness == DataReadiness::AfterPrediction
                              ? neighbor.ct.predictionsSinceLastSync
                              : neighbor.ct.stepsSinceLastSync;
    const bool isSynced = neighbor.ct.stepsUntilSync <= provided;
    stepBasedCorrect = stepBasedCorrect && (isSynced || (ct_.predictionsSinceLastSync <= provided));
  }
  return stepBasedCorrect;
}

bool AbstractTimeCluster::maySync() { return ct_.stepsSinceLastSync >= ct_.stepsUntilSync; }

void AbstractTimeCluster::connect(AbstractTimeCluster& other) {
  observe(other);
  other.observe(*this);
}

void AbstractTimeCluster::observe(AbstractTimeCluster& other) {
  auto& neighbor = neighbors_.emplace_back(other.ct_.maxTimeStepSize, other.ct_.timeStepRate);
  neighbor.progress = &other.progress_;
  neighbor.dataReadiness = other.dataReadiness();
  hostRuntime_.observe(other.hostRuntime_);
}

DataReadiness AbstractTimeCluster::dataReadiness() const { return DataReadiness::AfterPrediction; }

void AbstractTimeCluster::setSyncTime(double newSyncTime) {
  assert(newSyncTime > syncTime_);
  assert(state_ == ActorState::Synced);
  lastSyncTime_ = syncTime_;
  syncTime_ = newSyncTime;
}

bool AbstractTimeCluster::synced() const { return state_ == ActorState::Synced; }
void AbstractTimeCluster::reset() {
  assert(state_ == ActorState::Synced);

  ct_.stepsSinceLastSync = 0;
  ct_.predictionsSinceLastSync = 0;
  // between the synchronization times, not from the own time: each neighbor counts the same way
  ct_.stepsUntilSync = ct_.computeStepsUntilSyncTime(lastSyncTime_, syncTime_);

  for (auto& neighbor : neighbors_) {
    neighbor.ct.stepsUntilSync = neighbor.ct.computeStepsUntilSyncTime(lastSyncTime_, syncTime_);
    neighbor.ct.stepsSinceLastSync = 0;
    neighbor.ct.predictionsSinceLastSync = 0;
  }

  stepContext_ = computeStepContext(ct_, neighbors_);

  publishProgress();
}

ActorPriority AbstractTimeCluster::getPriority() const { return priority_; }

void AbstractTimeCluster::setPriority(ActorPriority newPriority) { this->priority_ = newPriority; }

ActorState AbstractTimeCluster::getState() const { return state_; }

void AbstractTimeCluster::setTime(double time) {
  assert(state_ == ActorState::Synced);
  // the steps until the next synchronization point count from here
  syncTime_ = time;
  lastSyncTime_ = time;
  ct_.predictionTime = time;
  ct_.correctionTime = time;
  for (auto& neighbor : neighbors_) {
    neighbor.ct.predictionTime = time;
    neighbor.ct.correctionTime = time;
  }
  publishProgress();
  timeSet(time);
}

long AbstractTimeCluster::getTimeStepRate() const { return timeStepRate_; }

long AbstractTimeCluster::getStepsUntilSync() const { return ct_.stepsUntilSync; }

bool AbstractTimeCluster::regularStepsAhead(long steps) const {
  double time = ct_.correctionTime;
  for (long step = 0; step < steps; ++step) {
    const double size =
        ct_.timeStepSize(time, ct_.stepsSinceLastSync + step * ct_.timeStepRate, syncTime_);
    if (size != ct_.maxTimeStepSize) {
      return false;
    }
    time += size;
  }
  return true;
}

void AbstractTimeCluster::finalize() {
  // the event may belong to a stream runtime that goes away with the cluster
  progress_.publishEvent({});
}

double AbstractTimeCluster::getClusterTimes() { return ct_.getTimeStepSize(); }

void AbstractTimeCluster::setClusterTimes(double newTimeStepSize) {
  ct_.setTimeStepSize(newTimeStepSize);
}

std::vector<NeighborCluster>* AbstractTimeCluster::getNeighborClusters() { return &neighbors_; }

void AbstractTimeCluster::finishPhase() {}

void AbstractTimeCluster::printTimeoutMessage(std::chrono::seconds timeSinceLastUpdate) {
  logWarning(true) << "No update since " << timeSinceLastUpdate.count() << "[s] for cluster "
                   << description() << ".";
  reportState();
  if (timeoutFail()) {
    logError() << "Cluster" << description() << "timed out. Aborting simulation.";
  }
}

void AbstractTimeCluster::reportState() {
  logWarning(true) << "Cluster " << description() << " at state " << actorStateToString(state_)
                   << " mayPredict = " << mayPredict()
                   << " mayPredict (steps) = " << AbstractTimeCluster::mayPredict()
                   << " mayCorrect = " << mayCorrect()
                   << " mayCorrect (steps) = " << AbstractTimeCluster::mayCorrect()
                   << " maySync = " << maySync()
                   << " predictionsSinceSync = " << ct_.predictionsSinceLastSync
                   << " correctionsSinceSync = " << ct_.stepsSinceLastSync
                   << " stepsUntilSync = " << ct_.stepsUntilSync;
  for (const auto& neighbor : neighbors_) {
    logWarning(true) << "Neighbor with rate = " << neighbor.ct.timeStepRate
                     << "PredTime = " << neighbor.ct.predictionTime
                     << "CorrTime = " << neighbor.ct.correctionTime
                     << "predictionsSinceSync = " << neighbor.ct.predictionsSinceLastSync
                     << "correctionsSinceSync = " << neighbor.ct.stepsSinceLastSync
                     << "stepsUntilSync = " << neighbor.ct.stepsUntilSync;
  }
}

bool AbstractTimeCluster::timeoutFail() const { return false; }

} // namespace seissol::solver
