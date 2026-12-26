// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "GhostCluster.h"

#include "Core/Common/Instrumentation.h"
#include "Core/Parallel/Trace.h"
#include "Core/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/HaloTransport.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::solver {
void GhostCluster::sendCopyLayers(long target, const std::vector<ActorEvent>& after) {
  SCOREP_USER_REGION("sendCopyLayers", SCOREP_USER_REGION_TYPE_FUNCTION)
  assert(!sending_);
  sending_ = true;
  sendTarget_ = target;
  // (ordered on a stream, or in a task graph, the transport records the exchange itself)
  sendTraceBegin_ = monitoring::Trace::recording() && !transport_->streamOrdered()
                        ? monitoring::Trace::now()
                        : -1;
  transport_->startSendAfter(after);
  sentMessages_ += copyRegionCount_;
}

void GhostCluster::receiveGhostLayers(long target, const std::vector<ActorEvent>& after) {
  SCOREP_USER_REGION("receiveGhostLayers", SCOREP_USER_REGION_TYPE_FUNCTION)
  assert(!receiving_);
  receiving_ = true;
  receiveTarget_ = target;
  receiveTraceBegin_ = monitoring::Trace::recording() && !transport_->streamOrdered()
                           ? monitoring::Trace::now()
                           : -1;
  transport_->startReceiveAfter(after);
  receivedMessages_ += ghostRegionCount_;
}

bool GhostCluster::testForCopyLayerSends() {
  SCOREP_USER_REGION("testForCopyLayerSends", SCOREP_USER_REGION_TYPE_FUNCTION)
  return transport_->testSend();
}

bool GhostCluster::testForGhostLayerReceives() {
  SCOREP_USER_REGION("testForGhostLayerReceives", SCOREP_USER_REGION_TYPE_FUNCTION)
  return transport_->testReceive();
}

long GhostCluster::finalSteps() const {
  return (ct_.stepsUntilSync + ct_.timeStepRate - 1) / ct_.timeStepRate * ct_.timeStepRate;
}

long GhostCluster::exchangePeriod() const {
  // the clusters this one follows are the copy layers of one time cluster, with the same steps
  assert(!neighbors_.empty() && std::ranges::all_of(neighbors_, [&](const auto& copy) {
    return copy.ct.timeStepRate == neighbors_.front().ct.timeStepRate;
  }));
  return std::max(ct_.timeStepRate, neighbors_.front().ct.timeStepRate);
}

long GhostCluster::commonProgress(long ClusterTimes::* progress) const {
  long common = std::numeric_limits<long>::max();
  for (const auto& copy : neighbors_) {
    common = std::min(common, copy.ct.*progress);
  }
  return common;
}

bool GhostCluster::reachesSync(long progress) const {
  return neighbors_.front().progress->stepsUntilSync.load(std::memory_order_relaxed) <= progress;
}

std::vector<ActorEvent> GhostCluster::writesOfCopyLayers() const {
  std::vector<ActorEvent> events;
  events.reserve(neighbors_.size());
  for (const auto& copy : neighbors_) {
    events.push_back(writesOf(copy));
  }
  return events;
}

std::vector<ActorEvent> GhostCluster::readsOfCopyLayers() const {
  std::vector<ActorEvent> events;
  events.reserve(neighbors_.size());
  for (const auto& copy : neighbors_) {
    events.push_back(readsOf(copy));
  }
  return events;
}

void GhostCluster::advanceReceived(long target) {
  while (ct_.predictionsSinceLastSync < target) {
    ct_.predictionTime += std::min(syncTime_ - ct_.predictionTime, ct_.maxTimeStepSize);
    ct_.predictionsSinceLastSync += ct_.timeStepRate;
    ct_.predictionsSinceStart += ct_.timeStepRate;
  }
  publishTransportEvent();
  publishProgress();
}

void GhostCluster::advanceSent(long target) {
  while (ct_.stepsSinceLastSync < target) {
    ct_.correctionTime += timeStepSize();
    ct_.stepsSinceLastSync += ct_.timeStepRate;
    ct_.stepsSinceStart += ct_.timeStepRate;
    ++numberOfTimeSteps_;
  }
  publishTransportEvent();
  publishProgress();
}

void GhostCluster::publishTransportEvent() {
  if (transport_->streamOrdered()) {
    // the copy layers wait for the exchanges on the device; the event stays reserved while this
    // cluster publishes it, and while anybody keeps a copy of it to wait for it later
    publishEvent(transport_->latestEvent());
  }
}

ActResult GhostCluster::act() {
  const auto stateBefore = state_;
  const auto receivedBefore = ct_.predictionsSinceLastSync;
  const auto sentBefore = ct_.stepsSinceLastSync;

  if (state_ == ActorState::Synced) {
    // restart after the synchronization point, once reset
    if (ct_.stepsSinceLastSync == 0) {
      start();
      state_ = ActorState::Corrected;
    }
  } else {
    // the progress of the copy layers starts the sends and receives
    refreshNeighbors();
    startDeferred();

    if (receiving_ && testForGhostLayerReceives()) {
      receiving_ = false;
      traceTransfer(false);
      advanceReceived(receiveTarget_);
    }
    if (sending_ && testForCopyLayerSends()) {
      sending_ = false;
      traceTransfer(true);
      advanceSent(sendTarget_);
    }

    const auto finalSteps = this->finalSteps();
    if (!receiving_ && !sending_ && !deferredReceive_.waiting && !deferredSend_.waiting &&
        ct_.predictionsSinceLastSync >= finalSteps && ct_.stepsSinceLastSync >= finalSteps) {
      state_ = ActorState::Synced;
    }
  }

  ActResult result;
  result.isStateChanged = state_ != stateBefore || ct_.predictionsSinceLastSync != receivedBefore ||
                          ct_.stepsSinceLastSync != sentBefore;
  trackProgress(result.isStateChanged);
  return result;
}

void GhostCluster::DeferredTransfer::defer(long newTarget, std::vector<ActorEvent> newEvents) {
  assert(!waiting);
  waiting = true;
  target = newTarget;
  events = std::move(newEvents);
  since = Clock::now();
  nextLook = since;
}

bool GhostCluster::DeferredTransfer::ready() {
  if (!waiting) {
    return false;
  }
#ifdef ACL_DEVICE
  // Each question takes a lock of the driver that the threads which launch work need as well. So
  // only one event gets asked in vain, and the next look comes the later, the longer the wait.
  constexpr int LooksPerWait = 32;
  const auto now = Clock::now();
  if (now < nextLook) {
    return false;
  }
  while (!events.empty()) {
    const auto& event = events.back();
    if (event && !device::DeviceInstance::instance().api().isEventCompleted(event.get())) {
      nextLook = now + (now - since) / LooksPerWait;
      return false;
    }
    events.pop_back();
  }
#endif
  events.clear();
  waiting = false;
  return true;
}

void GhostCluster::startDeferred() {
  if (deferredSend_.ready()) {
    sendCopyLayers(deferredSend_.target);
  }
  if (deferredReceive_.ready()) {
    receiveGhostLayers(deferredReceive_.target);
  }
}

void GhostCluster::start() {
  receiveGhostLayers(std::min(exchangePeriod(), finalSteps()), readsOfCopyLayers());
}

void GhostCluster::handleNeighborPrediction(const NeighborCluster& /*neighbor*/) {
  // The copy layers have new data for the remote cluster once all of them have predicted at least
  // up to the end of the current step of the remote cluster, and at the synchronization point. The
  // last of them to get there starts the send: none of them predicts further before that is over.
  const auto predictions = commonProgress(&ClusterTimes::predictionsSinceLastSync);
  if (reachesSync(predictions) || predictions >= ct_.nextCorrectionSteps()) {
    const auto rate = ct_.timeStepRate;
    const auto target = std::min((predictions + rate - 1) / rate * rate, finalSteps());
    if (transport_->streamOrdered()) {
      // the send waits on the device until the copy layers have written the data
      sendCopyLayers(target, writesOfCopyLayers());
    } else if (concurrent()) {
      deferredSend_.defer(target, writesOfCopyLayers());
    } else {
      sendCopyLayers(target);
    }
  }
}

void GhostCluster::handleNeighborCorrection(const NeighborCluster& /*neighbor*/) {
  // The ghost layers may be overwritten once all copy layers have corrected up to the data received
  // last, and at the synchronization point. Before a correction, a copy layer has predicted exactly
  // as far as it has corrected afterwards. Again, the last of them starts the receive.
  const auto corrections = commonProgress(&ClusterTimes::stepsSinceLastSync);
  if (!reachesSync(corrections) && corrections < ct_.predictionsSinceLastSync) {
    return;
  }

  // Once everything up to the synchronization point has arrived, no further receive is posted;
  // start() posts the first one of the next interval.
  const auto finalSteps = this->finalSteps();
  if (ct_.predictionsSinceLastSync < finalSteps) {
    const auto target = std::min(ct_.predictionsSinceLastSync + exchangePeriod(), finalSteps);
    if (transport_->streamOrdered()) {
      // the receive waits on the device until the copy layers have read the last ghost data
      receiveGhostLayers(target, readsOfCopyLayers());
    } else if (concurrent()) {
      deferredReceive_.defer(target, readsOfCopyLayers());
    } else {
      receiveGhostLayers(target);
    }
  }
}

GhostCluster::GhostCluster(double maxTimeStepSize,
                           std::uint64_t timeStepRate,
                           std::string displayName,
                           std::string otherDisplayName,
                           const RemoteClusterPair& regions,
                           std::unique_ptr<HaloTransport> transport)
    : AbstractTimeCluster(maxTimeStepSize, timeStepRate), transport_(std::move(transport)),
      copyRegionCount_(regions.copy.size()), ghostRegionCount_(regions.ghost.size()),
      displayName_(std::move(displayName)), otherDisplayName_(std::move(otherDisplayName)) {
  // for the trace: the ranks the transfers go to and come from
  std::set<int> ranks;
  for (const auto* side : {&regions.copy, &regions.ghost}) {
    for (const auto& region : *side) {
      ranks.insert(region.rank);
    }
  }
  for (const auto rank : ranks) {
    traceRanks_ += (traceRanks_.empty() ? " ranks " : ",") + std::to_string(rank);
  }
}

void GhostCluster::reset() {
  // all transfers of the previous interval have completed when this cluster synchronized
  assert(!receiving_ && !sending_ && !deferredReceive_.waiting && !deferredSend_.waiting);
  AbstractTimeCluster::reset();

  // in a task graph, the exchanges wait for the work on the copy layers and on the ghost layers
  transport_->setHostTokens(hostRuntime_.neighborTokens(), hostRuntime_.sharedToken());
  transport_->setTraceName(description());

  // the copy layers have been reset before and published their steps until the synchronization
  // point, which are the same for all of them
  const auto& copy = neighbors_.front();
  transport_->startInterval(
      {.sendRate = copy.ct.timeStepRate,
       .sendSteps = copy.progress->stepsUntilSync.load(std::memory_order_relaxed),
       .receiveRate = ct_.timeStepRate,
       .receiveSteps = ct_.stepsUntilSync,
       .exchangePeriod = exchangePeriod()});
}

void GhostCluster::traceTransfer(bool send) {
  const auto begin = send ? sendTraceBegin_ : receiveTraceBegin_;
  if (begin < 0 || !monitoring::Trace::recording()) {
    return;
  }
  static const auto SendName = monitoring::Trace::name("send");
  static const auto ReceiveName = monitoring::Trace::name("receive");
  // at most one of each is in flight, so the spans of a track follow each other
  const auto track =
      send ? monitoring::Trace::track(&sendTarget_, description() + traceRanks_ + " send")
           : monitoring::Trace::track(&receiveTarget_, description() + traceRanks_ + " receive");
  monitoring::Trace::span(send ? SendName : ReceiveName, track, begin, monitoring::Trace::now());
}

std::string GhostCluster::description() const {
  return "comm-" + displayName_ + "-" + otherDisplayName_;
}

bool GhostCluster::timeoutFail() const { return abortOnTimeout_; }

void GhostCluster::reportState() {
  logWarning(true) << "Cluster" << description() << "received up to" << ct_.predictionsSinceLastSync
                   << (receiving_ ? "(receiving up to " + std::to_string(receiveTarget_) + ")"
                                  : std::string("(not receiving)"))
                   << "and sent up to" << ct_.stepsSinceLastSync
                   << (sending_ ? "(sending up to " + std::to_string(sendTarget_) + ")"
                                : std::string("(not sending)"))
                   << "of" << finalSteps() << "steps.";
  const auto transport = transport_->describe();
  if (!transport.empty()) {
    logWarning(true) << "Cluster" << description() << ":" << transport;
  }
  AbstractTimeCluster::reportState();
}

void GhostCluster::finalize() {
  // the events may belong to pools that go away before this cluster
  deferredSend_.events.clear();
  deferredReceive_.events.clear();
  AbstractTimeCluster::finalize();
  transport_->finalize();
}

std::size_t GhostCluster::sentMessages() const { return sentMessages_; }

std::size_t GhostCluster::receivedMessages() const { return receivedMessages_; }

} // namespace seissol::solver
