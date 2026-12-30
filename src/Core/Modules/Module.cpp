// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Module.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <utils/logger.h>
#include <vector>

namespace seissol {
Module::Module() : lastSyncPoint_(-std::numeric_limits<double>::infinity()) {}

Module::~Module() = default;

double Module::potentialSyncPoint(double currentTime, double timeTolerance, bool forceSyncPoint) {
  if (std::abs(currentTime - lastSyncPoint_) < timeTolerance) {
    logDebug() << "Ignoring duplicate synchronization point at time" << currentTime
               << "; the last sync point was at " << lastSyncPoint_;
  } else if (dueAt(currentTime, timeTolerance, forceSyncPoint)) {
    syncPoint(currentTime);
    markSyncPoint(currentTime, timeTolerance);
  }

  return nextSyncPoint();
}

void Module::markSyncPoint(double currentTime, double timeTolerance) {
  lastSyncPoint_ = currentTime;
  // a synchronization point before the next one of the interval, i.e. an extra one, does not move
  // the interval
  if (nextSyncPoint_ - currentTime < timeTolerance) {
    nextSyncPoint_ += isyncInterval_;
  }
  // (one next to a point of the interval is over with it)
  nextExtraSyncPoint_ = extraSyncPointAfter(currentTime + timeTolerance);
}

double Module::extraSyncPointAfter(double time) const {
  const auto next = std::ranges::upper_bound(extraSyncPoints_, time);
  return next == extraSyncPoints_.end() ? std::numeric_limits<double>::infinity() : *next;
}

bool Module::dueAt(double currentTime, double timeTolerance, bool forceSyncPoint) const {
  // a duplicate of the last synchronization point is none
  return std::abs(currentTime - lastSyncPoint_) >= timeTolerance &&
         (forceSyncPoint || followsSyncPoints_ ||
          std::abs(currentTime - nextSyncPoint()) < timeTolerance);
}

void Module::setSimulationStartTime(double time) {
  lastSyncPoint_ = time;

  // take the next expected sync point TODO: forward tolerance
  // (calculated from time point 0)
  constexpr double Tolerance = 1e-6;
  nextExtraSyncPoint_ = extraSyncPointAfter(time + Tolerance);
  nextSyncPoint_ = 0;
  while (nextSyncPoint_ - time < Tolerance) {
    const auto currNextSyncPoint = nextSyncPoint_;
    nextSyncPoint_ += isyncInterval_;
    if (currNextSyncPoint == nextSyncPoint_) {
      // no time advancement (i.e. 0 or too small)
      // just jump to the init time
      nextSyncPoint_ = time;
      break;
    }
  }
}

/**
 * Set the synchronization interval for this module
 *
 * This is only required for modules that register for ModuleHook::SynchronizationPoint.
 */
void Module::setSyncInterval(double interval) {
  if (isyncInterval_ != 0) {
    logError() << "Synchronization interval is already set";
  }
  isyncInterval_ = interval;
}

void Module::addExtraSyncPoints(const std::vector<double>& points) {
  extraSyncPoints_.insert(extraSyncPoints_.end(), points.begin(), points.end());
  std::ranges::sort(extraSyncPoints_);
}

void Module::followSyncPoints() {
  setSyncInterval(std::numeric_limits<double>::infinity());
  followsSyncPoints_ = true;
}
} // namespace seissol
