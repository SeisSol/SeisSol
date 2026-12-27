// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Module.h"

#include <cassert>
#include <cmath>
#include <limits>
#include <utils/logger.h>

namespace seissol {
Module::Module() : lastSyncPoint_(-std::numeric_limits<double>::infinity()) {}

Module::~Module() = default;

double Module::potentialSyncPoint(double currentTime, double timeTolerance, bool forceSyncPoint) {
  if (std::abs(currentTime - lastSyncPoint_) < timeTolerance) {
    logDebug() << "Ignoring duplicate synchronization point at time" << currentTime
               << "; the last sync point was at " << lastSyncPoint_;
  } else if (dueAt(currentTime, timeTolerance, forceSyncPoint)) {
    syncPoint(currentTime);
    markSyncPoint(currentTime);
  }

  return nextSyncPoint_;
}

void Module::markSyncPoint(double currentTime) {
  lastSyncPoint_ = currentTime;
  nextSyncPoint_ += isyncInterval_;
}

bool Module::dueAt(double currentTime, double timeTolerance, bool forceSyncPoint) const {
  // a duplicate of the last synchronization point is none
  return std::abs(currentTime - lastSyncPoint_) >= timeTolerance &&
         (forceSyncPoint || std::abs(currentTime - nextSyncPoint_) < timeTolerance);
}

double Module::syncPointAfter(double time, double interval, double timeTolerance) {
  double point = 0;
  while (point - time < timeTolerance) {
    const double last = point;
    point += interval;
    if (point == last) {
      // no time advancement (i.e. 0 or too small)
      // just jump to the init time
      return time;
    }
  }
  return point;
}

void Module::setSimulationStartTime(double time, double timeTolerance) {
  lastSyncPoint_ = time;
  nextSyncPoint_ = syncPointAfter(time, isyncInterval_, timeTolerance);
}

/**
 * Set the synchronization interval for this module
 *
 * This is only required for modules that register for {@link SYNCHRONIZATION_POINT}.
 */
void Module::setSyncInterval(double interval) {
  if (isyncInterval_ != 0) {
    logError() << "Synchronization interval is already set";
  }
  isyncInterval_ = interval;
}
} // namespace seissol
