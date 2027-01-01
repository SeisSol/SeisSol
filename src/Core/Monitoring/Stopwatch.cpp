// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Stopwatch.h"

#include "Core/Common/Unit.h"
#include "Core/Numerical/Statistics.h"

#include <string>
// clock_gettime is POSIX and only declared by the C header
#include <time.h> // NOLINT(modernize-deprecated-headers)
#include <utils/logger.h>

namespace seissol {

Stopwatch::Stopwatch() = default;

/**
 * Reset the stopwatch to zero
 */
void Stopwatch::reset() { time_ = 0; }

/**
 * starts the time measuring
 */
void Stopwatch::start() { (void)clock_gettime(CLOCK_MONOTONIC, &startTime_); }

double Stopwatch::split() {
  struct timespec end{};
  (void)clock_gettime(CLOCK_MONOTONIC, &end);

  return seconds(difftime(startTime_, end));
}

double Stopwatch::pause() {
  struct timespec end{};
  (void)clock_gettime(CLOCK_MONOTONIC, &end);

  time_ += difftime(startTime_, end);
  return seconds(time_);
}

double Stopwatch::stop() {
  const double time = pause();
  reset();
  return time;
}

statistics::Summary Stopwatch::printTime(const std::string& text) const {
  return print(text, seconds(time_));
}

statistics::Summary Stopwatch::print(const std::string& text, double time) {
  const auto summary = statistics::parallelSummary(time);

  logInfo() << text.c_str() << UnitTime.formatTime(summary.mean).c_str()
            << "(per rank:" << UnitTime.formatScientific(summary.mean, summary.std).c_str()
            << "; range: [" << UnitTime.formatScientific(summary.min).c_str() << ","
            << UnitTime.formatScientific(summary.max).c_str() << "])";
  return summary;
}

} // namespace seissol
