// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_MONITORING_STOPWATCH_H_
#define SEISSOL_SRC_CORE_MONITORING_STOPWATCH_H_

#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"

#include <time.h>
#include <utils/logger.h>

namespace seissol {

/** Returns the time difference in nanoseconds. */
inline long long difftime(const timespec& start, const timespec& end) {
  return 1000000000L * (end.tv_sec - start.tv_sec) + end.tv_nsec - start.tv_nsec;
}

inline double seconds(long long time) { return 1.0e-9 * time; }

/**
 * Adds up the wall time of a stretch of the program that may be interrupted, on this rank: start()
 * and pause() bound its parts.
 */
class Stopwatch {
  private:
  struct timespec startTime_{};

  /** Time already spent */
  long long time_{0};

  public:
  /**
   * Constructor
   *
   * resets the Stopwatch
   */
  Stopwatch();

  /**
   * Destructor
   */
  ~Stopwatch() = default;

  /**
   * Reset the stopwatch to zero
   */
  void reset();

  /**
   * starts the time measuring
   */
  void start();

  /**
   * The time since the last start() in seconds, whether or not the stopwatch was paused since;
   * without the parts before.
   */
  double split();

  /**
   * Ends the part since start(), and returns the time of all parts since the last reset, in
   * seconds.
   */
  double pause();

  /**
   * As pause(), and resets the stopwatch.
   */
  double stop();

  /**
   * Collective operation, printing avg, min and max time, without a part that still runs
   *
   * @return the statistics of the time over the ranks (complete on rank 0 only)
   */
  [[nodiscard]] statistics::Summary printTime(const std::string& text) const;

  /**
   * Collective operation, printing avg, min and max of @p time
   *
   * @return the statistics of @p time over the ranks (complete on rank 0 only)
   */
  static statistics::Summary print(const std::string& text, double time);
};

} // namespace seissol

#endif // SEISSOL_SRC_CORE_MONITORING_STOPWATCH_H_
