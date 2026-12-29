// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_MINISEISSOLWRITER_H_
#define SEISSOL_SRC_CORE_MONITORING_MINISEISSOLWRITER_H_

#include <optional>
#include <string>
#include <vector>

namespace seissol {
class SystemInfo;
} // namespace seissol

namespace seissol::io {
class WrittenFiles;
} // namespace seissol::io

namespace seissol::writer {
/**
 * The timings mini SeisSol measures to weight the ranks in the partitioning.
 *
 * They are measured while the mesh is read; they are recorded then and written with the rest of the
 * output once it is set up.
 */
class MiniSeisSolWriter {
  public:
  //! Keeps this rank's measurement until it can be written.
  void record(double elapsedTime, double weight);

  //! Writes the recorded measurements of all ranks next to @p outputPrefix, if there are any,
  //! marked as those of the run @p runId, with the hosts of the ranks from @p systemInfo; adds the
  //! table to @p files . Collective: every rank has to call it.
  void write(const std::string& outputPrefix,
             const std::string& runId,
             const SystemInfo& systemInfo,
             io::WrittenFiles& files) const;

  private:
  /// The time this rank took for the work of mini SeisSol, in seconds, and its weight in the
  /// partition (the inverse of it).
  struct Measurement {
    double elapsedTime;
    double weight;
  };
  std::optional<Measurement> measurement_;
};
} // namespace seissol::writer

#endif // SEISSOL_SRC_CORE_MONITORING_MINISEISSOLWRITER_H_
