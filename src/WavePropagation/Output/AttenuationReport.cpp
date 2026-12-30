// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AttenuationReport.h"

#include "Core/Parallel/MPI.h"
#include "WavePropagation/Physics/Relaxation.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <mpi.h>
#include <sstream>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::physics {

void AttenuationSummary::add(std::size_t kind,
                             const AttenuatedWaves& waves,
                             const std::vector<double>& omegas) {
  if (!std::isinf(waves.target.quality)) {
    deviation = std::max(deviation, waves.relaxation.deviation(waves.target, omegas));
    return;
  }
  for (const auto omega : omegas) {
    const double quality = waves.relaxation.quality(omega);
    if (!std::isinf(quality)) {
      ranges.at(kind).lowest = std::min(ranges.at(kind).lowest, quality);
      ranges.at(kind).highest = std::max(ranges.at(kind).highest, quality);
    }
  }
}

void AttenuationSummary::add(const AttenuationSummary& other) {
  deviation = std::max(deviation, other.deviation);
  for (std::size_t kind = 0; kind < ranges.size(); ++kind) {
    ranges[kind].lowest = std::min(ranges[kind].lowest, other.ranges[kind].lowest);
    ranges[kind].highest = std::max(ranges[kind].highest, other.ranges[kind].highest);
  }
}

void reportAttenuation(const std::string& config,
                       std::size_t mechanisms,
                       const FrequencyBand& band,
                       const AttenuationSummary& summary) {
  // From here on, the band is too wide for its mechanisms; three of them stay below 5 % over two
  // decades.
  constexpr double Acceptable = 0.2;

  const auto deviation = Mpi::mpi.allreduce(summary.deviation, MPI_MAX);
  std::string ranges;
  for (std::size_t kind = 0; kind < summary.ranges.size(); ++kind) {
    const auto lowest = Mpi::mpi.allreduce(summary.ranges[kind].lowest, MPI_MIN);
    const auto highest = Mpi::mpi.allreduce(summary.ranges[kind].highest, MPI_MAX);
    if (lowest <= highest) {
      std::ostringstream range;
      range << std::setprecision(3) << (ranges.empty() ? "" : " and ") << "from " << lowest
            << " to " << highest << " for the " << (kind == 0 ? "P" : "S") << " waves";
      ranges += range.str();
    }
  }

  const auto ofConfig = config.empty() ? config : " of " + config;
  if (deviation < 0 && ranges.empty()) {
    logWarning() << ("The material" + ofConfig +
                     " has neither quality factors (Qp and Qs) nor relaxation mechanisms, so the "
                     "waves lose nothing.")
                        .c_str();
    return;
  }

  std::ostringstream inBand;
  inBand << std::setprecision(3) << "From " << band.central / std::sqrt(band.ratio) << " to "
         << band.central * std::sqrt(band.ratio) << " Hz, ";
  const auto ofMechanisms = std::to_string(mechanisms) +
                            (mechanisms == 1 ? " relaxation mechanism" : " relaxation mechanisms");
  if (deviation >= 0) {
    std::ostringstream text;
    text << std::setprecision(3) << inBand.str() << "the attenuation" << ofConfig << " by "
         << ofMechanisms << " follows the quality factors to within " << deviation * 100 << " %.";
    if (deviation > Acceptable) {
      text << " Take more mechanisms or a smaller FreqRatio for a closer fit.";
      logWarning() << text.str().c_str();
    } else {
      logInfo() << text.str().c_str();
    }
  }
  if (!ranges.empty()) {
    logInfo() << (inBand.str() + "the " + ofMechanisms + " of the material file" + ofConfig +
                  " result in quality factors " + ranges + ".")
                     .c_str();
  }
}

} // namespace seissol::physics
