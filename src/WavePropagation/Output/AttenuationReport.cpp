// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AttenuationReport.h"

#include "Core/Parallel/MPI.h"
#include "WavePropagation/Physics/Relaxation.h"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <mpi.h>
#include <optional>
#include <sstream>
#include <string>
#include <utils/logger.h>

namespace seissol::physics {

void reportAttenuation(const std::string& config,
                       std::size_t mechanisms,
                       const FrequencyBand& band,
                       const std::optional<double>& deviation) {
  // From here on, the band is too wide for its mechanisms; three of them stay below 5 % over two
  // decades.
  constexpr double Acceptable = 0.2;
  constexpr double None = -1;

  const auto largest = Mpi::mpi.allreduce(deviation.value_or(None), MPI_MAX);
  const auto ofConfig = config.empty() ? config : " of " + config;
  std::ostringstream text;
  if (largest < 0) {
    text << "The material" << ofConfig << " has no quality factors (Qp and Qs), so the waves lose "
         << "nothing.";
    logWarning() << text.str().c_str();
    return;
  }
  text << std::setprecision(3) << "From " << band.central / std::sqrt(band.ratio) << " to "
       << band.central * std::sqrt(band.ratio) << " Hz, the attenuation" << ofConfig << " by "
       << mechanisms << (mechanisms == 1 ? " relaxation mechanism" : " relaxation mechanisms")
       << " follows the quality factors to within " << largest * 100 << " %.";
  if (largest > Acceptable) {
    text << " Take more mechanisms or a smaller FreqRatio for a closer fit.";
    logWarning() << text.str().c_str();
  } else {
    logInfo() << text.str().c_str();
  }
}

} // namespace seissol::physics
