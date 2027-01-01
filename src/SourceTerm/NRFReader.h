// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_SOURCETERM_NRFREADER_H_
#define SEISSOL_SRC_SOURCETERM_NRFREADER_H_

#include "NRF.h"

#include <string>

namespace seissol::sourceterm {

/// Reads the sources of an NRF file, all of them on every rank that calls it.
void readNRF(const char* filename, NRF& nrf);

/// Ends the program if the parts of `nrf`, as read from `filename`, do not fit together.
void checkNRF(const NRF& nrf, const std::string& filename);

} // namespace seissol::sourceterm

#endif // SEISSOL_SRC_SOURCETERM_NRFREADER_H_
