// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_

#include "Core/Modules/Module.h"
#include "Core/TimeStepping/Layout/Halo.h"

namespace seissol::writer {

/// Brings the unknowns of the ghost cells (LTS::DofsHalo) up to date, for the outputs that read
/// both sides of a fault between two ranks: the energies and the fault output.
class DofSync : public seissol::Module {
  public:
  void setup(const initializer::MeshLayout& layout, LTS::Storage* storage);
  /// Collective. Exchanges the unknowns in the memory of the host, so those of the device have to
  /// be copied there first; does nothing if the last call was for the same `time`.
  void syncDofs(double time);

  private:
  initializer::MeshLayout layout_;
  LTS::Storage* storage_{nullptr};
  double time_{-1};
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_DOFSYNC_H_
