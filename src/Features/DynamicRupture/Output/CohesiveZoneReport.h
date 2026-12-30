// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONEREPORT_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONEREPORT_H_

#include "Core/Common/Json.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/HostData.h"
#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>

namespace seissol::dr::output {

/**
 * Says at the end of the run how well the mesh has resolved the cohesive zones of the ruptures,
 * i.e. the strips behind their fronts in which the strength falls to its dynamic level: how wide
 * they were, how many faces of the faults that is, and whether the order of the cells needs more
 * (see cohesiveZoneWidth() and requiredFaces()).
 */
class CohesiveZoneReport : public Module {
  public:
  /// For the faces `faces` of the faults of `mesh`, in `simulationCount` simulations; registers
  /// with `modules`.
  CohesiveZoneReport(Modules& modules,
                     const geometry::MeshReader& mesh,
                     DynamicRupture::Storage& faces,
                     std::size_t simulationCount);

  [[nodiscard]] seissol::initializer::HostData hostData() const override;

  [[nodiscard]] bool processesAsynchronously() const override { return true; }

  void simulationEnd() override;

  /// What it has said, for the summary of the run: per simulation; null without a rupture.
  [[nodiscard]] const json::Value& summary() const { return summary_; }

  private:
  const geometry::MeshReader* mesh_;
  DynamicRupture::Storage* faces_;
  std::size_t simulationCount_;
  json::Value summary_;
};

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONEREPORT_H_
