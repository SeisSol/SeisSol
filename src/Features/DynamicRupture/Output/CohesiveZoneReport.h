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
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>

namespace seissol::dr::output {

/**
 * Says at the end of the run how well the mesh has resolved the cohesive zones of the ruptures,
 * i.e. the strips behind their fronts in which the strength falls to its dynamic level: how wide
 * they were, how many faces of the faults that is, and whether the order of the cells needs more
 * (see cohesiveZoneWidth() and requiredFaces()). At the start of the run, it says the same of the
 * ruptures that can come, from the parameters and the initial state of the faults (see
 * expectedCohesiveZoneWidth()).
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

  /// Says at the start what to expect of ruptures on faults with the parameters `parameters`,
  /// which are in their initial state, on the host. Nothing for the laws that impose the slip.
  /// Collective.
  void expect(const seissol::initializer::parameters::DRParameters& parameters);

  void simulationEnd() override;

  /// What it has said at the end, for the summary of the run: per simulation; null without a
  /// rupture.
  [[nodiscard]] const json::Value& summary() const { return summary_; }

  /// What it has said at the start, likewise; null where no rupture can spread.
  [[nodiscard]] const json::Value& expected() const { return expected_; }

  private:
  const geometry::MeshReader* mesh_;
  DynamicRupture::Storage* faces_;
  std::size_t simulationCount_;
  json::Value summary_;
  json::Value expected_;
};

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONEREPORT_H_
