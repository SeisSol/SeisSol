// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_SOURCETERMFEATURE_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_SOURCETERMFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/SourceTerm/SourceParameters.h"

namespace seissol::sourceterm {

/**
 * The point sources as a feature of a run: once the cells have their materials, it reads the
 * sources from their file (if the run has any) and adds them as a stage to the clusters of the
 * cells they lie in.
 */
class SourceTermFeature : public solver::Feature {
  public:
  /// The sources that `parameters` name, in the cells of `mesh` (in the storage of the cells by
  /// `backmap`), for the simulations of `settings`.
  SourceTermFeature(initializer::parameters::SourceParameters parameters,
                    const geometry::MeshReader& mesh,
                    LTS::Backmap& backmap,
                    const SimulationSettings& settings);

  [[nodiscard]] const char* name() const override { return "point sources"; }

  void initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) override;

  private:
  initializer::parameters::SourceParameters parameters_;
  const geometry::MeshReader& mesh_;
  LTS::Backmap& backmap_;
  SimulationSettings settings_;
};

} // namespace seissol::sourceterm

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_SETUP_SOURCETERMFEATURE_H_
