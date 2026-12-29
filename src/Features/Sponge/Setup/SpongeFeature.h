// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SETUP_SPONGEFEATURE_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SETUP_SPONGEFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/Sponge/SpongeParameters.h"

namespace seissol::kernels {

/**
 * The sponge as a feature of a run: the waves decay in the cells of a layer, which an easi file
 * gives, or the distance from the absorbing boundary (see docs/sponge.rst). It adds the rates at
 * which the waves decay to the storage of the cells (without memory if the run has no sponge), and
 * a cell stage per cluster that lets them decay after each correction.
 */
class SpongeFeature : public seissol::solver::Feature {
  public:
  SpongeFeature(RunContext& run,
                initializer::parameters::SpongeParameters parameters,
                GlobalDataStore& globalData);

  [[nodiscard]] const char* name() const override { return "sponge"; }

  void addStorage(LTS::Storage& cells) override;

  void addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) override;

  /// the rates of the cells at their vertices, from the easi file and for the layers at the
  /// absorbing boundary, and which cells have any
  void initModel(const geometry::MeshReader& mesh,
                 LTS::Storage& cells,
                 const LTS::Backmap& backmap) override;

  void recordBatches(LTS::Storage& cells) override;

  private:
  RunContext& run_;
  initializer::parameters::SpongeParameters parameters_;
  GlobalDataStore& globalData_;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_SPONGE_SETUP_SPONGEFEATURE_H_
