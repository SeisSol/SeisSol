// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYFEATURE_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/Plasticity/Output/PlasticMoment.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Setup/MaterialPoints.h"

#include <cstddef>
#include <string>
#include <vector>

namespace seissol::kernels {

/**
 * The plasticity as a feature of a run: its variables in the storage of the cells (without memory
 * if the run has no plasticity), which cells may yield and their parameters (from its easi
 * files), a cell stage per cluster that lets the cells yield after each correction, and the
 * plastic moment for the energy output (PlasticMoment).
 */
class PlasticityFeature : public seissol::solver::Feature, public writer::EnergyContribution {
  public:
  /// The plasticity of the cells `cells` of the mesh `mesh`, with the parameters of the cells from
  /// the easi files `files`, one for each simulation of the run. The shear modulus the plastic
  /// strain is formed with is the one of the material of a cell, or, where the run samples the
  /// material inside the cells, the one at the nodes of the plastic strain: of the samples where
  /// they are the nodes, and else queried there from `materialSource`.
  PlasticityFeature(RunContext& run,
                    initializer::parameters::PlasticityParameters parameters,
                    std::vector<std::string> files,
                    initializer::MaterialSource materialSource,
                    GlobalDataStore& globalData,
                    LTS::Storage& cells,
                    const geometry::MeshReader& mesh);

  [[nodiscard]] const char* name() const override { return "plasticity"; }

  void addStorage(LTS::Storage& cells) override;

  /// marks the cells that may yield: not those of its disabled mesh groups, nor those of a
  /// material without the stresses of a solid
  void layoutCells(LTS::Storage& cells) override;

  void addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) override;

  /// the parameters of the cells (of the materials with the stresses of a solid), from the easi
  /// files of the simulations they hold
  void initModel(const geometry::MeshReader& mesh,
                 LTS::Storage& cells,
                 const LTS::Backmap& backmap) override;

  void sizeScratchpads(LTS::Storage& cells) override;

  void recordBatches(LTS::Storage& cells) override;

  void registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                          LTS::Storage& cells) override;

  void addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) override {
    moment_.addEnergies(energies, simulationCount);
  }

  void addHostData(initializer::HostData& hostData) override { moment_.addHostData(hostData); }

  void computeEnergies(writer::EnergiesStorage& energies, bool volume) override {
    moment_.computeEnergies(energies, volume);
  }

  void printEnergies(const writer::EnergiesStorage& energies,
                     std::size_t sim,
                     const writer::EnergyPrinting& printing,
                     bool volume) const override {
    moment_.printEnergies(energies, sim, printing, volume);
  }

  private:
  RunContext& run_;
  initializer::parameters::PlasticityParameters parameters_;
  std::vector<std::string> files_;
  initializer::MaterialSource materialSource_;
  GlobalDataStore& globalData_;
  PlasticMoment moment_;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYFEATURE_H_
