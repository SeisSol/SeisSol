// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYFEATURE_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/Plasticity/Output/PlasticMoment.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "WavePropagation/Output/Energies.h"

#include <cstddef>

namespace seissol::kernels {

/**
 * The plasticity as a feature of a run: its variables in the storage of the cells (without memory
 * if the run has no plasticity), a cell stage per cluster that lets the cells yield after each
 * correction, and the plastic moment for the energy output (PlasticMoment).
 */
class PlasticityFeature : public seissol::solver::Feature, public writer::EnergyContribution {
  public:
  /// The plasticity of the cells `cells` of the mesh `mesh`.
  PlasticityFeature(RunContext& run,
                    initializer::parameters::PlasticityParameters parameters,
                    GlobalDataStore& globalData,
                    LTS::Storage& cells,
                    const geometry::MeshReader& mesh);

  [[nodiscard]] const char* name() const override { return "plasticity"; }

  void addStorage(LTS::Storage& cells) override;

  void addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) override;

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
  GlobalDataStore& globalData_;
  PlasticMoment moment_;
};

/// Sets the sizes of the scratchpads of the plasticity on a device in the copy and interior layers
/// of `cells`: for their cells that may yield.
void sizePlasticityScratchpads(LTS::Storage& cells);

/// Records the batches of the plasticity of the copy and interior layers of `cells` on a device.
void recordPlasticity(LTS::Storage& cells);

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYFEATURE_H_
