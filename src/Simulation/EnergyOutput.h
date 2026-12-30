// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_ENERGYOUTPUT_H_
#define SEISSOL_SRC_SIMULATION_ENERGYOUTPUT_H_

#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Unit.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Point/Csv.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Physics/Energy.h"

#include <array>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace seissol {
class SeisSol;
namespace writer {

/// The energies of a run: at every interval, it sums up those of the cells and of the features
/// (EnergyContribution) over all ranks, writes them to `<prefix>-energy.csv`, and prints them if
/// asked to; a feature may stop the run there. The outputs that skip the energies of the volume
/// have no rows for them (see EnergyOutputParameters::computeVolumeEnergiesEveryOutput).
class EnergyOutput : public Module {
  public:
  /// The energies of the cells `newStorage` of the mesh `newMeshReader`, and those that the
  /// features `contributions` add, written to `outputFileNamePrefix`-energy.csv as `parameters`
  /// say.
  void init(const seissol::geometry::MeshReader& newMeshReader,
            const LTS::Storage& newStorage,
            const std::string& outputFileNamePrefix,
            const seissol::initializer::parameters::EnergyOutputParameters& parameters,
            const std::vector<EnergyContribution*>& contributions);

  void processSyncPoint(double time) override;

  [[nodiscard]] initializer::HostData hostData() const override { return hostData_; }

  /// The energies come from the host copies of the data; an abort they ask for takes effect once
  /// all ranks have processed the same synchronization points (see Simulator::abort()).
  [[nodiscard]] bool processesAsynchronously() const override { return true; }

  void simulationStart(std::optional<double> checkpointTime) override;

  explicit EnergyOutput(seissol::SeisSol& seissolInstance) : seissolInstance_(seissolInstance) {}

  ~EnergyOutput() override;

  auto operator=(const EnergyOutput&) = delete;
  auto operator=(EnergyOutput&&) = delete;
  EnergyOutput(const EnergyOutput&) = delete;
  EnergyOutput(EnergyOutput&&) = delete;

  private:
  void computeVolumeEnergies();

  void computeEnergies();

  void printEnergies();

  /// Ends the run if any energy of the time `time` is infinite or NaN. Collective.
  void checkEnergies(double time) const;

  void writeEnergies(double time);

  seissol::SeisSol& seissolInstance_;

  [[nodiscard]] bool shouldComputeVolumeEnergies() const;

  bool isEnabled_ = false;
  bool isTerminalOutputEnabled_ = false;
  int terminalPrecision_ = 0;
  bool isFileOutputEnabled_ = false;
  int computeVolumeEnergiesEveryOutput_ = 1;
  int outputId_ = 0;

  std::string outputFileName_;
  //! The energies of every output, held by the rank that writes them.
  std::optional<io::instance::point::Csv> table_;

  const seissol::geometry::MeshReader* meshReader_ = nullptr;
  const LTS::Storage* ltsStorage_ = nullptr;
  //! what the energies get computed from
  initializer::HostData hostData_;

  //! The fused simulations of the run: the most that one of its configurations has.
  std::size_t simulationCount_{1};
  EnergiesStorage energiesStorage_{};
  //! what the features add, in their order
  std::vector<EnergyContribution*> contributions_;
};

} // namespace writer
} // namespace seissol

#endif // SEISSOL_SRC_SIMULATION_ENERGYOUTPUT_H_
