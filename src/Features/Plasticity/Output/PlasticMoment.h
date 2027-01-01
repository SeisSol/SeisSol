// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_OUTPUT_PLASTICMOMENT_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_OUTPUT_PLASTICMOMENT_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "WavePropagation/Output/Energies.h"

#include <cstddef>

namespace seissol::kernels {

/**
 * The plastic moment of the cells of a run for the energy output, from their plastic strain, if the
 * run has the plasticity (`enabled`); the output prints it with its share of the total moment, the
 * seismic moment of the faults included, if the run has the energies of faults.
 */
class PlasticMoment : public writer::EnergyContribution {
  public:
  /// the plastic moment of the cells `cells` of the mesh `mesh`
  PlasticMoment(LTS::Storage& cells, const geometry::MeshReader& mesh, bool enabled);

  void addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) override;

  void addHostData(initializer::HostData& hostData) override;

  void computeEnergies(writer::EnergiesStorage& energies, bool volume) override;

  void printEnergies(const writer::EnergiesStorage& energies,
                     std::size_t sim,
                     const writer::EnergyPrinting& printing,
                     bool volume) const override;

  private:
  LTS::Storage& cells_;
  const geometry::MeshReader& mesh_;
  bool enabled_;
  std::size_t simulationCount_{1};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_OUTPUT_PLASTICMOMENT_H_
