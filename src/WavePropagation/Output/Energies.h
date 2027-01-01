// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ENERGIES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ENERGIES_H_

#include "Core/Common/Unit.h"
#include "Core/Memory/HostData.h"
#include "Core/Numerical/ExactSum.h"
#include "WavePropagation/Physics/EnergyBase.h"

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace seissol::writer {

/// Resolves an EnergyUnit to the SIUnit used for formatting.
const SIUnit& siUnit(model::EnergyUnit unit);

/**
 * The energies of the energy output, by their names, each for every simulation of the run: those
 * of the materials of the wave propagation (model::EnergyCompute), and those that the features add
 * (EnergyContribution). They are summed exactly over the cells and faces of all ranks (see
 * numerical::ExactSum), so that they depend neither on the number of threads nor on the partition.
 */
class EnergiesStorage {
  public:
  void setSimcount(size_t count);
  /// Registers an energy. Registering the same name twice is a programming
  /// error and aborts; so is an empty name.
  size_t addEnergy(const model::EnergyDescriptor& descriptor);
  /// Registers the energy `descriptor` of the part `part` of the domain (e.g. "sponge") as one of
  /// its own, besides that of the rest: with its name and its group behind the prefix `<part>_`
  /// (see nameInPart()), and the heading of the group as that "in the <part>".
  size_t addEnergyInPart(std::string_view part, const model::EnergyDescriptor& descriptor);
  /// The name of the energy `name` in the part `part` of the domain (see addEnergyInPart()).
  [[nodiscard]] static std::string nameInPart(std::string_view part, std::string_view name);
  /// Adds `sum` to what this rank has of the energy `name` in the simulation `sim`.
  void add(std::string_view name, size_t sim, const numerical::ExactSum& sum);
  /// Sums up what the ranks have added; from then on, energy() gives the energies. Collective.
  void sumOverRanks();
  /// the energy as of the last sumOverRanks()
  [[nodiscard]] double energy(size_t handle, size_t sim) const;
  [[nodiscard]] double energy(std::string_view name, size_t sim) const;
  [[nodiscard]] bool has(std::string_view name) const;
  [[nodiscard]] const std::vector<model::EnergyDescriptor>& descriptors() const;
  /// sets all energies to zero
  void reset();
  /// The handles of the energies that an output computes, in the order of their registration: all,
  /// or those of every output only if it skips the energies of the volume (`volume`).
  [[nodiscard]] std::vector<std::size_t> computed(bool volume) const;

  private:
  [[nodiscard]] size_t handleOf(std::string_view name) const;

  /// Keeps `text` for the descriptors, which only refer to their texts.
  std::string_view keep(std::string text);

  std::size_t simcount_{1};
  /// what has been added on this rank, and the values of the sums over all ranks
  std::vector<numerical::ExactSum> sums_;
  std::vector<double> values_;
  std::vector<model::EnergyDescriptor> descriptors_;
  // (shared, so that a copy of the storage keeps what its descriptors refer to)
  std::vector<std::shared_ptr<const std::string>> texts_;
  std::map<std::string, size_t, std::less<>> handles_;
};

/// How the energy output prints an energy for a simulation: as its prefix, and with its precision.
struct EnergyPrinting {
  std::string prefix;
  int precision{6};
};

/**
 * The energies that a feature adds to the energy output (see EnergyOutput), e.g. the frictional
 * work on the faults or the plastic moment. The energy output asks every feature of a run that is
 * one; it sums the energies of all ranks, prints them and writes them.
 */
class EnergyContribution {
  public:
  EnergyContribution() = default;
  virtual ~EnergyContribution() = default;

  EnergyContribution(const EnergyContribution&) = delete;
  EnergyContribution(EnergyContribution&&) = delete;
  auto operator=(const EnergyContribution&) = delete;
  auto operator=(EnergyContribution&&) = delete;

  /// registers its energies in `energies`, once, for the `simulationCount` simulations of the run
  virtual void addEnergies(EnergiesStorage& energies, std::size_t simulationCount) = 0;

  /// adds the data it reads to the host copies `hostData` of the energy output
  virtual void addHostData(initializer::HostData& hostData) = 0;

  /// adds its energies on this rank to `energies` (EnergiesStorage::add()), with sums that do not
  /// depend on the threads (see numerical::ThreadSums); `volume` says whether the output computes
  /// the energies of the volume this time
  virtual void computeEnergies(EnergiesStorage& energies, bool volume) = 0;

  /// once the energies of all ranks are summed in `energies`, at the output at the time `time`
  /// (collective), e.g. to follow how they change
  virtual void energiesSummed(const EnergiesStorage& /*energies*/, double /*time*/) {}

  /// prints its energies of the simulation `sim`, besides those that the output prints by their
  /// groups; `volume` says whether the output computed the energies of the volume this time
  virtual void printEnergies(const EnergiesStorage& /*energies*/,
                             std::size_t /*sim*/,
                             const EnergyPrinting& /*printing*/,
                             bool /*volume*/) const {}

  /// whether the run may stop now, e.g. since nothing moves anymore; the same on all ranks
  /// (collective). The output stops the run when one of the contributions says so.
  [[nodiscard]] virtual bool mayStop() { return false; }
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ENERGIES_H_
