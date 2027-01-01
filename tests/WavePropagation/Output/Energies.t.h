// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "TestConfigs.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h"
#include "WavePropagation/Physics/EnergyBase.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <string_view>
#include <vector>

namespace seissol::unit_test {

using seissol::model::EnergyDescriptor;
using seissol::model::EnergyUnit;
using seissol::writer::EnergiesStorage;

namespace energies {

/// a sum of only one number
inline numerical::ExactSum of(double number) {
  numerical::ExactSum sum;
  sum += number;
  return sum;
}

} // namespace energies

TEST_CASE("EnergiesStorage handles") {
  EnergiesStorage storage;
  storage.setSimcount(1);

  const auto first = storage.addEnergy(EnergyDescriptor{.name = "first",
                                                        .unit = EnergyUnit::Scalar,
                                                        .group = {},
                                                        .groupLabel = {},
                                                        .shortLabel = {}});
  const auto second = storage.addEnergy(EnergyDescriptor{.name = "second",
                                                         .unit = EnergyUnit::Scalar,
                                                         .group = {},
                                                         .groupLabel = {},
                                                         .shortLabel = {}});
  const auto third = storage.addEnergy(EnergyDescriptor{.name = "third",
                                                        .unit = EnergyUnit::Scalar,
                                                        .group = {},
                                                        .groupLabel = {},
                                                        .shortLabel = {}});

  SUBCASE("handles are consecutive and follow registration order") {
    CHECK(first == 0);
    CHECK(second == 1);
    CHECK(third == 2);
    CHECK(storage.descriptors().size() == 3);
    // registration order, not the alphabetical order of the name -> handle map
    CHECK(storage.descriptors()[0].name == "first");
    CHECK(storage.descriptors()[1].name == "second");
    CHECK(storage.descriptors()[2].name == "third");
  }

  SUBCASE("lookup by name and by handle agree") {
    storage.add("second", 0, energies::of(17.0));
    storage.add("third", 0, energies::of(-3.0));
    storage.add("third", 0, energies::of(-0.5));
    storage.sumOverRanks();
    CHECK(storage.energy("second", 0) == 17.0);
    CHECK(storage.energy(second, 0) == 17.0);
    CHECK(storage.energy("third", 0) == -3.5);
    CHECK(storage.energy(third, 0) == -3.5);
  }

  SUBCASE("has() reports registration, and does not create entries") {
    CHECK(storage.has("first"));
    CHECK_FALSE(storage.has("frist"));
    CHECK(storage.descriptors().size() == 3);
  }

  SUBCASE("reset clears the values but keeps the handles") {
    storage.add("first", 0, energies::of(1.0));
    storage.sumOverRanks();
    storage.add("second", 0, energies::of(2.0));
    storage.reset();
    CHECK(storage.energy(first, 0) == 0.0);
    storage.sumOverRanks();
    CHECK(storage.energy(first, 0) == 0.0);
    CHECK(storage.energy(second, 0) == 0.0);
    CHECK(storage.descriptors().size() == 3);
    CHECK(storage.has("first"));
  }
}

TEST_CASE("EnergiesStorage energies of a part of the domain") {
  EnergiesStorage storage;
  const EnergyDescriptor labelled{.name = "kinetic",
                                  .unit = EnergyUnit::Power,
                                  .group = "waves",
                                  .groupLabel = "Energy of the waves:",
                                  .shortLabel = "kinetic"};
  const EnergyDescriptor bare{.name = "momentum",
                              .unit = EnergyUnit::Momentum,
                              .group = {},
                              .groupLabel = {},
                              .shortLabel = {}};
  storage.addEnergy(labelled);
  storage.addEnergyInPart("sponge", labelled);
  storage.addEnergy(bare);
  storage.addEnergyInPart("sponge", bare);

  CHECK(EnergiesStorage::nameInPart("sponge", "kinetic") == "sponge_kinetic");

  // the texts of the descriptors outlive the storage they were made in
  const auto copy = std::make_unique<EnergiesStorage>(storage);
  storage = EnergiesStorage();
  const auto& descriptors = copy->descriptors();
  REQUIRE(descriptors.size() == 4);
  CHECK(descriptors[1].name == "sponge_kinetic");
  CHECK(descriptors[1].unit == EnergyUnit::Power);
  CHECK(descriptors[1].group == "sponge_waves");
  CHECK(descriptors[1].groupLabel == "Energy of the waves in the sponge:");
  CHECK(descriptors[1].shortLabel == "kinetic");
  CHECK(descriptors[3].name == "sponge_momentum");
  CHECK(descriptors[3].group.empty());
  CHECK(descriptors[3].groupLabel.empty());

  // each has a value of its own
  copy->add("kinetic", 0, energies::of(1));
  copy->add("sponge_kinetic", 0, energies::of(2));
  copy->sumOverRanks();
  CHECK(copy->energy("kinetic", 0) == 1);
  CHECK(copy->energy("sponge_kinetic", 0) == 2);
}

TEST_CASE("EnergiesStorage multi-simulation indexing") {
  constexpr std::size_t Simcount = 4;
  EnergiesStorage storage;
  storage.setSimcount(Simcount);

  const auto alpha = storage.addEnergy(EnergyDescriptor{.name = "alpha",
                                                        .unit = EnergyUnit::Scalar,
                                                        .group = {},
                                                        .groupLabel = {},
                                                        .shortLabel = {}});
  const auto beta = storage.addEnergy(EnergyDescriptor{
      .name = "beta", .unit = EnergyUnit::Scalar, .group = {}, .groupLabel = {}, .shortLabel = {}});

  for (std::size_t sim = 0; sim < Simcount; ++sim) {
    storage.add("alpha", sim, energies::of(10.0 + static_cast<double>(sim)));
    storage.add("beta", sim, energies::of(100.0 + static_cast<double>(sim)));
  }
  storage.sumOverRanks();

  SUBCASE("simulations do not alias each other") {
    for (std::size_t sim = 0; sim < Simcount; ++sim) {
      CHECK(storage.energy(alpha, sim) == 10.0 + static_cast<double>(sim));
      CHECK(storage.energy("beta", sim) == 100.0 + static_cast<double>(sim));
    }
  }

  SUBCASE("reset clears every simulation") {
    storage.reset();
    for (std::size_t sim = 0; sim < Simcount; ++sim) {
      CHECK(storage.energy(alpha, sim) == 0.0);
      CHECK(storage.energy(beta, sim) == 0.0);
    }
  }
}

TEST_CASE("An energy output without the volume leaves out its energies") {
  EnergiesStorage storage;
  const auto add = [&](std::string_view name, bool everyOutput) {
    return storage.addEnergy(EnergyDescriptor{.name = name,
                                              .unit = EnergyUnit::Energy,
                                              .group = {},
                                              .groupLabel = {},
                                              .shortLabel = {},
                                              .everyOutput = everyOutput});
  };
  add("plastic_moment", false);
  const auto moment = add("seismic_moment", true);
  const auto work = add("total_frictional_work", true);
  add("elastic_strain_energy", false);

  CHECK(storage.computed(true) == std::vector<std::size_t>{0, 1, 2, 3});
  CHECK(storage.computed(false) == std::vector<std::size_t>{moment, work});
}

TEST_CASE_TEMPLATE_DEFINE("Energy descriptors of the configured material are well formed",
                          Cfg,
                          EnergyDescriptorsWellFormed) {
  using Compute = seissol::model::EnergyCompute<seissol::model::MaterialOf<Cfg>>;

  SUBCASE("EnergyCount matches the descriptor list") {
    CHECK(Compute::EnergyCount == Compute::Energies.size());
    CHECK(Compute::EnergyCount > 0);
  }

  SUBCASE("every descriptor is named and unique") {
    for (std::size_t i = 0; i < Compute::Energies.size(); ++i) {
      CHECK_FALSE(Compute::Energies[i].name.empty());
      for (std::size_t j = i + 1; j < Compute::Energies.size(); ++j) {
        CHECK(Compute::Energies[i].name != Compute::Energies[j].name);
      }
    }
  }

  SUBCASE("every group carries exactly one heading") {
    for (const auto& descriptor : Compute::Energies) {
      if (descriptor.group.empty()) {
        CHECK(descriptor.groupLabel.empty());
        CHECK(descriptor.shortLabel.empty());
        continue;
      }
      std::size_t headings = 0;
      for (const auto& other : Compute::Energies) {
        if (other.group == descriptor.group && !other.groupLabel.empty()) {
          ++headings;
        }
      }
      CHECK(headings == 1);
    }
  }

  SUBCASE("members of a group share a unit") {
    // a group is printed as one total plus per-member shares, so summing its
    // members has to make physical sense
    for (const auto& descriptor : Compute::Energies) {
      if (descriptor.group.empty()) {
        continue;
      }
      for (const auto& other : Compute::Energies) {
        if (other.group == descriptor.group) {
          CHECK(other.unit == descriptor.unit);
        }
      }
    }
  }

  SUBCASE("registering the material's energies yields distinct handles") {
    EnergiesStorage storage;
    storage.setSimcount(1);
    for (const auto& descriptor : Compute::Energies) {
      storage.addEnergy(descriptor);
    }
    CHECK(storage.descriptors().size() == Compute::EnergyCount);
    for (const auto& descriptor : Compute::Energies) {
      CHECK(storage.has(descriptor.name));
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(EnergyDescriptorsWellFormed, MaterialConfigs);

TEST_CASE_TEMPLATE_DEFINE("The stored potential energy is fully accounted for",
                          Cfg,
                          StoredPotentialEnergyAccountedFor) {
  using Compute = seissol::model::EnergyCompute<seissol::model::MaterialOf<Cfg>>;

  const auto groupOf = [](std::string_view name) -> std::string_view {
    for (const auto& descriptor : Compute::Energies) {
      if (descriptor.name == name) {
        return descriptor.group;
      }
    }
    return {};
  };
  const auto declares = [](std::string_view name) {
    return std::any_of(Compute::Energies.begin(),
                       Compute::Energies.end(),
                       [name](const auto& descriptor) { return descriptor.name == name; });
  };

  // Everything that is part of the stored potential must sit in the same group
  // as the kinetic energy it is reported against. For a viscoelastic material
  // that includes the Maxwell branch springs: leaving them out would make the
  // printed potential share understate the actual potential.
  if (declares("elastic_kinetic_energy") && declares("anelastic_strain_energy")) {
    CHECK(groupOf("anelastic_strain_energy") == groupOf("elastic_kinetic_energy"));
    CHECK(groupOf("elastic_strain_energy") == groupOf("elastic_kinetic_energy"));
  }
  // The same holds for a fluid, whose branch springs hold potential energy of the sound field.
  if (declares("acoustic_kinetic_energy") && declares("anelastic_potential_energy")) {
    CHECK(groupOf("anelastic_potential_energy") == groupOf("acoustic_kinetic_energy"));
    CHECK(groupOf("acoustic_potential_energy") == groupOf("acoustic_kinetic_energy"));
  }

  // A dissipation rate is a flux, not a stored energy, and must never be summed
  // into an energy group.
  for (const auto& descriptor : Compute::Energies) {
    if (descriptor.unit == seissol::model::EnergyUnit::Power) {
      for (const auto& other : Compute::Energies) {
        if (other.group == descriptor.group) {
          CHECK(other.unit == seissol::model::EnergyUnit::Power);
        }
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(StoredPotentialEnergyAccountedFor, MaterialConfigs);

} // namespace seissol::unit_test
