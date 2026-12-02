// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_POROELASTIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_POROELASTIC_DATASTRUCTURES_H_

#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <string>
#include <vector>

namespace seissol::model {

struct PoroElasticMaterial : public ElasticMaterial {
  static constexpr std::size_t NumQuantities = 13;
  static constexpr std::size_t NumElasticQuantities = 13;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Poroelastic;
  static inline const std::string Text = "poroelastic";
  static inline const std::array<std::string, NumQuantities> Quantities{"s_xx",
                                                                        "s_yy",
                                                                        "s_zz",
                                                                        "s_xy",
                                                                        "s_yz",
                                                                        "s_xz",
                                                                        "v1",
                                                                        "v2",
                                                                        "v3",
                                                                        "p",
                                                                        "v1_f",
                                                                        "v2_f",
                                                                        "v3_f"};
  /// The scheme this build advances cells with. The material does not pick
  /// it; which combinations are allowed is checked when the build is
  /// configured. It cannot live on the base material, because Config.h
  /// includes CommonDatastructures.h.
  using Solver = kernels::SolverSelector<Config::Solver>::Type;

  static constexpr auto PrimaryGroups =
      detail::concat(ElasticQuantities, PoroelasticExtraQuantities);
  static constexpr auto RotationGroups = PrimaryGroups;
  static constexpr auto InverseRotationGroups = PrimaryGroups;
  /// What crosses a face is the state here, so its rotation is the
  /// state's.
  static constexpr auto TransportGroups = InverseRotationGroups;

  /// The fluid velocities relax against the solid ones through Biot drag.
  static constexpr std::array StiffSourceRows{
      StiffSourceRow{10, 6}, StiffSourceRow{11, 7}, StiffSourceRow{12, 8}};

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = ElasticMaterial::Parameters + 7;

  static constexpr bool SupportsDR = true;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  using EnergyData = std::monostate;

  double bulkSolid{};
  double porosity{};
  double permeability{};
  double tortuosity{};
  double bulkFluid{};
  double rhoFluid{};
  double viscosity{};

  static const std::unordered_map<std::string, double PoroElasticMaterial::*> ParameterMap;

  PoroElasticMaterial() = default;

  explicit PoroElasticMaterial(const std::vector<double>& materialValues)
      : bulkSolid(materialValues.at(0)), porosity(materialValues.at(4)),
        permeability(materialValues.at(5)), tortuosity(materialValues.at(6)),
        bulkFluid(materialValues.at(7)), rhoFluid(materialValues.at(8)),
        viscosity(materialValues.at(9)) {
    // those are shifted right now by 1 compared to everywhere else;
    // hence we cannot use the base class initializer here
    rho = materialValues.at(1);
    lambda = materialValues.at(2);
    mu = materialValues.at(3);
  }
  ~PoroElasticMaterial() override = default;

  void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const override {
    const std::vector<double> elasticMaterialVals{this->rho, this->mu, this->lambda};
    const ElasticMaterial em(elasticMaterialVals);
    em.getFullStiffnessTensor(fullTensor);
  }

  [[nodiscard]] double getMaxWaveSpeed() const override { return getPWaveSpeed(); }

  // only declare it here and define in a separate datastructures.cpp
  // to circumvent problems with circular includes
  [[nodiscard]] double getPWaveSpeed() const override;

  [[nodiscard]] double getSWaveSpeed() const override { return std::sqrt(mu / rho); }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }
};

inline const std::unordered_map<std::string, double PoroElasticMaterial::*>
    PoroElasticMaterial::ParameterMap{
        {"rho", &PoroElasticMaterial::rho},
        {"lambda", &PoroElasticMaterial::lambda},
        {"mu", &PoroElasticMaterial::mu},
        {"bulk_solid", &PoroElasticMaterial::bulkSolid},
        {"porosity", &PoroElasticMaterial::porosity},
        {"permeability", &PoroElasticMaterial::permeability},
        {"tortuosity", &PoroElasticMaterial::tortuosity},
        {"bulk_fluid", &PoroElasticMaterial::bulkFluid},
        {"rho_fluid", &PoroElasticMaterial::rhoFluid},
        {"viscosity", &PoroElasticMaterial::viscosity},
    };

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_POROELASTIC_DATASTRUCTURES_H_
