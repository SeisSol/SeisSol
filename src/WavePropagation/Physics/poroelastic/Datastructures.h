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

#include <array>
#include <cassert>
#include <cstddef>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::model {

/**
 * A porous elastic solid whose pores are filled with a fluid, by Biot's theory. The density `rho`
 * and `bulkSolid` [Pa] are those of the grains, `lambda` and `mu` those of the drained matrix; the
 * permeability is in m^2, the viscosity in Pa s. The velocities of the fluid (v1_f, v2_f, v3_f) are
 * filtration velocities, i.e. relative to the solid.
 */
struct PoroElasticMaterial : public ElasticMaterial {
  static constexpr std::size_t NumQuantities = 13;
  static constexpr std::size_t NumElasticQuantities = 13;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Poroelastic;
  // the pressure of the fluid and its velocities take part in the Riemann problem at a free surface
  static constexpr std::array<int, 4> FreeSurfaceTractions{0, 3, 5, 9};
  static constexpr std::array<int, 6> FreeSurfaceVelocities{6, 7, 8, 10, 11, 12};
  static inline const std::string Text = "poroelastic";
  /// The material the Riemann problem at a face of a cell is posed in; the fluid takes part in
  /// it, unlike in the elastic material this one derives from.
  using RiemannMaterial = PoroElasticMaterial;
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

  static constexpr auto PrimaryGroups =
      detail::concat(ElasticQuantities, PoroelasticExtraQuantities);
  /// The groups of the face rotation as the solver `SolverT` lays out the quantities; every
  /// solver lays them out alike.
  template <typename SolverT>
  static constexpr auto RotationGroups = PrimaryGroups;
  template <typename SolverT>
  static constexpr auto InverseRotationGroups = PrimaryGroups;
  /// What crosses a face is the state here, so its rotation is the
  /// state's.
  static constexpr auto TransportGroups = PrimaryGroups;

  /// The fluid velocities relax against the solid ones through Biot drag.
  static constexpr std::array StiffSourceRows{StiffSourceRow{.quantity = 10, .target = 6},
                                              StiffSourceRow{.quantity = 11, .target = 7},
                                              StiffSourceRow{.quantity = 12, .target = 8}};

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = ElasticMaterial::Parameters + 7;

  static constexpr bool SupportsDR = true;
  static constexpr bool SupportsPlasticity = true;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  template <typename Cfg>
  using EnergyData = std::monostate;

  double bulkSolid{};
  double porosity{};
  double permeability{};
  double tortuosity{};
  double bulkFluid{};
  double rhoFluid{};
  double viscosity{};
  /// The hydraulic conductance [m / (Pa s)] of the boundary of the region of the mesh that the
  /// cell is in, towards other regions: the normal filtration velocity through a face of the
  /// boundary is the conductance times the jump of the pore pressure across it. Zero seals the
  /// boundary; unbounded, the pore pressure is continuous across it (see sideConductance).
  double interfaceConductance{std::numeric_limits<double>::infinity()};

  static const std::unordered_map<std::string, double PoroElasticMaterial::*> ParameterMap;
  /// The parameters that a material file may leave out, at their defaults then.
  static const std::unordered_map<std::string, double PoroElasticMaterial::*> OptionalParameterMap;

  PoroElasticMaterial() = default;

  /// The values are, in this order: bulkSolid, rho, lambda, mu, porosity, permeability, tortuosity,
  /// bulkFluid, rhoFluid and viscosity.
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

inline const std::unordered_map<std::string, double PoroElasticMaterial::*>
    PoroElasticMaterial::OptionalParameterMap{
        {"interface_conductance", &PoroElasticMaterial::interfaceConductance},
    };

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Poroelastic, Mechanisms> {
  using Type = PoroElasticMaterial;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_POROELASTIC_DATASTRUCTURES_H_
