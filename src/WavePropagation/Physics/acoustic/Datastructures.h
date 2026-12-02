// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf
// SPDX-FileContributor: Jinwen Pan

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_DATASTRUCTURES_H_

#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <variant>
#include <vector>

namespace seissol::model {

struct AcousticMaterial : public Material {
  static constexpr std::size_t NumQuantities = 4;
  static constexpr std::size_t NumElasticQuantities = 4;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Acoustic;
  static inline const std::string Text = "acoustic";
  // The stress-velocity formulation of the elastic model is reused.
  // By definition, the normal stress and pressure are negatives of each other.
  static inline const std::array<std::string, NumQuantities> Quantities = {
      "pprime", "v1", "v2", "v3"};
  /// The scheme this build advances cells with. The material does not pick
  /// it; which combinations are allowed is checked when the build is
  /// configured. It cannot live on the base material, because Config.h
  /// includes CommonDatastructures.h.
  using Solver = kernels::SolverSelector<Config::Solver>::Type;

  static constexpr auto PrimaryGroups = AcousticQuantities;
  static constexpr auto RotationGroups = PrimaryGroups;
  static constexpr auto InverseRotationGroups = PrimaryGroups;
  /// What crosses a face is the state here, so its rotation is the
  /// state's.
  static constexpr auto TransportGroups = InverseRotationGroups;

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = 1 + Material::Parameters;

  static constexpr bool SupportsDR = false;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  using EnergyData = std::monostate;

  double lambda{};

  static const std::unordered_map<std::string, double AcousticMaterial::*> ParameterMap;

  [[nodiscard]] double getLambdaBar() const override { return lambda; }

  [[nodiscard]] double getMuBar() const override { return 0.0; }

  AcousticMaterial() = default;
  explicit AcousticMaterial(const std::vector<double>& materialValues)
      : Material(materialValues), lambda(materialValues.at(1)) {}

  ~AcousticMaterial() override = default;

  void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const override {
    // We reuse the stiffness tensor of the elastic model.
    // This function is used only for NRF sources for isotropic materials.
    // It is not used for acoustic materials as they do not support NRF sources.

    auto stiffnessTensorView =
        seissol::general::init::stiffnessTensor::view::create(fullTensor.data());
    stiffnessTensorView.setZero();
    stiffnessTensorView(0, 0, 0, 0) = lambda;
    stiffnessTensorView(0, 0, 1, 1) = lambda;
    stiffnessTensorView(0, 0, 2, 2) = lambda;
    stiffnessTensorView(1, 1, 0, 0) = lambda;
    stiffnessTensorView(1, 1, 1, 1) = lambda;
    stiffnessTensorView(1, 1, 2, 2) = lambda;
    stiffnessTensorView(2, 2, 0, 0) = lambda;
    stiffnessTensorView(2, 2, 1, 1) = lambda;
    stiffnessTensorView(2, 2, 2, 2) = lambda;
  }

  [[nodiscard]] double getMaxWaveSpeed() const override { return getPWaveSpeed(); }

  [[nodiscard]] double getPWaveSpeed() const override { return std::sqrt(lambda / rho); }

  [[nodiscard]] double getSWaveSpeed() const override { return 0.0; }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  void setLameParameters(double /*mu*/, double lambda) override { this->lambda = lambda; }
};

inline const std::unordered_map<std::string, double AcousticMaterial::*>
    AcousticMaterial::ParameterMap{
        {"rho", &AcousticMaterial::rho},
        {"lambda", &AcousticMaterial::lambda},
    };

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_DATASTRUCTURES_H_
