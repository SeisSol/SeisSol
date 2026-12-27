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

#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Quantities.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <unordered_map>
#include <variant>
#include <vector>

namespace seissol::model {

/// An ideal fluid, given by its density and its bulk modulus `lambda` [Pa]. Its quantities are the
/// velocity and a pressure with the sign of a normal stress, i.e. the negative of the usual one.
struct AcousticMaterial : public Material {
  static constexpr std::size_t NumQuantities = 4;
  static constexpr std::size_t NumElasticQuantities = 4;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Acoustic;
  static inline const std::string Text = "acoustic";
  /// The material the Riemann problem at a face of a cell is posed in. Cells of different
  /// configurations can neighbor each other if their materials pose it in the same one.
  using RiemannMaterial = AcousticMaterial;
  // The stress-velocity formulation of the elastic model is reused.
  // By definition, the normal stress and pressure are negatives of each other.
  static inline const std::array<std::string, NumQuantities> Quantities = {
      "pprime", "v1", "v2", "v3"};

  static constexpr auto PrimaryGroups = AcousticQuantities;
  /// The groups of the face rotation as the solver `SolverT` lays out the quantities; every
  /// solver lays them out alike.
  template <typename SolverT>
  static constexpr auto RotationGroups = PrimaryGroups;
  template <typename SolverT>
  static constexpr auto InverseRotationGroups = PrimaryGroups;
  /// What crosses a face is the state here, so its rotation is the
  /// state's.
  static constexpr auto TransportGroups = PrimaryGroups;

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = 1 + Material::Parameters;

  static constexpr bool SupportsDR = false;
  static constexpr bool SupportsPlasticity = false;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  template <typename Cfg>
  using EnergyData = std::monostate;

  double lambda{};

  static const std::unordered_map<std::string, double AcousticMaterial::*> ParameterMap;

  [[nodiscard]] double getLambdaBar() const override { return lambda; }

  [[nodiscard]] double getMuBar() const override { return 0.0; }

  AcousticMaterial() = default;
  explicit AcousticMaterial(const std::vector<double>& materialValues)
      : Material(materialValues), lambda(materialValues.at(1)) {}

  ~AcousticMaterial() override = default;

  /// The material of a cell from the samples of its material at the quadrature points of the
  /// cell: `sample(i)` at the point i, of the weight `weights[i]` (on the reference tetrahedron,
  /// whose volume is 1/6). The mean density, and the harmonic
  /// mean of the bulk modulus.
  static AcousticMaterial
      averaged(const std::vector<double>& weights,
               const std::function<const AcousticMaterial&(std::size_t)>& sample) {
    double rhoMean = 0.0;
    double kMeanInv = 0.0;
    for (std::size_t point = 0; point < weights.size(); ++point) {
      // divided by the volume of the reference tetrahedron
      const double weight = 6.0 * weights[point];
      const auto& material = sample(point);
      rhoMean += material.rho * weight;
      kMeanInv += 1.0 / material.lambda * weight;
    }

    AcousticMaterial result{};
    result.rho = rhoMean;
    result.lambda = 1.0 / kMeanInv;
    return result;
  }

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

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Acoustic, Mechanisms> {
  using Type = AcousticMaterial;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_DATASTRUCTURES_H_
