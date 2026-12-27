// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_DATASTRUCTURES_H_

#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <unordered_map>
#include <variant>
#include <vector>

namespace seissol::model {

struct ElasticMaterial : Material {
  static constexpr std::size_t NumQuantities = 9;
  static constexpr std::size_t NumElasticQuantities = 9;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Elastic;
  static inline const std::string Text = "elastic";
  /// The material the Riemann problem at a face of a cell is posed in. Cells of different
  /// configurations can neighbor each other if their materials pose it in the same one.
  using RiemannMaterial = ElasticMaterial;
  static inline const std::array<std::string, NumQuantities> Quantities{
      "s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz", "v1", "v2", "v3"};

  static constexpr auto PrimaryGroups = ElasticQuantities;
  /// The groups of the face rotation as the solver `SolverT` lays out the quantities; every
  /// solver lays them out alike.
  template <typename SolverT>
  static constexpr auto RotationGroups = PrimaryGroups;
  template <typename SolverT>
  static constexpr auto InverseRotationGroups = PrimaryGroups;

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = 2 + Material::Parameters;

  static constexpr bool SupportsDR = true;
  static constexpr bool SupportsPlasticity = true;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  template <typename Cfg>
  using EnergyData = std::monostate;

  double lambda{};
  double mu{};

  static const std::unordered_map<std::string, double ElasticMaterial::*> ParameterMap;

  [[nodiscard]] double getLambdaBar() const override { return lambda; }

  [[nodiscard]] double getMuBar() const override { return mu; }

  ElasticMaterial() = default;
  explicit ElasticMaterial(const std::vector<double>& materialValues)
      : Material(materialValues), lambda(materialValues.at(2)), mu(materialValues.at(1)) {}

  explicit ElasticMaterial(const AcousticMaterial& acoustic)
      : Material(acoustic.rho), lambda(acoustic.lambda) {}

  ~ElasticMaterial() override = default;

  /// The material of a cell from the samples of its material at the quadrature points of the
  /// cell: `sample(i)` at the point i, of the weight `weights[i]` (on the reference tetrahedron,
  /// whose volume is 1/6). The mean density, the harmonic mean
  /// of the shear modulus, and lambda from it and the mean ratio of Poisson's ratio and Young's
  /// modulus; a cell of which a part is a fluid (mu = 0) is a fluid as a whole, with the harmonic
  /// mean of the bulk modulus (the harmonic mean of numbers of which one is zero is zero).
  static ElasticMaterial
      averaged(const std::vector<double>& weights,
               const std::function<const ElasticMaterial&(std::size_t)>& sample) {
    double muMeanInv = 0.0;
    double rhoMean = 0.0;
    double vERatioMean = 0.0;
    double kMeanInv = 0.0;

    // whether a part of the cell is a fluid, first
    bool isAcoustic = false;
    for (std::size_t point = 0; point < weights.size(); ++point) {
      isAcoustic |= sample(point).mu == 0.0;
    }

    for (std::size_t point = 0; point < weights.size(); ++point) {
      // divided by the volume of the reference tetrahedron
      const double weight = 6.0 * weights[point];
      const auto& material = sample(point);
      if (!isAcoustic) {
        muMeanInv += 1.0 / material.mu * weight;
      }
      rhoMean += material.rho * weight;
      vERatioMean += material.lambda /
                     (2.0 * material.mu * (3.0 * material.lambda + 2.0 * material.mu)) * weight;
      kMeanInv += 1.0 / (material.lambda + (2.0 / 3.0) * material.mu) * weight;
    }

    ElasticMaterial result{};
    result.rho = rhoMean;
    if (isAcoustic) {
      result.lambda = 1.0 / kMeanInv;
      result.mu = 0.0;
    } else {
      const auto muMean = 1.0 / muMeanInv;
      result.lambda =
          (4.0 * std::pow(muMean, 2) * vERatioMean) / (1.0 - 6.0 * muMean * vERatioMean);
      result.mu = muMean;
    }
    return result;
  }

  void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const override {

    auto stiffnessTensorView =
        seissol::general::init::stiffnessTensor::view::create(fullTensor.data());
    stiffnessTensorView.setZero();
    stiffnessTensorView(0, 0, 0, 0) = lambda + 2 * mu;
    stiffnessTensorView(0, 0, 1, 1) = lambda;
    stiffnessTensorView(0, 0, 2, 2) = lambda;
    stiffnessTensorView(0, 1, 0, 1) = mu;
    stiffnessTensorView(0, 1, 1, 0) = mu;
    stiffnessTensorView(0, 2, 0, 2) = mu;
    stiffnessTensorView(0, 2, 2, 0) = mu;
    stiffnessTensorView(1, 0, 0, 1) = mu;
    stiffnessTensorView(1, 0, 1, 0) = mu;
    stiffnessTensorView(1, 1, 0, 0) = lambda;
    stiffnessTensorView(1, 1, 1, 1) = lambda + 2 * mu;
    stiffnessTensorView(1, 1, 2, 2) = lambda;
    stiffnessTensorView(1, 2, 1, 2) = mu;
    stiffnessTensorView(1, 2, 2, 1) = mu;
    stiffnessTensorView(2, 0, 0, 2) = mu;
    stiffnessTensorView(2, 0, 2, 0) = mu;
    stiffnessTensorView(2, 1, 2, 1) = mu;
    stiffnessTensorView(2, 2, 0, 0) = lambda;
    stiffnessTensorView(2, 2, 1, 1) = lambda;
    stiffnessTensorView(2, 2, 2, 2) = lambda + 2 * mu;
  }

  [[nodiscard]] double getMaxWaveSpeed() const override { return getPWaveSpeed(); }

  [[nodiscard]] double getPWaveSpeed() const override { return std::sqrt((lambda + 2 * mu) / rho); }

  [[nodiscard]] double getSWaveSpeed() const override { return std::sqrt(mu / rho); }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  void setLameParameters(double mu, double lambda) override {
    this->mu = mu;
    this->lambda = lambda;
  }

  /// Makes all waves slower by the factor `factor`. A solid keeps its impedances, so that its faces
  /// reflect and transmit waves as before; a fluid keeps its density, on which the gravity at its
  /// surface depends.
  void slowDown(double factor) {
    if (mu > 0.0) {
      rho *= factor;
      lambda /= factor;
      mu /= factor;
    } else {
      lambda /= factor * factor;
    }
  }
};

inline const std::unordered_map<std::string, double ElasticMaterial::*>
    ElasticMaterial::ParameterMap{{"rho", &ElasticMaterial::rho},
                                  {"lambda", &ElasticMaterial::lambda},
                                  {"mu", &ElasticMaterial::mu}};

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Elastic, Mechanisms> {
  using Type = ElasticMaterial;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_DATASTRUCTURES_H_
