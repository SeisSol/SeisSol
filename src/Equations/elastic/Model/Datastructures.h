// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_EQUATIONS_ELASTIC_MODEL_DATASTRUCTURES_H_
#define SEISSOL_SRC_EQUATIONS_ELASTIC_MODEL_DATASTRUCTURES_H_

#include "Equations/acoustic/Model/Datastructures.h"
#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "Model/CommonDatastructures.h"
#include "Model/Quantities.h"
#include "Model/ScriptParameters.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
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

  /// The parameters a material file gives, in the order scripts read them
  /// (model::scriptParameterNames).
  static const std::array<std::pair<std::string, double ElasticMaterial::*>, 3> ParameterList;

  [[nodiscard]] double getLambdaBar() const override { return lambda; }

  [[nodiscard]] double getMuBar() const override { return mu; }

  ElasticMaterial() = default;
  explicit ElasticMaterial(const std::vector<double>& materialValues)
      : Material(materialValues), lambda(materialValues.at(2)), mu(materialValues.at(1)) {}

  explicit ElasticMaterial(const AcousticMaterial& acoustic)
      : Material(acoustic.rho), lambda(acoustic.lambda) {}

  ~ElasticMaterial() override = default;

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

  [[nodiscard]] std::string_view violatedCondition() const override {
    if (!std::isfinite(rho) || rho <= 0) {
      return "0 < rho < inf";
    }
    // zero in a fluid
    if (!std::isfinite(mu) || mu < 0) {
      return "0 <= mu < inf";
    }
    if (!std::isfinite(lambda) || lambda + 2 * mu <= 0) {
      return "0 < lambda + 2 mu < inf";
    }
    return {};
  }

  void setLameParameters(double mu, double lambda) override {
    this->mu = mu;
    this->lambda = lambda;
  }

  void scriptParameters(double* values) const override;
};

inline const std::array<std::pair<std::string, double ElasticMaterial::*>, 3>
    ElasticMaterial::ParameterList{{{"rho", &ElasticMaterial::rho},
                                    {"mu", &ElasticMaterial::mu},
                                    {"lambda", &ElasticMaterial::lambda}}};

inline void ElasticMaterial::scriptParameters(double* values) const {
  fillScriptParameters(*this, values);
}

} // namespace seissol::model

#endif // SEISSOL_SRC_EQUATIONS_ELASTIC_MODEL_DATASTRUCTURES_H_
