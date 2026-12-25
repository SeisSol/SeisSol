// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_EQUATIONS_ANISOTROPIC_MODEL_DATASTRUCTURES_H_
#define SEISSOL_SRC_EQUATIONS_ANISOTROPIC_MODEL_DATASTRUCTURES_H_

#include "Equations/elastic/Model/Datastructures.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "Model/CommonDatastructures.h"
#include "Model/Quantities.h"
#include "Model/ScriptParameters.h"

#include <array>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>

namespace seissol::model {
template <typename Cfg>
struct AnisotropicEnergyData;

struct AnisotropicMaterial : public Material {
  static constexpr std::size_t NumQuantities = 9;
  static constexpr std::size_t NumElasticQuantities = 9;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Mechanisms = 0;
  static constexpr MaterialType Type = MaterialType::Anisotropic;
  static inline const std::string Text = "anisotropic";
  /// The material the Riemann problem at a face of a cell is posed in. Cells of different
  /// configurations can neighbor each other if their materials pose it in the same one.
  using RiemannMaterial = AnisotropicMaterial;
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

  static constexpr std::size_t Parameters = 21 + Material::Parameters;

  static constexpr bool SupportsDR = true;
  static constexpr bool SupportsPlasticity = true;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  template <typename Cfg>
  using EnergyData = AnisotropicEnergyData<Cfg>;

  double c11{};
  double c12{};
  double c13{};
  double c14{};
  double c15{};
  double c16{};
  double c22{};
  double c23{};
  double c24{};
  double c25{};
  double c26{};
  double c33{};
  double c34{};
  double c35{};
  double c36{};
  double c44{};
  double c45{};
  double c46{};
  double c55{};
  double c56{};
  double c66{};

  /// The parameters a material file gives, in the order scripts read them
  /// (model::scriptParameterNames).
  static const std::array<std::pair<std::string, double AnisotropicMaterial::*>, 22> ParameterList;

  [[nodiscard]] double getLambdaBar() const override;

  [[nodiscard]] double getMuBar() const override;

  AnisotropicMaterial();

  explicit AnisotropicMaterial(const ElasticMaterial& m);

  explicit AnisotropicMaterial(const std::vector<double>& materialValues);

  ~AnisotropicMaterial() override;

  void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const override;

  // calculate maximal wave speed
  [[nodiscard]] double getMaxWaveSpeed() const override;

  // calculate P-wave speed based on averaged material parameters
  [[nodiscard]] double getPWaveSpeed() const override;

  // calculate S-wave speed based on averaged material parameters
  [[nodiscard]] double getSWaveSpeed() const override;

  [[nodiscard]] MaterialType getMaterialType() const override;

  [[nodiscard]] std::string_view violatedCondition() const override;

  void setLameParameters(double mu, double lambda) override;

  void scriptParameters(double* values) const override;
};

inline const std::array<std::pair<std::string, double AnisotropicMaterial::*>, 22>
    AnisotropicMaterial::ParameterList{{
        {"rho", &AnisotropicMaterial::rho}, {"c11", &AnisotropicMaterial::c11},
        {"c12", &AnisotropicMaterial::c12}, {"c13", &AnisotropicMaterial::c13},
        {"c14", &AnisotropicMaterial::c14}, {"c15", &AnisotropicMaterial::c15},
        {"c16", &AnisotropicMaterial::c16}, {"c22", &AnisotropicMaterial::c22},
        {"c23", &AnisotropicMaterial::c23}, {"c24", &AnisotropicMaterial::c24},
        {"c25", &AnisotropicMaterial::c25}, {"c26", &AnisotropicMaterial::c26},
        {"c33", &AnisotropicMaterial::c33}, {"c34", &AnisotropicMaterial::c34},
        {"c35", &AnisotropicMaterial::c35}, {"c36", &AnisotropicMaterial::c36},
        {"c44", &AnisotropicMaterial::c44}, {"c45", &AnisotropicMaterial::c45},
        {"c46", &AnisotropicMaterial::c46}, {"c55", &AnisotropicMaterial::c55},
        {"c56", &AnisotropicMaterial::c56}, {"c66", &AnisotropicMaterial::c66},
    }};

/// mu and lambda of the isotropic material closest to it, as SeisSol averages it.
template <>
struct DerivedScriptParameters<AnisotropicMaterial> {
  static constexpr std::array<std::string_view, 2> Names{"mu", "lambda"};
  static void values(const AnisotropicMaterial& material, double* values) {
    values[0] = material.getMuBar();
    values[1] = material.getLambdaBar();
  }
};

inline void AnisotropicMaterial::scriptParameters(double* values) const {
  fillScriptParameters(*this, values);
}

} // namespace seissol::model

#endif // SEISSOL_SRC_EQUATIONS_ANISOTROPIC_MODEL_DATASTRUCTURES_H_
