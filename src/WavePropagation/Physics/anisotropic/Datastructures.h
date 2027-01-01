// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_DATASTRUCTURES_H_

#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::model {
template <typename Cfg>
struct AnisotropicEnergyData;

/// An elastic solid whose stiffness depends on the direction, given by its density and the 21
/// independent entries of its stiffness tensor [Pa] in Voigt notation: the indices 1 to 6 are xx,
/// yy, zz, yz, xz, xy, while the quantities have the shear stresses in the order xy, yz, xz.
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
  /// What crosses a face is the state here, so its rotation is the
  /// state's.
  static constexpr auto TransportGroups = PrimaryGroups;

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

  static const std::unordered_map<std::string, double AnisotropicMaterial::*> ParameterMap;

  [[nodiscard]] double getLambdaBar() const override;

  [[nodiscard]] double getMuBar() const override;

  AnisotropicMaterial();

  explicit AnisotropicMaterial(const ElasticMaterial& m);

  explicit AnisotropicMaterial(const std::vector<double>& materialValues);

  ~AnisotropicMaterial() override;

  void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const override;

  /// The compliance, the inverse of the stiffness: S[i][j] gives the strain i of the stress j, both
  /// in the order of the quantities, where a shear strain counts both entries of the tensor. Not
  /// there for a stiffness that is not positive definite, e.g. that of a fluid.
  [[nodiscard]] std::optional<std::array<std::array<double, 6>, 6>> getCompliance() const;

  /// The largest wave speed in 200 sampled directions; the one in all directions can be slightly
  /// larger.
  [[nodiscard]] double getMaxWaveSpeed() const override;

  // calculate P-wave speed based on averaged material parameters
  [[nodiscard]] double getPWaveSpeed() const override;

  // calculate S-wave speed based on averaged material parameters
  [[nodiscard]] double getSWaveSpeed() const override;

  [[nodiscard]] MaterialType getMaterialType() const override;

  void setLameParameters(double mu, double lambda) override;
};

inline const std::unordered_map<std::string, double AnisotropicMaterial::*>
    AnisotropicMaterial::ParameterMap{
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
    };

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Anisotropic, Mechanisms> {
  using Type = AnisotropicMaterial;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_DATASTRUCTURES_H_
