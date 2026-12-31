// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMONDATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMONDATASTRUCTURES_H_

#include "Core/Common/MaterialType.h" // IWYU pragma: export
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::model {

/**
 * A source row stiff enough that a space-time predictor has to factorise it
 * separately: it carries a damping term on the diagonal and feeds one other
 * quantity through an off-diagonal entry.
 */
struct StiffSourceRow {
  std::size_t quantity;
  std::size_t target;
};

/// The material of the kind `Type` with `Mechanisms` relaxation mechanisms (where it has any); each
/// material declares itself as its kind next to its datastructure
/// (WavePropagation/Physics/\<material\>/Datastructures.h).
template <MaterialType Type, std::size_t Mechanisms>
struct MaterialTypeSelector;

/**
 * A material, for code that does not know the configuration that it computes in: the base of those
 * of all configurations (see MaterialOf), with the density `rho` [kg/m^3]. The constants here are
 * placeholders and defaults, which each material replaces by its own (see the concept MaterialC).
 */
struct Material {
  static constexpr std::size_t NumQuantities = 0;      // ?
  static constexpr std::size_t NumberPerMechanism = 0; // ?
  /// Materials whose source term is not stiff declare none.
  static constexpr std::array<StiffSourceRow, 0> StiffSourceRows{};

  static constexpr std::size_t VelocityOffset = 0;
  static constexpr std::size_t TractionComponents = 0;
  /// the quantities of the tractions and the velocities of the Riemann problem at a free surface
  /// of a solid (see boundaryQuantities()), one wave per traction: the pair across the face, the
  /// two along it, and any others across it; velocities without a traction come last
  static constexpr std::array<int, 3> FreeSurfaceTractions{0, 3, 5};
  static constexpr std::array<int, 3> FreeSurfaceVelocities{6, 7, 8};
  static constexpr std::size_t Mechanisms = 0;              // ?
  static constexpr MaterialType Type = MaterialType::Solid; // ?
  static const inline std::string Text = "material";
  static const inline std::array<std::string, NumQuantities> Quantities = {};
  static constexpr std::size_t Parameters = 1; // rho

  virtual ~Material() = default;

  double rho{};
  Material() = default;
  explicit Material(double rho) : rho(rho) {}
  explicit Material(const std::vector<double>& data) : rho(data.at(0)) {}

  /// Derives what the solvers need from the parameters of the material file, e.g. the relaxation
  /// mechanisms from the quality factors; to be called once, after these have been set.
  virtual void initialize(const initializer::parameters::WavePropagationParameters& parameters) {}

  [[nodiscard]] virtual double getMaxWaveSpeed() const = 0;
  [[nodiscard]] virtual double getPWaveSpeed() const = 0;
  [[nodiscard]] virtual double getSWaveSpeed() const = 0;
  /// The shear modulus [Pa], of an anisotropic material the mean one; zero in a fluid.
  [[nodiscard]] virtual double getMuBar() const = 0;
  /// The first Lame parameter [Pa], of an anisotropic material the mean one; in a fluid the bulk
  /// modulus.
  [[nodiscard]] virtual double getLambdaBar() const = 0;
  [[nodiscard]] virtual double getDensity() const { return rho; }
  [[nodiscard]] virtual double maximumTimestep() const {
    return std::numeric_limits<double>::infinity();
  }
  virtual void getFullStiffnessTensor(std::array<double, 81>& fullTensor) const = 0;
  [[nodiscard]] virtual MaterialType getMaterialType() const = 0;

  virtual void setLameParameters(double mu, double lambda) {}
  virtual void setDensity(double rho) { this->rho = rho; }
};

/// The parameters of the off-fault plasticity at a point, as easi gives them: the bulk friction
/// coefficient, the plastic cohesion [Pa] and the initial stress [Pa].
struct Plasticity {
  static const inline std::string Text = "plasticity";
  double bulkFriction;
  double plastCo;
  double sXX;
  double sYY;
  double sZZ;
  double sXY;
  double sYZ;
  double sXZ;

  static const std::unordered_map<std::string, double Plasticity::*> ParameterMap;
};

inline const std::unordered_map<std::string, double Plasticity::*> Plasticity::ParameterMap{
    {"bulkFriction", &Plasticity::bulkFriction},
    {"plastCo", &Plasticity::plastCo},
    {"s_xx", &Plasticity::sXX},
    {"s_yy", &Plasticity::sYY},
    {"s_zz", &Plasticity::sZZ},
    {"s_xy", &Plasticity::sXY},
    {"s_yz", &Plasticity::sYZ},
    {"s_xz", &Plasticity::sXZ},
};

/// The parameters of the off-fault plasticity where easi need not give the initial stress, since
/// the run has it from elsewhere.
struct PlasticityStrength : public Plasticity {
  static const std::unordered_map<std::string, double PlasticityStrength::*> ParameterMap;
};

inline const std::unordered_map<std::string, double PlasticityStrength::*>
    PlasticityStrength::ParameterMap{{"bulkFriction", &PlasticityStrength::bulkFriction},
                                     {"plastCo", &PlasticityStrength::plastCo}};

/// The density [kg/m^3] and the wave speeds [m/s] of the material on one side of a fault face.
struct IsotropicWaveSpeeds {
  double density;
  double pWaveVelocity;
  double sWaveVelocity;
};
} // namespace seissol::model

namespace seissol {

/// the materials of a cell and of its neighbors across its faces
struct CellMaterialData {
  seissol::model::Material* local{};
  seissol::model::Material* neighbor[4]{};
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMONDATASTRUCTURES_H_
