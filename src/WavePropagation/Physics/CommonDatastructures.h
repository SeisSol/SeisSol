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

// the local solvers. CK is the default for elastic, acoustic etc.
// viscoelastic uses CauchyKovalevskiAnelastic (maybe all other materials may be extended to use
// that one as well) poroelastic uses SpaceTimePredictorPoroelastic (someone may generalize that
// one, but so long I(David) had decided to put poroelastic in its name) the solver Unknown is a
// dummy to let all other implementations fail
enum class LocalSolver {
  Unknown,
  CauchyKovalevski,
  CauchyKovalevskiAnelastic,
  SpaceTimePredictorPoroelastic
};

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
/// (WavePropagation/Physics/<material>/Datastructures.h).
template <MaterialType Type, std::size_t Mechanisms>
struct MaterialTypeSelector;

struct Material {
  static constexpr std::size_t NumQuantities = 0;      // ?
  static constexpr std::size_t NumberPerMechanism = 0; // ?
  /// Materials whose source term is not stiff declare none.
  static constexpr std::array<StiffSourceRow, 0> StiffSourceRows{};

  static constexpr std::size_t VelocityOffset = 0;
  static constexpr std::size_t TractionComponents = 0;
  /// the quantities of the tractions and the velocities of the Riemann problem at a free surface
  /// of a solid (see getTransposedFreeSurfaceGodunovState()), one wave per traction
  static constexpr std::array<int, 3> FreeSurfaceTractions{0, 3, 5};
  static constexpr std::array<int, 3> FreeSurfaceVelocities{6, 7, 8};
  static constexpr std::size_t Mechanisms = 0;                // ?
  static constexpr MaterialType Type = MaterialType::Solid;   // ?
  static constexpr LocalSolver Solver = LocalSolver::Unknown; // ?
  static const inline std::string Text = "material";
  static const inline std::array<std::string, NumQuantities> Quantities = {};
  static constexpr std::size_t Parameters = 1; // rho

  virtual ~Material() = default;

  double rho{};
  Material() = default;
  explicit Material(double rho) : rho(rho) {}
  explicit Material(const std::vector<double>& data) : rho(data.at(0)) {}

  virtual void initialize(const initializer::parameters::WavePropagationParameters& parameters) {}

  [[nodiscard]] virtual double getMaxWaveSpeed() const = 0;
  [[nodiscard]] virtual double getPWaveSpeed() const = 0;
  [[nodiscard]] virtual double getSWaveSpeed() const = 0;
  [[nodiscard]] virtual double getMuBar() const = 0;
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
