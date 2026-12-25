// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_MODEL_COMMONDATASTRUCTURES_H_
#define SEISSOL_SRC_MODEL_COMMONDATASTRUCTURES_H_

#include "Initializer/Parameters/ModelParameters.h"
#include "Model/MaterialType.h" // IWYU pragma: export

#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace seissol::model {

/// Whether `value` is neither infinite nor NaN. By the bits in memory, since icpx compiles as if
/// no value was either of them (-fp-model=fast, its default), std::isfinite included.
[[nodiscard]] inline bool isFinite(const double& value) {
  constexpr std::uint64_t Exponent = 0x7ff0000000000000ULL;
  return (std::bit_cast<std::uint64_t>(value) & Exponent) != Exponent;
}

/// Whether `value` is NaN, by the bits as well.
[[nodiscard]] inline bool isNaN(const double& value) {
  constexpr std::uint64_t Infinity = 0x7ff0000000000000ULL;
  return (std::bit_cast<std::uint64_t>(value) & ~(1ULL << 63U)) > Infinity;
}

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

struct Material {
  static constexpr std::size_t NumQuantities = 0;      // ?
  static constexpr std::size_t NumberPerMechanism = 0; // ?
  /// Materials whose source term is not stiff declare none.
  static constexpr std::array<StiffSourceRow, 0> StiffSourceRows{};

  static constexpr std::size_t VelocityOffset = 0;
  static constexpr std::size_t TractionComponents = 0;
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

  virtual void initialize(const initializer::parameters::ModelParameters& parameters) {}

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

  /// The first condition on the parameters that the material does not meet, in the names of the
  /// material file; empty for a material to compute with. The conditions are those of wave speeds
  /// that are real and finite, and of waves that do not grow, and no stricter: a negative bulk
  /// modulus, say, passes, which the time mirror of the S waves gives.
  [[nodiscard]] virtual std::string_view violatedCondition() const = 0;

  virtual void setLameParameters(double mu, double lambda) {}
  virtual void setDensity(double rho) { this->rho = rho; }

  /// The parameters of the material as scripts read them, in the order of
  /// model::scriptParameterNames of its type: the values the material file gave.
  virtual void scriptParameters(double* values) const = 0;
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

  /// The parameters a plasticity file gives.
  static const std::array<std::pair<std::string, double Plasticity::*>, 8> ParameterList;
};

inline const std::array<std::pair<std::string, double Plasticity::*>, 8> Plasticity::ParameterList{{
    {"bulkFriction", &Plasticity::bulkFriction},
    {"plastCo", &Plasticity::plastCo},
    {"s_xx", &Plasticity::sXX},
    {"s_yy", &Plasticity::sYY},
    {"s_zz", &Plasticity::sZZ},
    {"s_xy", &Plasticity::sXY},
    {"s_yz", &Plasticity::sYZ},
    {"s_xz", &Plasticity::sXZ},
}};

struct IsotropicWaveSpeeds {
  double density;
  double pWaveVelocity;
  double sWaveVelocity;
};
} // namespace seissol::model

#endif // SEISSOL_SRC_MODEL_COMMONDATASTRUCTURES_H_
