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
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::model {

/// One entry of a flux operator, as a scalar of the face times a constant
/// factor. A face that carries these gives
///
///     AplusT(row, column) = sum_a coefficients[a] * factor
///
/// over the entries carrying that row and column.
struct FluxCoefficientEntry {
  std::size_t coefficient;
  std::size_t row;
  std::size_t column;
  double factor;
};

/// Where a flux scalar is read off a computed operator. The scalars are not
/// linear in either material -- the Riemann solver is not -- so they are taken
/// from the operator rather than assembled from material parameters.
struct FluxCoefficientSource {
  std::size_t row;
  std::size_t column;
};

/// Where a scalar coefficient of the operator gets its value, which is what
/// decides whether a cell has to carry it.
enum class CoefficientOrigin : std::uint8_t {
  /// Read off the material. It varies from cell to cell, and within a cell
  /// wherever the material is sampled at the nodal points.
  Material,
  /// One number for the whole domain, fixed once the run is set up. The
  /// relaxation frequencies are the case: they follow the frequency band and
  /// nothing else, so no material parameter moves them.
  Global,
};

/// One entry of a transposed coefficient matrix, written as a scalar
/// coefficient of the material times a constant factor. A material that
/// declares these gives
///
///     A_dim(row, column) = sum_a coefficients[a] * factor
///
/// over the entries carrying that dim, row and column, so that the geometry
/// and the material can be folded into the matrix separately.
struct CoefficientEntry {
  std::size_t coefficient;
  std::size_t dim;
  std::size_t row;
  std::size_t column;
  double factor;
};

/// One entry of the inverse weight of a medium, in the same coefficients. The coefficient matrix
/// of every direction is the inverse weight times one without material, A_d = W^-1 B_d -- for an
/// elastic medium W^-1 = diag(C, 1/rho) -- so a material that declares these gives
///
///     W^-1(column, row) = sum_a coefficients[a] * factor
///
/// and the matrices of B_d from the same entries as A_d, with the coefficients it states for that
/// (getUnweightedCoefficients). Row and column are given as the transposed coefficient matrices
/// have them, the quantity read first: the transposed operator is B_d^T W^-T. The weight of an
/// isotropic medium is symmetric, the one of an anisotropic medium is not.
struct WeightEntry {
  std::size_t coefficient;
  std::size_t row;
  std::size_t column;
  double factor;
};

/// One entry of a relaxation mechanism's coupling block, with the column
/// given relative to that mechanism's block. It carries no coefficient index:
/// the whole block is weighted by one scalar, and which one that is -- the
/// relaxation frequency, or nothing at all -- is the solver's decision.
struct AnelasticCoefficientEntry {
  std::size_t dim;
  std::size_t row;
  std::size_t columnOffset;
  double factor;
};

/// One entry of the matrix of a source term, as CoefficientEntry but without a direction. One
/// relaxation mechanism contributes the whole table, so the mechanism is not an index here either:
/// a caller walks the table once per mechanism with that mechanism's coefficients.
struct SourceCoefficientEntry {
  std::size_t coefficient;
  std::size_t row;
  std::size_t column;
  double factor;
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
  /// of a solid (see getTransposedFreeSurfaceGodunovState()), one wave per traction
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
/// coefficient, the plastic cohesion [Pa], the largest mean stress in tension [Pa] (none unless the
/// file gives one), the reference strain of a soil with hysteresis (none unless the file gives one,
/// see plasticity::Backbone) and the initial stress [Pa].
struct Plasticity {
  static const inline std::string Text = "plasticity";
  double bulkFriction{};
  double plastCo{};
  double tensionCutoff{std::numeric_limits<double>::infinity()};
  double referenceStrain{std::numeric_limits<double>::infinity()};
  double sXX{};
  double sYY{};
  double sZZ{};
  double sXY{};
  double sYZ{};
  double sXZ{};

  static const std::unordered_map<std::string, double Plasticity::*> ParameterMap;
  static const std::unordered_map<std::string, double Plasticity::*> OptionalParameterMap;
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

inline const std::unordered_map<std::string, double Plasticity::*> Plasticity::OptionalParameterMap{
    {"tensionCutoff", &Plasticity::tensionCutoff},
    {"referenceStrain", &Plasticity::referenceStrain},
};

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
