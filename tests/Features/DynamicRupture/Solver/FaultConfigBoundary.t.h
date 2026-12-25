// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_T_H_

// A face of a fault between cells of two configurations computes in the one of them
// (dr::faultConfig), and reads and moves the side in the other one through conversions
// (kernels::FaultConfigBoundary). Checked here, for every such pair of configurations of the build
// and for either side of the face:
// - the friction law reads the trace of the side as the face can represent it: its projection onto
//   the functions of the face, at the points of the face, in the coordinates of the fault;
// - the side applies the state the friction law imposed on it: the same one where the points are
//   the same, and otherwise, on a plane face, one with the same integrals against the functions
//   that both have;
// - where the face has the lower order, the side applies the outgoing part of what the face does
//   not see of its trace in addition, i.e. it leaves the cell through the face; and
// - a state that is the same everywhere, and that the friction law leaves alone, stays as it is,
// also
//   on a face along which the coordinates of the fault turn.
// A damaged side next to a face that is not damaged has a background stress, which the friction law
// does not see (kernels::TakesBackgroundOff): all of this holds for what the side has beyond it.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/damage/Datastructures.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace faultconfigboundary {

using Matrix = Eigen::MatrixXd;

/// The points of a face, in the parametrisation of the plus side, and their weights, which add up
/// to one.
struct Rule {
  std::vector<std::array<double, 2>> points;
  Eigen::VectorXd weights;
};

/// The rule that the fault faces of the configuration `Cfg` are integrated with.
template <typename Cfg>
Rule ruleOfFault() {
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);
  Rule rule;
  rule.weights.resize(dr::misc::NumBoundaryGaussPoints<Cfg>);
  for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    rule.points.push_back({points(point, 0), points(point, 1)});
    rule.weights(point) = weights(point);
  }
  rule.weights /= rule.weights.sum();
  return rule;
}

/// A rule that integrates the products of two polynomials of the degree `degree` exactly.
inline Rule exactRule(std::size_t degree) {
  const auto perDirection = degree + 1;
  Rule rule;
  rule.points.resize(perDirection * perDirection);
  rule.weights.resize(static_cast<Eigen::Index>(rule.points.size()));
  quadrature::triangleQuadrature(rule.points.data(), rule.weights.data(), perDirection);
  rule.weights /= rule.weights.sum();
  return rule;
}

/// The functions of a face up to the degree `degree` at the points of `rule`, a column per
/// function; in the parametrisation of the minus side if `mirrored`.
inline Matrix functionsAt(const Rule& rule, std::size_t degree, bool mirrored = false) {
  Matrix functions(rule.points.size(), (degree + 1) * (degree + 2) / 2);
  std::vector<double> values(functions.cols());
  for (std::size_t point = 0; point < rule.points.size(); ++point) {
    const auto [xi, eta] = rule.points[point];
    basis_function::face::evaluatePolynomials(
        values.data(), mirrored ? eta : xi, mirrored ? xi : eta, static_cast<std::int32_t>(degree));
    functions.row(point) = Eigen::Map<Eigen::RowVectorXd>(values.data(), functions.cols());
  }
  return functions;
}

/// The matrix that projects a trace of the degree `from` onto the functions of the degree `onto`.
inline Matrix projection(std::size_t from, std::size_t onto) {
  const auto rule = exactRule(std::max(from, onto));
  const auto source = functionsAt(rule, from);
  const auto target = functionsAt(rule, onto);
  const Matrix weighted = target.transpose() * rule.weights.asDiagonal();
  return (weighted * target).ldlt().solve(weighted * source);
}

/// The entries that `view` stores for the fused simulation `sim`, as a matrix.
template <typename Cfg, typename ViewT>
Matrix valuesOf(ViewT& view, std::size_t sim) {
  const auto ofSim = multisim::simtensor<Cfg>(view, static_cast<int>(sim));
  Matrix values = Matrix::Zero(ofSim.shape(0), ofSim.shape(1));
  for (std::size_t row = 0; row < ofSim.shape(0); ++row) {
    for (std::size_t column = 0; column < ofSim.shape(1); ++column) {
      if (ofSim.isInRange(row, column)) {
        values(row, column) = ofSim(row, column);
      }
    }
  }
  return values;
}

/// The number of quantities with a name that a trace and a state at a fault have in the
/// configuration `Cfg`. The memory variables of a viscoelastic material have none; where its solver
/// has them in a trace, they come last, and nothing at a fault reads them.
template <typename Cfg>
constexpr std::size_t NamedQuantities =
    kernels::TransportsMoreThanState<Cfg>
        ? dr::misc::NumQuantities<Cfg>
        : std::min<std::size_t>(dr::misc::NumQuantities<Cfg>,
                                model::MaterialOf<Cfg>::Quantities.size());

/// A trace on a face of the configuration `Cfg`: a row per function, a column per quantity with a
/// name.
template <typename Cfg>
Matrix traceOf(Real<Cfg>* trace, std::size_t sim) {
  auto view = init::faceTrace<Cfg>::view::create(trace);
  return valuesOf<Cfg>(view, sim).leftCols(NamedQuantities<Cfg>);
}

/// A state at the points of a fault face of the configuration `Cfg`: a row per point, a column per
/// quantity with a name.
template <typename Cfg>
Matrix stateOf(Real<Cfg>* state, std::size_t sim) {
  auto view = init::QInterpolated<Cfg>::view::create(state);
  return valuesOf<Cfg>(view, sim).leftCols(NamedQuantities<Cfg>);
}

/// The names of those quantities: those of the state of a cell, or where it transports more than
/// that, those that it transports, with the names that the stress and the velocity have in the
/// other media.
template <typename Cfg>
std::vector<std::string> quantitiesOf() {
  using Material = model::MaterialOf<Cfg>;
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    static const std::array<std::string, 6> Components{"xx", "yy", "zz", "xy", "yz", "xz"};
    std::vector<std::string> names;
    for (const auto& group : Material::TransportGroups) {
      const std::string name(group.role == model::FaceRole::Traction ? "s" : group.name);
      for (std::size_t i = 0; i < group.extent(); ++i) {
        if (group.kind == model::QuantityKind::SymTensor2) {
          names.push_back(name + "_" + Components[i]);
        } else {
          names.push_back(group.extent() > 1 ? name + std::to_string(i + 1) : name);
        }
      }
    }
    REQUIRE(names.size() == dr::misc::NumQuantities<Cfg>);
    return names;
  } else {
    const auto& names = Material::Quantities;
    return {names.begin(), names.begin() + NamedQuantities<Cfg>};
  }
}

/// `values`, with a column per quantity of `from`, with one per quantity of `into`: zero for those
/// that are not among `from`.
inline Matrix inQuantities(const Matrix& values,
                           const std::vector<std::string>& from,
                           const std::vector<std::string>& into) {
  Matrix converted = Matrix::Zero(values.rows(), static_cast<Eigen::Index>(into.size()));
  for (std::size_t quantity = 0; quantity < into.size(); ++quantity) {
    const auto same = std::ranges::find(from, into[quantity]);
    if (same != from.end()) {
      converted.col(quantity) = values.col(std::distance(from.begin(), same));
    }
  }
  return converted;
}

/// The coordinates of a fault: the normal and the two tangents, for the angles of the normal.
struct Frame {
  CoordinateT normal;
  CoordinateT tangent1;
  CoordinateT tangent2;

  Frame(double azimuth, double dip)
      : normal{std::cos(azimuth) * std::cos(dip), std::sin(azimuth) * std::cos(dip), std::sin(dip)},
        tangent1{-std::sin(azimuth), std::cos(azimuth), 0},
        tangent2{
            -std::cos(azimuth) * std::sin(dip), -std::sin(azimuth) * std::sin(dip), std::cos(dip)} {
  }
};

/// The coordinates of a plane fault in general position, and those of a bent one at the point
/// `point` of the face, in the parametrisation of the plus side.
const inline Frame PlaneFrame(0.7, 0.4);
inline Frame bentFrame(const std::array<double, 2>& point) {
  return {0.7 + 0.5 * point[0], 0.4 - 0.3 * point[1] + 0.2 * point[0] * point[0]};
}

/// The rotation of the quantities of the configuration `Cfg` into the coordinates `frame`.
template <typename Cfg>
Matrix rotationIntoFault(const Frame& frame = PlaneFrame) {
  constexpr auto Quantities = dr::misc::NumQuantities<Cfg>;
  Matrix rotation = Matrix::Zero(Quantities, Quantities);
  const auto take = [&](const auto& view) {
    for (std::size_t row = 0; row < Quantities; ++row) {
      for (std::size_t column = 0; column < Quantities; ++column) {
        if (view.isInRange(row, column)) {
          rotation(row, column) = view(row, column);
        }
      }
    }
  };
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    std::array<Real<Cfg>, tensor::transportTinv<Cfg>::size()> matTinv{};
    auto viewTinv = init::transportTinv<Cfg>::view::create(matTinv.data());
    model::detail::writeRotationBlocks<true>(model::MaterialOf<Cfg>::TransportGroups,
                                             frame.normal,
                                             frame.tangent1,
                                             frame.tangent2,
                                             viewTinv);
    take(viewTinv);
  } else {
    std::array<Real<Cfg>, tensor::T<Cfg>::size()> matT{};
    std::array<Real<Cfg>, tensor::Tinv<Cfg>::size()> matTinv{};
    auto viewT = init::T<Cfg>::view::create(matT.data());
    auto viewTinv = init::Tinv<Cfg>::view::create(matTinv.data());
    model::getFaceRotationMatrix<Cfg>(
        frame.normal, frame.tangent1, frame.tangent2, viewT, viewTinv);
    take(viewTinv);
  }
  return rotation;
}

/// The rotations into the coordinates of the fault, plane or bent, at the points of a face of the
/// configuration `Cfg`.
template <typename Cfg>
std::vector<Matrix> rotationsAtPoints(bool bent) {
  std::vector<Matrix> rotations;
  for (const auto& point : ruleOfFault<Cfg>().points) {
    rotations.push_back(rotationIntoFault<Cfg>(bent ? bentFrame(point) : PlaneFrame));
  }
  return rotations;
}

/// Hands a face, or the side of one, the rotation into the coordinates of the fault, which is bent
/// only for a configuration whose cells may be curved.
template <typename Cfg>
void setRotation(DRGodunovData<Cfg>& godunovData, bool bent) {
  if constexpr (MayBeCurved<Cfg>) {
    const auto rotations = rotationsAtPoints<Cfg>(bent);
    init::TinvTPoints<Cfg>::view::create(godunovData.dataTinvT)
        .forall([&](const auto* entry, auto& value) {
          value = static_cast<Real<Cfg>>(rotations[entry[0]](entry[2], entry[1]));
        });
  } else {
    REQUIRE_FALSE(bent);
    const auto rotation = rotationIntoFault<Cfg>();
    init::TinvT<Cfg>::view::create(godunovData.dataTinvT)
        .forall([&](const auto* entry, auto& value) {
          value = static_cast<Real<Cfg>>(rotation(entry[1], entry[0]));
        });
  }
}

/// One layer of the configuration `config` and of `size` faces, of the variables that
/// `addVariables` registers in `storage`.
template <typename F>
void allocateLayer(initializer::Storage& storage,
                   ConfigId config,
                   std::size_t size,
                   const F& addVariables) {
  const initializer::LTSColorMap map(initializer::EnumLayer<HaloType>({HaloType::Interior}),
                                     initializer::EnumLayer<std::size_t>({0}),
                                     initializer::EnumLayer<ConfigId>({config}));
  addVariables(storage);
  storage.setLayerCount(map);
  storage.fixate();
  storage.layer(0).setNumberOfCells(size);
  storage.allocateVariables();
  storage.touchVariables();
}

/// What the checks take of a configuration.
struct ConfigProperties {
  std::size_t degree{};
  std::size_t simulations{};
  std::vector<std::string> quantities;
  /// the rotation of those quantities
  Matrix intoFault;
  Rule rule;
  bool isDouble{};
  bool mayBeCurved{};
  /// whether a fault imposes the velocity on the side as its change (see FaultSubtractsOwnTrace)
  bool velocityAsChange{};
};

inline ConfigProperties propertiesOf(ConfigId config) {
  return dispatchConfig(config, [](auto cfg) {
    using Cfg = decltype(cfg);
    return ConfigProperties{.degree = Cfg::ConvergenceOrder - 1,
                            .simulations = Cfg::NumSimulations,
                            .quantities = quantitiesOf<Cfg>(),
                            .intoFault = rotationIntoFault<Cfg>().topLeftCorner(
                                NamedQuantities<Cfg>, NamedQuantities<Cfg>),
                            .rule = ruleOfFault<Cfg>(),
                            .isDouble = std::is_same_v<Real<Cfg>, double>,
                            .mayBeCurved = MayBeCurved<Cfg>,
                            .velocityAsChange = FaultSubtractsOwnTrace<Cfg>};
  });
}

/// The columns of `state`, with one per quantity of `quantities`, that a friction law imposes: the
/// traction and the velocity, and of a fluid its pressure and its flux through the fault.
inline Matrix imposedOf(const Matrix& state, const std::vector<std::string>& quantities) {
  static const std::vector<std::string> Imposed{
      "s_xx", "s_xy", "s_xz", "v1", "v2", "v3", "p", "v1_f"};
  Matrix imposed = Matrix::Zero(state.rows(), static_cast<Eigen::Index>(Imposed.size()));
  for (std::size_t column = 0; column < Imposed.size(); ++column) {
    const auto found = std::ranges::find(quantities, Imposed[column]);
    if (found != quantities.end()) {
      imposed.col(column) = state.col(std::distance(quantities.begin(), found));
    }
  }
  return imposed;
}

/// `state` with the velocities of `own` added.
inline Matrix withVelocityOf(const Matrix& state,
                             const Matrix& own,
                             const std::vector<std::string>& quantities) {
  Matrix sum = state;
  for (std::size_t quantity = 0; quantity < quantities.size(); ++quantity) {
    if (quantities[quantity].starts_with('v')) {
      sum.col(quantity) += own.col(quantity);
    }
  }
  return sum;
}

/// The width of the step, the points in time in it that the friction law is evaluated at, and the
/// weights that it integrates with, for a face of the configuration `Cfg`; not those of a rule, so
/// that no two of them can be exchanged.
constexpr double Timestep = 0.7;
template <typename Cfg>
std::vector<double> timePoints() {
  std::vector<double> points;
  points.reserve(dr::misc::TimeSteps<Cfg>);
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    points.push_back(Timestep * (static_cast<double>(point) + 0.4) / dr::misc::TimeSteps<Cfg>);
  }
  return points;
}
template <typename Cfg>
std::vector<double> timeWeights() {
  std::vector<double> weights;
  weights.reserve(dr::misc::TimeSteps<Cfg>);
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    weights.push_back(Timestep * (static_cast<double>(point) + 1) / dr::misc::TimeSteps<Cfg>);
  }
  return weights;
}

/// What the solver of a cell of the configuration `Cfg` keeps of its material: of a damaged solid
/// whose moduli and whose initial strain are of the size of one, as the states of the checks are,
/// and vary from point to point where the configuration can hold that.
template <typename Cfg>
void fillLocalData(DynamicRupture::SideLocalData<Cfg>& localData) {
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    using Material = model::MaterialOf<Cfg>;
    using Setup = model::SolverSetup<kernels::SolverOf<Cfg>, Material>;
    Material material{};
    material.rho = 1.3;
    material.lambda0 = 1.1;
    material.mu0 = 0.9;
    material.gammaR = 0.7;
    material.xi0 = -0.8;
    material.epsInitXX = -0.4;
    material.epsInitYY = 0.1;
    material.epsInitZZ = -0.2;
    material.epsInitXY = 0.3;
    material.epsInitXZ = -0.1;
    model::initializeSpecificLocalData<Cfg>(material, 0.0, &localData);
    if constexpr (NodalParameters<Cfg>) {
      LTS::NodalMaterialArray<Cfg> samples{};
      for (std::size_t node = 0; node < samples.size(); ++node) {
        samples[node] = material;
        samples[node].mu0 += 0.1 * std::sin(1.0 + static_cast<double>(node));
      }
      Setup::initializeNodalParameters(samples, &localData);
    }
  }
}

/// Gives the side of a face a random admittance that couples the components, and its inverse.
template <typename Cfg>
void fillAbsorption(dr::FaultAbsorption<Cfg>& absorption, std::mt19937& generator) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  const Eigen::Matrix3d root = Eigen::Matrix3d::NullaryExpr([&] { return gauss(generator); });
  const Eigen::Matrix3d admittance = Eigen::Matrix3d::Identity() + root * root.transpose();
  Eigen::Map<Eigen::Matrix3<Real<Cfg>>>(absorption.admittance) = admittance.cast<Real<Cfg>>();
  Eigen::Map<Eigen::Matrix3<Real<Cfg>>>(absorption.impedance) =
      admittance.inverse().cast<Real<Cfg>>();
}

/**
 * Three faces of a fault in the configuration `Cfg`, plane or bent ones. Next to the first one, the
 * cell of the plus side is in the configuration `other`, and next to the second one that of the
 * minus side; the third one lies between two cells in the configuration of the faces. The sides
 * wrote random traces over the step, and a side that has a background stress has a random one.
 */
template <typename Cfg>
class FaultFaces {
  public:
  static constexpr std::size_t Count = 3;

  explicit FaultFaces(ConfigId other, bool bent = false) : other_(other) {
    DynamicRupture variables;
    allocateLayer(
        faces_, configIdOf<Cfg>(), Count, [&](auto& storage) { variables.addTo(storage); });
    allocateLayer(sides_, other, 2, [](auto& storage) { FaultSides::addTo(storage); });

    auto* information = layer().template var<DynamicRupture::FaceInformation>();
    auto* otherSides = layer().template var<DynamicRupture::OtherSides>();
    auto* godunovData = layer().template var<DynamicRupture::GodunovData>(Cfg());
    const std::array<void**, 2> derivatives{
        layer().template var<DynamicRupture::TimeDerivativePlus>(),
        layer().template var<DynamicRupture::TimeDerivativeMinus>()};
    for (std::size_t face = 0; face < Count; ++face) {
      setRotation<Cfg>(godunovData[face], bent);
      for (std::size_t side = 0; side < 2; ++side) {
        information[face].sideConfigs[side] = configOf(face, side);
        otherSides[face][side] = isOther(face, side) ? initializer::StoragePosition(0, face, face)
                                                     : initializer::StoragePosition::NullPosition;
        derivatives[side][face] = randomDerivatives(configOf(face, side));
      }
    }
    dispatchConfig(other, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      for (std::size_t face = 0; face < 2; ++face) {
        sides_.layer(0).template var<FaultSides::SideInformation>()[face] =
            FaultSideInformation{.meshFace = face, .side = static_cast<std::uint8_t>(face)};
        setRotation<SideCfg>(sides_.layer(0).template var<FaultSides::GodunovData>(SideCfg())[face],
                             bent);
        fillAbsorption<SideCfg>(
            sides_.layer(0).template var<FaultSides::Absorption>(SideCfg())[face], generator_);
        fillLocalData<SideCfg>(
            sides_.layer(0).template var<FaultSides::LocalData>(SideCfg())[face]);
        if constexpr (kernels::TransportsMoreThanState<SideCfg>) {
          fill(restTraceOf<SideCfg>(face), kernels::SolverOf<SideCfg>::FaceTraceSize);
        }
      }
    });
  }

  DynamicRupture::Layer& layer() { return faces_.layer(0); }
  FaultSides::Storage& sides() { return sides_; }

  /// Whether the side `side` of the face `face` is in the other configuration.
  static constexpr bool isOther(std::size_t face, std::size_t side) { return face == side; }

  [[nodiscard]] ConfigId configOf(std::size_t face, std::size_t side) const {
    return isOther(face, side) ? other_ : configIdOf<Cfg>();
  }

  /// What a face needs of the side `side` of the face `face` to read what its cell has.
  kernels::FaultSideData dataOf(std::size_t face, std::size_t side) {
    return kernels::faultSideData<Cfg>(layer(), sides_, face, side);
  }

  /// Puts the side in the other configuration of the face `face` on another rank.
  void moveToAnotherRank(std::size_t face) {
    sides_.layer(0).template var<FaultSides::SideInformation>()[face].onThisRank = false;
  }

  /// The trace of the background stress that the side `side` of the face `face` has per unit of
  /// time, and that the friction law does not see: in the configuration of the side.
  Matrix background(std::size_t face, std::size_t side, std::size_t sim) {
    return dispatchConfig(configOf(face, side), [&](auto sideCfg) -> Matrix {
      using SideCfg = decltype(sideCfg);
      if constexpr (kernels::TakesBackgroundOff<Cfg, SideCfg>) {
        return traceOf<SideCfg>(restTraceOf<SideCfg>(face), sim);
      } else {
        constexpr auto Dim = multisim::BasisDim<SideCfg>;
        return Matrix::Zero(tensor::faceTrace<SideCfg>::Shape[Dim],
                            tensor::faceTrace<SideCfg>::Shape[Dim + 1]);
      }
    });
  }

  /// Lets the side `side` of the face `face` write a state that is the same everywhere on it and
  /// over the whole step, and returns that state: a value per quantity. A background stress of the
  /// side is the same everywhere then as well.
  Matrix writeConstant(std::size_t face, std::size_t side) {
    return dispatchConfig(configOf(face, side), [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      const auto ofSide = propertiesOf(configIdOf<SideCfg>());
      const Matrix functions = functionsAt(ofSide.rule, ofSide.degree);
      const Eigen::VectorXd one =
          functions.colPivHouseholderQr().solve(Eigen::VectorXd::Ones(functions.rows()));
      Matrix state(1, ofSide.quantities.size());
      for (std::size_t quantity = 0; quantity < ofSide.quantities.size(); ++quantity) {
        state(0, quantity) = std::sin(1.0 + static_cast<double>(quantity + side));
      }

      auto* derivatives = static_cast<Real<SideCfg>*>(derivativesOf(face, side));
      std::fill_n(derivatives,
                  kernels::SolverOf<SideCfg>::FaceDerivativesSize,
                  static_cast<Real<SideCfg>>(0));
      // The first function of every basis in time is the function one. A trace per function of it
      // is a tensor of its own, or a slice of one tensor for all of them.
      constexpr bool OneTensor =
          std::extent_v<decltype(tensor::faceDerivatives<SideCfg>::Shape), 1> ==
          multisim::BasisDim<SideCfg> + 3;
      const auto write = [&](auto view) {
        for (std::size_t sim = 0; sim < SideCfg::NumSimulations; ++sim) {
          auto ofSim = multisim::simtensor<SideCfg>(view, sim);
          for (std::size_t quantity = 0; quantity < ofSide.quantities.size(); ++quantity) {
            for (std::size_t function = 0; std::cmp_less(function, one.size()); ++function) {
              const auto value = static_cast<Real<SideCfg>>(one(function) * state(0, quantity));
              if constexpr (OneTensor) {
                ofSim(function, quantity, 0) = value;
              } else if (ofSim.isInRange(function, quantity)) {
                ofSim(function, quantity) = value;
              }
            }
          }
        }
      };
      using Traces = init::faceDerivatives<SideCfg>;
      write(Traces::template view<0>::create(derivatives));
      if constexpr (kernels::TransportsMoreThanState<SideCfg>) {
        // what the cell transports beyond its state has an expansion of its own behind that of it
        constexpr std::size_t Beyond = SideCfg::ConvergenceOrder;
        write(Traces::template view<Beyond>::create(
            derivatives + yateto::computeFamilySize<tensor::faceDerivatives<SideCfg>>(1, Beyond)));
      }
      if constexpr (kernels::TakesBackgroundOff<Cfg, SideCfg>) {
        auto rest = init::faceTrace<SideCfg>::view::create(restTraceOf<SideCfg>(face));
        rest.setZero();
        for (std::size_t quantity = 0; quantity < ofSide.quantities.size(); ++quantity) {
          for (std::size_t function = 0; std::cmp_less(function, one.size()); ++function) {
            for (std::size_t sim = 0; sim < SideCfg::NumSimulations; ++sim) {
              multisim::multisimWrap<SideCfg>(rest, sim, function, quantity) =
                  static_cast<Real<SideCfg>>(one(function) *
                                             std::cos(2.0 + static_cast<double>(quantity)));
            }
          }
        }
      }
      return state;
    });
  }

  /// What the side `side` of the face `face` wrote there beyond its background stress, as a trace
  /// of its own configuration, in its own parametrisation: at the time `time`, or integrated over
  /// the step as the friction law integrates.
  Matrix traceAt(std::size_t face, std::size_t side, double time, std::size_t sim) {
    return dispatchConfig(configOf(face, side), [&](auto sideCfg) -> Matrix {
      using SideCfg = decltype(sideCfg);
      alignas(Alignment) FaceTraceT<SideCfg> trace{};
      kernels::Time<SideCfg> timeKernel;
      timeKernel.evaluateTrace(kernels::timeBasis<SideCfg>().point(time, Timestep),
                               static_cast<const Real<SideCfg>*>(derivativesOf(face, side)),
                               trace.data());
      return traceOf<SideCfg>(trace.data(), sim) - background(face, side, sim);
    });
  }
  Matrix integrated(std::size_t face, std::size_t side, std::size_t sim) {
    return integrate(
        [&](std::size_t point) { return traceAt(face, side, timePoints<Cfg>()[point], sim); });
  }

  /// The state the friction law reads of the side `side` of the face `face` at the point `point` in
  /// time, and integrated over the step.
  Matrix interpolated(std::size_t face, std::size_t side, std::size_t point, std::size_t sim) {
    auto* states = side == 0 ? layer().template var<DynamicRupture::QInterpolatedPlus>(Cfg())
                             : layer().template var<DynamicRupture::QInterpolatedMinus>(Cfg());
    return stateOf<Cfg>(states[face][point], sim);
  }
  Matrix read(std::size_t face, std::size_t side, std::size_t sim) {
    return integrate([&](std::size_t point) { return interpolated(face, side, point, sim); });
  }

  /// Imposes a random state on the side `side` of the face `face`.
  void imposeRandom(std::size_t face, std::size_t side) {
    fill(imposedState(face, side), tensor::QInterpolated<Cfg>::size());
  }

  /// Imposes the state on the side `side` of the face `face` that was read of it, in the form in
  /// which the friction law imposes one: in the quantities of the traction and of the velocity, the
  /// latter less the one that was read where it is the change that the side takes.
  void imposeRead(std::size_t face, std::size_t side) {
    auto view = init::QInterpolated<Cfg>::view::create(imposedState(face, side));
    view.setZero();
    const auto names = quantitiesOf<Cfg>();
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const Matrix state = read(face, side, sim);
      for (const auto* name : {"s_xx", "s_xy", "s_xz", "v1", "v2", "v3", "p", "v1_f"}) {
        const auto found = std::ranges::find(names, name);
        if (found == names.end() || (FaultSubtractsOwnTrace<Cfg> && found->starts_with('v'))) {
          continue;
        }
        const auto quantity = std::distance(names.begin(), found);
        for (Eigen::Index point = 0; point < state.rows(); ++point) {
          multisim::multisimWrap<Cfg>(view, sim, point, quantity) =
              static_cast<Real<Cfg>>(state(point, quantity));
        }
      }
    }
  }

  /// The state the friction law imposed on the side `side` of the face `face`.
  Matrix imposed(std::size_t face, std::size_t side, std::size_t sim) {
    return stateOf<Cfg>(imposedState(face, side), sim);
  }

  /// The one the side in the other configuration of the face `face` applies.
  Matrix applied(std::size_t face, std::size_t sim) {
    return dispatchConfig(other_, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      return stateOf<SideCfg>(
          sides_.layer(0).template var<FaultSides::ImposedState>(SideCfg())[face], sim);
    });
  }

  /// The impedance of the medium of that side.
  Eigen::Matrix3d impedance(std::size_t face) {
    return dispatchConfig(other_, [&](auto sideCfg) -> Eigen::Matrix3d {
      using SideCfg = decltype(sideCfg);
      return Eigen::Map<const Eigen::Matrix3<Real<SideCfg>>>(
                 sides_.layer(0).template var<FaultSides::Absorption>(SideCfg())[face].impedance)
          .template cast<double>();
    });
  }

  private:
  template <typename RealT>
  void fill(RealT* values, std::size_t count) {
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    std::generate_n(values, count, [&] { return static_cast<RealT>(uniform(generator_)); });
  }

  /// The sum of `atPoint(point)` over the points in time of the friction law, with their weights.
  template <typename F>
  static Matrix integrate(const F& atPoint) {
    Matrix sum = timeWeights<Cfg>()[0] * atPoint(0);
    for (std::size_t point = 1; point < timeWeights<Cfg>().size(); ++point) {
      sum += timeWeights<Cfg>()[point] * atPoint(point);
    }
    return sum;
  }

  void* derivativesOf(std::size_t face, std::size_t side) {
    return side == 0 ? layer().template var<DynamicRupture::TimeDerivativePlus>()[face]
                     : layer().template var<DynamicRupture::TimeDerivativeMinus>()[face];
  }

  /// The background trace of the side in the other configuration, `SideCfg`, of the face `face`.
  template <typename SideCfg>
  Real<SideCfg>* restTraceOf(std::size_t face) {
    return sides_.layer(0).template var<FaultSides::RestTrace>(SideCfg())[face];
  }

  Real<Cfg>* imposedState(std::size_t face, std::size_t side) {
    return side == 0 ? layer().template var<DynamicRupture::ImposedStatePlus>(Cfg())[face]
                     : layer().template var<DynamicRupture::ImposedStateMinus>(Cfg())[face];
  }

  void* randomDerivatives(ConfigId config) {
    return dispatchConfig(config, [&](auto sideCfg) -> void* {
      using SideCfg = decltype(sideCfg);
      constexpr auto Size = kernels::SolverOf<SideCfg>::FaceDerivativesSize;
      auto* derivatives = static_cast<Real<SideCfg>*>(
          allocator_.allocateMemory(Size * sizeof(Real<SideCfg>), Alignment));
      fill(derivatives, Size);
      return derivatives;
    });
  }

  ConfigId other_;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 generator_{20261224};
  memory::ManagedAllocator allocator_;
  DynamicRupture::Storage faces_;
  FaultSides::Storage sides_;
};

/// Checks that `values` are `expected`, a column per quantity.
inline void checkEqual(const Matrix& values, const Matrix& expected, double tolerance) {
  REQUIRE(values.rows() == expected.rows());
  REQUIRE(values.cols() == expected.cols());
  const double scale = std::max(1.0, expected.cwiseAbs().maxCoeff());
  for (Eigen::Index quantity = 0; quantity < values.cols(); ++quantity) {
    CAPTURE(quantity);
    CHECK((values.col(quantity) - expected.col(quantity)).cwiseAbs().maxCoeff() <=
          tolerance * scale);
  }
}

/// Calls `function` for every configuration that a cell next to a face of a fault of the
/// configuration `Cfg` may have, other than that one.
template <typename Cfg, typename F>
void forEachOther(const F& function) {
  forEachConfig([&](auto cfg) {
    constexpr auto Face = configIdOf<Cfg>();
    constexpr auto Side = configIdOf<decltype(cfg)>();
    if (Side != Face && dr::faultConvertible(Face, Side) && dr::faultConfig(Face, Side) == Face) {
      CAPTURE(configName(configValue(Side)));
      function(Side);
    }
  });
}

} // namespace faultconfigboundary

TEST_CASE("Both sides of a fault agree on the configuration of its faces" *
          doctest::test_suite("dr")) {
  forEachConfig([](auto plusCfg) {
    constexpr auto Plus = configIdOf<decltype(plusCfg)>();
    CHECK(dr::faultConfig(Plus, Plus) == Plus);
    for (ConfigId minus = 0; minus < builtConfigCount(); ++minus) {
      CAPTURE(configName(configValue(Plus)));
      CAPTURE(configName(configValue(minus)));
      const auto config = dr::faultConfig(Plus, minus);
      CHECK((config == Plus || config == minus));
      CHECK(config == dr::faultConfig(minus, Plus));
      CHECK(dr::faultConvertible(Plus, minus) == dr::faultConvertible(minus, Plus));
    }
  });
}

TEST_CASE_TEMPLATE_DEFINE("The friction law reads a side in another configuration" *
                              doctest::test_suite("dr"),
                          Cfg,
                          FaultConfigBoundaryReads) {
  using namespace faultconfigboundary;
  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    REQUIRE(boundary.faces() == std::vector<std::size_t>{0, 1});
    CHECK(boundary.contains(0));
    CHECK(boundary.contains(1));
    CHECK_FALSE(boundary.contains(2));

    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    for (std::size_t face = 0; face < 2; ++face) {
      CAPTURE(face);
      boundary.interpolate(face);
      for (std::size_t side = 0; side < 2; ++side) {
        CAPTURE(side);
        const auto ofSide = propertiesOf(faces.configOf(face, side));
        const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-11 : 1e-4;
        // the trace in the functions and the quantities of the face, at its points
        const Matrix evaluation = functionsAt(ofFace.rule, ofFace.degree, side == 1) *
                                  projection(ofSide.degree, ofFace.degree);
        for (std::size_t point = 0; point < timePoints<Cfg>().size(); ++point) {
          CAPTURE(point);
          for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
            const Matrix expected =
                evaluation *
                inQuantities(faces.traceAt(face, side, timePoints<Cfg>()[point], sim),
                             ofSide.quantities,
                             ofFace.quantities) *
                ofFace.intoFault.transpose();
            checkEqual(faces.interpolated(face, side, point, sim), expected, tolerance);
          }
        }
      }
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryReads, DynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE("A side in another configuration applies what the friction law imposed" *
                              doctest::test_suite("dr"),
                          Cfg,
                          FaultConfigBoundaryImposes) {
  using namespace faultconfigboundary;
  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    const auto ofSide = propertiesOf(other);
    const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-11 : 1e-4;
    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    const auto weights = timeWeights<Cfg>();
    const double duration = std::accumulate(weights.begin(), weights.end(), 0.0);
    for (std::size_t face = 0; face < 2; ++face) {
      // the side in the other configuration
      const std::size_t side = face;
      CAPTURE(side);
      boundary.interpolate(face);
      faces.imposeRandom(face, 0);
      faces.imposeRandom(face, 1);
      boundary.impose(face);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        // the trace of the side in the quantities of a state, and what it is at the points
        const Matrix trace =
            inQuantities(faces.integrated(face, side, sim), ofSide.quantities, ofSide.quantities);
        const Matrix sideFunctions = functionsAt(ofSide.rule, ofSide.degree, side == 1);
        const auto atSide = [&](const Matrix& trace) -> Matrix {
          return sideFunctions * trace * ofSide.intoFault.transpose();
        };

        // the states as a whole, also of a velocity that is given as the change of it, and that of
        // the side less its background
        Matrix ofFriction = faces.imposed(face, side, sim);
        if (ofFace.velocityAsChange) {
          ofFriction = withVelocityOf(ofFriction, faces.read(face, side, sim), ofFace.quantities);
        }
        Matrix ofLift =
            faces.applied(face, sim) - atSide(duration * faces.background(face, side, sim));
        if (ofSide.velocityAsChange) {
          ofLift = withVelocityOf(ofLift, atSide(trace), ofSide.quantities);
        }
        const Matrix imposed = imposedOf(
            inQuantities(ofFriction, ofFace.quantities, ofSide.quantities), ofSide.quantities);
        const Matrix applied = imposedOf(ofLift, ofSide.quantities);
        if (ofFace.degree == ofSide.degree) {
          checkEqual(applied, imposed, tolerance);
          continue;
        }

        // the state in the functions of the face, the closest one at its points; and in those of
        // the side
        const Matrix functions = functionsAt(ofFace.rule, ofFace.degree);
        const Matrix weighted = functions.transpose() * ofFace.rule.weights.asDiagonal();
        const Matrix state = (weighted * functions).ldlt().solve(weighted * imposed);
        const Matrix expected = functionsAt(ofSide.rule, ofSide.degree) *
                                projection(ofFace.degree, ofSide.degree) * state;

        // the same integrals against the functions that both have
        const auto shared = std::min(ofFace.degree, ofSide.degree);
        const auto moments = [&](const ConfigProperties& of, const Matrix& values) -> Matrix {
          return functionsAt(of.rule, shared).transpose() * of.rule.weights.asDiagonal() * values;
        };
        checkEqual(moments(ofSide, applied), moments(ofFace, imposed), tolerance);

        if (ofFace.degree > ofSide.degree) {
          checkEqual(applied, expected, tolerance);
          continue;
        }

        // what the face does not see of the trace of the side leaves the cell: a state whose
        // traction is that of a wave out of the cell, and which leaves one into the cell of it
        const Matrix unseen =
            imposedOf(atSide(trace - projection(ofFace.degree, ofSide.degree) *
                                         projection(ofSide.degree, ofFace.degree) * trace),
                      ofSide.quantities);
        const Matrix outgoing = applied - expected;
        const Matrix incoming = unseen - outgoing;
        // the traction (the first three quantities that are imposed) less the one that the velocity
        // (the next three) has in a wave out of the cell (sign 1), or into it (sign -1); the
        // impedance is symmetric
        const Matrix impedance = (side == 0 ? -1.0 : 1.0) * faces.impedance(face);
        const auto mismatch = [&](const Matrix& state, double sign) -> Matrix {
          return state.leftCols(3) - sign * state.middleCols(3, 3) * impedance;
        };
        const Matrix none = Matrix::Zero(applied.rows(), 3);
        const double scale = std::max(1.0, impedance.cwiseAbs().maxCoeff());
        checkEqual(mismatch(outgoing, 1), none, scale * tolerance);
        checkEqual(mismatch(incoming, -1), none, scale * tolerance);
        // (there is something that the face does not see)
        CHECK(outgoing.cwiseAbs().maxCoeff() > 1e-3);
      }
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryImposes, DynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE(
    "A side in another configuration keeps a state that is the same everywhere" *
        doctest::test_suite("dr"),
    Cfg,
    FaultConfigBoundaryKeeps) {
  using namespace faultconfigboundary;
  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    const auto ofSide = propertiesOf(other);
    const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-12 : 1e-5;
    // no plane face is bent; and a face that may be bent has two sides that may be
    const bool bent = ofFace.mayBeCurved && ofSide.mayBeCurved;
    FaultFaces<Cfg> faces(other, bent);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    const auto rotations = dispatchConfig(
        other, [&](auto sideCfg) { return rotationsAtPoints<decltype(sideCfg)>(bent); });
    const auto weights = timeWeights<Cfg>();
    const double duration = std::accumulate(weights.begin(), weights.end(), 0.0);

    for (std::size_t face = 0; face < 2; ++face) {
      const std::size_t side = face;
      CAPTURE(side);
      const Matrix state = duration * faces.writeConstant(face, side);
      boundary.interpolate(face);
      faces.imposeRead(face, 0);
      faces.imposeRead(face, 1);
      boundary.impose(face);

      Matrix expected(rotations.size(), state.cols());
      for (std::size_t point = 0; point < rotations.size(); ++point) {
        expected.row(point) =
            state * rotations[point].topLeftCorner(state.cols(), state.cols()).transpose();
      }
      if (ofSide.velocityAsChange) {
        // the velocity does not change
        expected = withVelocityOf(expected, -expected, ofSide.quantities);
      }
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        checkEqual(imposedOf(faces.applied(face, sim), ofSide.quantities),
                   imposedOf(expected, ofSide.quantities),
                   tolerance);
      }
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryKeeps, DynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE("The outputs read a side of a fault in another configuration" *
                              doctest::test_suite("dr"),
                          Cfg,
                          FaultConfigBoundaryOutputs) {
  using namespace faultconfigboundary;
  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    const auto ofSide = propertiesOf(other);
    const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-11 : 1e-4;
    const auto inFace = [&](const Matrix& trace) -> Matrix {
      return projection(ofSide.degree, ofFace.degree) *
             inQuantities(trace, ofSide.quantities, ofFace.quantities);
    };
    alignas(Alignment) FaceTraceT<Cfg> converted{};

    FaultFaces<Cfg> faces(other);
    constexpr double Time = 0.3 * Timestep;
    kernels::faultTraceAtTime<Cfg>(
        other,
        Time,
        Timestep,
        faces.layer().template var<DynamicRupture::TimeDerivativePlus>()[0],
        faces.dataOf(0, 0),
        converted.data());
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      checkEqual(
          traceOf<Cfg>(converted.data(), sim), inFace(faces.traceAt(0, 0, Time, sim)), tolerance);
    }

    dispatchConfig(other, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
      std::mt19937 generator(20261224);
      std::uniform_real_distribution<double> uniform(-1.0, 1.0);
      alignas(Alignment) std::array<Real<SideCfg>, tensor::Q<SideCfg>::size()> dofs{};
      std::ranges::generate(dofs, [&] { return static_cast<Real<SideCfg>>(uniform(generator)); });
      alignas(Alignment) std::array<Real<SideCfg>, tensor::I<SideCfg>::size()> transported{};
      if constexpr (kernels::TransportsMoreThanState<SideCfg>) {
        DynamicRupture::SideLocalData<SideCfg> localData{};
        fillLocalData<SideCfg>(localData);
        kernels::Time<SideCfg>::stateToTransport(dofs.data(), localData, transported.data());
      } else {
        std::ranges::copy(dofs, transported.begin());
      }
      for (std::size_t cellSide = 0; cellSide < Cell::NumFaces; ++cellSide) {
        CAPTURE(cellSide);
        alignas(Alignment) FaceTraceT<SideCfg> trace{};
        writeFaceTrace<SideCfg>(transported.data(), cellSide, trace.data());
        kernels::faultTraceOfDofs<Cfg>(
            other, cellSide, dofs.data(), faces.dataOf(0, 0), converted.data());
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          checkEqual(traceOf<Cfg>(converted.data(), sim),
                     inFace(traceOf<SideCfg>(trace.data(), sim) - faces.background(0, 0, sim)),
                     tolerance);
        }
      }
    });
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryOutputs, DynamicRuptureConfigs);

// The friction law of a face is evaluated on the ranks of both sides. A side in another
// configuration whose cell is on another rank is read there as on its own, but takes nothing.
TEST_CASE_TEMPLATE_DEFINE("A side of a fault on another rank takes no state" *
                              doctest::test_suite("dr"),
                          Cfg,
                          FaultConfigBoundaryRanks) {
  using namespace faultconfigboundary;
  forEachOther<Cfg>([&](ConfigId other) {
    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    for (std::size_t face = 0; face < 2; ++face) {
      const std::size_t side = face;
      CAPTURE(side);
      boundary.interpolate(face);
      const Matrix read = faces.read(face, side, 0);
      faces.imposeRandom(face, side);
      boundary.impose(face);
      const Matrix applied = faces.applied(face, 0);

      faces.moveToAnotherRank(face);
      boundary.interpolate(face);
      checkEqual(faces.read(face, side, 0), read, 0);
      faces.imposeRandom(face, side);
      boundary.impose(face);
      checkEqual(faces.applied(face, 0), applied, 0);
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryRanks, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_T_H_
