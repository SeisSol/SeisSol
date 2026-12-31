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
//   the functions of the face, at the points of the face, in the coordinates of the fault; or the
//   Riemann problem of these projections of both sides;
// - the side applies the state the friction law imposed on it: the same one where the points are
//   the same, and otherwise, on a plane face, one with the same integrals against the functions
//   that both have;
// - where one of the two takes only the traction of a fault, the side takes the one that is the
//   closest in the functions of the face: as the trace of a neighbor, or by a wave into its cell;
// - where the face has the lower order, the side applies the outgoing part of what the face does
//   not see of its trace in addition, i.e. it leaves the cell through the face;
// - a state that is the same everywhere, and that the friction law leaves alone, stays as it is,
//   also on a face along which the coordinates of the fault turn; and
// - on GPUs, the batches of all sides read and hand over the same as the host does face by face.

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
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Setup/FaultLoad.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/TractionTraces.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#ifdef ACL_DEVICE
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureRecorder.h"

#include <Device/device.h>
#endif

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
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
    std::min<std::size_t>(dr::misc::NumQuantities<Cfg>, model::MaterialOf<Cfg>::Quantities.size());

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

/// The names of those quantities.
template <typename Cfg>
std::vector<std::string> quantitiesOf() {
  const auto& names = model::MaterialOf<Cfg>::Quantities;
  return {names.begin(), names.begin() + NamedQuantities<Cfg>};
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
  std::array<Real<Cfg>, tensor::T<Cfg>::size()> matT{};
  std::array<Real<Cfg>, tensor::Tinv<Cfg>::size()> matTinv{};
  auto viewT = init::T<Cfg>::view::create(matT.data());
  auto viewTinv = init::Tinv<Cfg>::view::create(matTinv.data());
  model::getFaceRotationMatrix<Cfg>(frame.normal, frame.tangent1, frame.tangent2, viewT, viewTinv);
  constexpr auto Quantities = dr::misc::NumQuantities<Cfg>;
  Matrix rotation = Matrix::Zero(Quantities, Quantities);
  for (std::size_t row = 0; row < Quantities; ++row) {
    for (std::size_t column = 0; column < Quantities; ++column) {
      if (viewTinv.isInRange(row, column)) {
        rotation(row, column) = viewTinv(row, column);
      }
    }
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
/// only for a configuration whose cells may be curved, and the one of a traction out of them.
template <typename Cfg>
void setRotation(DRGodunovData<Cfg>& godunovData, bool bent) {
  if constexpr (Curvilinear<Cfg>) {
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
    if constexpr (FaultHandsTraction<Cfg> && model::MaterialOf<Cfg>::SupportsDR) {
      const Matrix inverse = rotation.inverse();
      std::array<Real<Cfg>, tensor::T<Cfg>::size()> matT{};
      init::T<Cfg>::view::create(matT.data()).forall([&](const auto* entry, auto& value) {
        if (entry[0] < inverse.rows() && entry[1] < inverse.cols()) {
          value = static_cast<Real<Cfg>>(inverse(entry[0], entry[1]));
        }
      });
      kernels::setTractionRotation<Cfg>(godunovData, matT.data());
    }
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
  /// whether a cell takes only the traction of a fault, as a trace (see FaultHandsTraction)
  bool handsTraction{};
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
                            .mayBeCurved = Curvilinear<Cfg>,
                            .velocityAsChange = FaultSubtractsOwnTrace<Cfg>,
                            .handsTraction = FaultHandsTraction<Cfg>};
  });
}

/// The states with the traction `traction` and nothing else: a column per quantity of
/// `quantities`.
inline Matrix ofTraction(const Matrix& traction, const std::vector<std::string>& quantities) {
  return inQuantities(traction, {"s_xx", "s_xy", "s_xz"}, quantities);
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
 * wrote random traces over the step, and a friction law that reads the Riemann problem of the faces
 * (FaultHandsTraction) gets a random one that couples all components.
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

    if constexpr (FaultHandsTraction<Cfg>) {
      std::uniform_real_distribution<double> uniform(-1.0, 1.0);
      for (auto* matrix : {&impedance_.eta, &impedance_.bPlus, &impedance_.bMinus}) {
        *matrix = matrix->NullaryExpr([&] { return uniform(generator_); });
      }
    }

    auto* information = layer().template var<DynamicRupture::FaceInformation>();
    auto* otherSides = layer().template var<DynamicRupture::OtherSides>();
    auto* godunovData = layer().template var<DynamicRupture::GodunovData>(Cfg());
    const std::array<void**, 2> derivatives{
        layer().template var<DynamicRupture::TimeDerivativePlus>(),
        layer().template var<DynamicRupture::TimeDerivativeMinus>()};
    for (std::size_t face = 0; face < Count; ++face) {
      setRotation<Cfg>(godunovData[face], bent);
      if constexpr (FaultHandsTraction<Cfg>) {
        initializer::setLoadMatrices<Cfg>(godunovData[face],
                                          PlaneFrame.normal,
                                          PlaneFrame.tangent1,
                                          PlaneFrame.tangent2,
                                          impedance_);
      }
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
        setRotation<SideCfg>(sides_.layer(0).template var<FaultSides::GodunovData>(SideCfg())[face],
                             bent);
        fillAbsorption<SideCfg>(
            sides_.layer(0).template var<FaultSides::Absorption>(SideCfg())[face], generator_);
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

  /// Lets the side `side` of the face `face` write a state that is the same everywhere on it and
  /// over the whole step, and returns that state: a value per quantity.
  Matrix writeConstant(std::size_t face, std::size_t side) {
    return dispatchConfig(configOf(face, side), [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      const auto ofSide = propertiesOf(configIdOf<SideCfg>());
      const Matrix functions = functionsAt(ofSide.rule, ofSide.degree);
      const Eigen::VectorXd one =
          functions.colPivHouseholderQr().solve(Eigen::VectorXd::Ones(functions.rows()));
      Matrix state(1, ofSide.quantities.size());

      auto* derivatives = static_cast<Real<SideCfg>*>(derivativesOf(face, side));
      std::fill_n(derivatives,
                  kernels::SolverOf<SideCfg>::FaceDerivativesSize,
                  static_cast<Real<SideCfg>>(0));
      // The first function of every basis in time is the function one. A trace per function of it
      // is a tensor of its own, or a slice of one tensor for all of them.
      auto view = init::faceDerivatives<SideCfg>::template view<0>::create(derivatives);
      constexpr bool OneTensor =
          std::extent_v<decltype(tensor::faceDerivatives<SideCfg>::Shape), 1> ==
          multisim::BasisDim<SideCfg> + 3;
      for (std::size_t quantity = 0; quantity < ofSide.quantities.size(); ++quantity) {
        state(0, quantity) = std::sin(1.0 + static_cast<double>(quantity + side));
        for (std::size_t function = 0; std::cmp_less(function, one.size()); ++function) {
          const auto value = static_cast<Real<SideCfg>>(one(function) * state(0, quantity));
          for (std::size_t sim = 0; sim < SideCfg::NumSimulations; ++sim) {
            if constexpr (OneTensor) {
              multisim::multisimWrap<SideCfg>(view, sim, function, quantity, 0) = value;
            } else {
              multisim::multisimWrap<SideCfg>(view, sim, function, quantity) = value;
            }
          }
        }
      }
      return state;
    });
  }

  /// What the side `side` of the face `face` wrote there, as a trace of its own configuration, in
  /// its own parametrisation: at the time `time`, or integrated over the step as the friction law
  /// integrates.
  Matrix traceAt(std::size_t face, std::size_t side, double time, std::size_t sim) {
    return dispatchConfig(configOf(face, side), [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      alignas(Alignment) FaceTraceT<SideCfg> trace{};
      kernels::Time<SideCfg> timeKernel;
      timeKernel.evaluateTrace(kernels::timeBasis<SideCfg>().point(time, Timestep),
                               static_cast<const Real<SideCfg>*>(derivativesOf(face, side)),
                               trace.data());
      return traceOf<SideCfg>(trace.data(), sim);
    });
  }
  Matrix integrated(std::size_t face, std::size_t side, std::size_t sim) {
    return integrate(
        [&](std::size_t point) { return traceAt(face, side, timePoints<Cfg>()[point], sim); });
  }

  /// What the face `face` sees of the trace `trace` of its side `side`: the closest one in its own
  /// functions and quantities, at its points, in the coordinates of the fault.
  Matrix seen(std::size_t face, std::size_t side, const Matrix& trace) const {
    const auto ofFace = propertiesOf(configIdOf<Cfg>());
    const auto ofSide = propertiesOf(configOf(face, side));
    return functionsAt(ofFace.rule, ofFace.degree, side == 1) *
           projection(ofSide.degree, ofFace.degree) *
           inQuantities(trace, ofSide.quantities, ofFace.quantities) * ofFace.intoFault.transpose();
  }

  /// The Riemann problem of the states `plus` and `minus` of the two sides, in the coordinates of
  /// the fault: the traction if the fault does not slip, and the jump of the velocity.
  Matrix riemannProblem(const Matrix& plus, const Matrix& minus) const {
    const auto names = quantitiesOf<Cfg>();
    const Matrix ofPlus = imposedOf(plus, names);
    const Matrix ofMinus = imposedOf(minus, names);
    const Matrix jump = ofMinus.middleCols(3, 3) - ofPlus.middleCols(3, 3);
    Matrix problem(plus.rows(), 6);
    problem << ofPlus.leftCols(3) * impedance_.bPlus.transpose() +
                   ofMinus.leftCols(3) * impedance_.bMinus.transpose() +
                   jump * impedance_.eta.transpose(),
        jump;
    return problem;
  }

  /// The one that the friction law reads of the face `face` at the point `point` in time.
  Matrix load(std::size_t face, std::size_t point, std::size_t sim) {
    auto view = init::faultLoad<Cfg>::view::create(
        layer().template var<DynamicRupture::FaultLoad>(Cfg())[face][point]);
    return valuesOf<Cfg>(view, sim);
  }

  /// Overwrites all that the friction law reads, and all that the sides get.
  void spoil() {
    constexpr auto NaN = std::numeric_limits<Real<Cfg>>::quiet_NaN();
    const auto spoilFaces = [&](auto* values) {
      using ArrayT = std::remove_pointer_t<decltype(values)>;
      std::fill_n(reinterpret_cast<Real<Cfg>*>(values), Count * sizeof(ArrayT) / sizeof(NaN), NaN);
    };
    spoilFaces(layer().template var<DynamicRupture::QInterpolatedPlus>(Cfg()));
    spoilFaces(layer().template var<DynamicRupture::QInterpolatedMinus>(Cfg()));
    spoilFaces(layer().template var<DynamicRupture::FaultLoad>(Cfg()));
    spoilFaces(layer().template var<DynamicRupture::TractionTraces>(Cfg()));
    dispatchConfig(other_, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      constexpr auto SideNaN = std::numeric_limits<Real<SideCfg>>::quiet_NaN();
      const auto spoilSides = [&](auto* values) {
        using ArrayT = std::remove_pointer_t<decltype(values)>;
        std::fill_n(reinterpret_cast<Real<SideCfg>*>(values),
                    sides_.layer(0).size() * sizeof(ArrayT) / sizeof(SideNaN),
                    SideNaN);
      };
      spoilSides(sides_.layer(0).template var<FaultSides::ImposedState>(SideCfg()));
      spoilSides(sides_.layer(0).template var<FaultSides::TractionTraces>(SideCfg()));
    });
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

  /// Imposes a random state on the side `side` of the face `face`; or a random traction on the
  /// face, as the traces for its cells as well.
  void imposeRandom(std::size_t face, std::size_t side) {
    if constexpr (FaultHandsTraction<Cfg>) {
      fill(imposedTraction(face), tensor::imposedTraction<Cfg>::size());
      writeTractionTraces(face);
    } else {
      fill(imposedState(face, side), tensor::QInterpolated<Cfg>::size());
    }
  }

  /// Imposes the state on the side `side` of the face `face` that was read of it, in the form in
  /// which the friction law imposes one: in the quantities of the traction and of the velocity, the
  /// latter less the one that was read where it is the change that the side takes; or the traction
  /// of that state on the face.
  void imposeRead(std::size_t face, std::size_t side) {
    if constexpr (FaultHandsTraction<Cfg>) {
      auto view = init::imposedTraction<Cfg>::view::create(imposedTraction(face));
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        const Matrix traction =
            imposedOf(seen(face, side, integrated(face, side, sim)), quantitiesOf<Cfg>());
        for (Eigen::Index point = 0; point < traction.rows(); ++point) {
          for (Eigen::Index component = 0; component < 3; ++component) {
            multisim::multisimWrap<Cfg>(view, sim, point, component) =
                static_cast<Real<Cfg>>(traction(point, component));
          }
        }
      }
      writeTractionTraces(face);
    } else {
      imposeState(face, side);
    }
  }

  /// The state the friction law imposed on the side `side` of the face `face`.
  Matrix imposed(std::size_t face, std::size_t side, std::size_t sim) {
    return stateOf<Cfg>(imposedState(face, side), sim);
  }

  /// The traction of that state, or the one that the friction law imposed on the face.
  Matrix tractionImposed(std::size_t face, std::size_t side, std::size_t sim) {
    if constexpr (FaultHandsTraction<Cfg>) {
      auto view = init::imposedTraction<Cfg>::view::create(imposedTraction(face));
      return valuesOf<Cfg>(view, sim);
    } else {
      return imposedOf(imposed(face, side, sim), quantitiesOf<Cfg>()).leftCols(3);
    }
  }

  /// The state that the side in the other configuration of the face `face` applies.
  Matrix applied(std::size_t face, std::size_t sim) {
    return dispatchConfig(other_, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      return stateOf<SideCfg>(
          sides_.layer(0).template var<FaultSides::ImposedState>(SideCfg())[face], sim);
    });
  }

  /// The state of the trace that this side hands its cell in the place of one of the neighbor
  /// (FaultHandsTraction), at the points of the side, in the coordinates of the fault.
  Matrix handed(std::size_t face, std::size_t sim) {
    return dispatchConfig(other_, [&](auto sideCfg) -> Matrix {
      using SideCfg = decltype(sideCfg);
      if constexpr (FaultHandsTraction<SideCfg>) {
        const auto ofSide = propertiesOf(other_);
        // (the side `face` of the face, see isOther(); the trace is in the parametrisation of the
        // other side)
        auto* traces = sides_.layer(0).template var<FaultSides::TractionTraces>(SideCfg())[face];
        return functionsAt(ofSide.rule, ofSide.degree, face == 0) *
               traceOf<SideCfg>(traces[face], sim) * ofSide.intoFault.transpose();
      } else {
        return {};
      }
    });
  }

  /// Writes the traces of the traction that the friction law imposed on the face `face`, which the
  /// cluster does before it hands anything to the sides; nothing where it imposes states.
  void writeTractionTraces(std::size_t face) {
    if constexpr (FaultHandsTraction<Cfg>) {
      kernels::writeTractionTraces<Cfg>(
          layer().template var<DynamicRupture::GodunovData>(Cfg())[face],
          imposedTraction(face),
          layer().template var<DynamicRupture::TractionTraces>(Cfg())[face]);
    }
  }

#ifdef ACL_DEVICE
  /// Copies all that the faces and the sides have to the device, and records the batches.
  void toDevice() {
    const std::array<void**, 2> onDevice{
        layer().template var<DynamicRupture::TimeDerivativePlusDevice>(),
        layer().template var<DynamicRupture::TimeDerivativeMinusDevice>()};
    for (std::size_t face = 0; face < Count; ++face) {
      for (std::size_t side = 0; side < 2; ++side) {
        onDevice[side][face] = dispatchConfig(configOf(face, side), [&](auto sideCfg) -> void* {
          using SideReal = Real<decltype(sideCfg)>;
          constexpr auto Size = kernels::SolverOf<decltype(sideCfg)>::FaceDerivativesSize;
          auto* derivatives = static_cast<SideReal*>(allocator_.allocateMemory(
              Size * sizeof(SideReal), Alignment, memory::Memkind::DeviceGlobalMemory));
          memory::memcopyTyped(derivatives,
                               static_cast<const SideReal*>(derivativesOf(face, side)),
                               Size,
                               memory::Memkind::DeviceGlobalMemory,
                               memory::Memkind::Standard);
          return derivatives;
        });
      }
    }
    synchronizeTo(initializer::AllocationPlace::Device);
    dr::sizeFaceScratchpads(faces_);
    faces_.allocateScratchPads();
    dr::recordFaceBatches(faces_, sides_);
  }

  /// Copies all of it to the place `place`.
  void synchronizeTo(initializer::AllocationPlace place) {
    auto& api = ::device::DeviceInstance::instance().api();
    faces_.synchronizeTo(place, api.getDefaultStream());
    sides_.synchronizeTo(place, api.getDefaultStream());
    api.syncDefaultStreamWithHost();
  }
#endif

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
  /// The part of imposeRead() for a friction law that imposes states.
  void imposeState(std::size_t face, std::size_t side) {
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

  Real<Cfg>* imposedState(std::size_t face, std::size_t side) {
    return side == 0 ? layer().template var<DynamicRupture::ImposedStatePlus>(Cfg())[face]
                     : layer().template var<DynamicRupture::ImposedStateMinus>(Cfg())[face];
  }

  Real<Cfg>* imposedTraction(std::size_t face) {
    return layer().template var<DynamicRupture::ImposedTraction>(Cfg())[face];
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
  initializer::model::FaultImpedance<model::MaterialOf<Cfg>> impedance_;
  memory::ManagedAllocator allocator_;
  DynamicRupture::Storage faces_;
  FaultSides::Storage sides_;
};

/// Checks that `values` are `expected`, a column per quantity.
inline void checkEqual(const Matrix& values, const Matrix& expected, double tolerance) {
  REQUIRE(values.rows() == expected.rows());
  REQUIRE(values.cols() == expected.cols());
  REQUIRE(values.allFinite());
  const double scale = std::max(1.0, expected.cwiseAbs().maxCoeff());
  for (Eigen::Index quantity = 0; quantity < values.cols(); ++quantity) {
    CAPTURE(quantity);
    CHECK((values.col(quantity) - expected.col(quantity)).cwiseAbs().maxCoeff() <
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

    const double tolerance = ofFace.isDouble && propertiesOf(other).isDouble ? 1e-11 : 1e-4;
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    faces.spoil();
    for (std::size_t face = 0; face < 2; ++face) {
      CAPTURE(face);
      boundary.interpolate(face);
      for (std::size_t point = 0; point < timePoints<Cfg>().size(); ++point) {
        CAPTURE(point);
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          const auto seen = [&](std::size_t side) {
            return faces.seen(face, side, faces.traceAt(face, side, timePoints<Cfg>()[point], sim));
          };
          if constexpr (FaultHandsTraction<Cfg>) {
            checkEqual(
                faces.load(face, point, sim), faces.riemannProblem(seen(0), seen(1)), tolerance);
          } else {
            for (std::size_t side = 0; side < 2; ++side) {
              CAPTURE(side);
              checkEqual(faces.interpolated(face, side, point, sim), seen(side), tolerance);
            }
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
    if (ofFace.handsTraction || ofSide.handsTraction) {
      return; // (see the next case)
    }
    const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-11 : 1e-4;
    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    faces.spoil();
    for (std::size_t face = 0; face < 2; ++face) {
      // the side in the other configuration
      const std::size_t side = face;
      CAPTURE(side);
      boundary.interpolate(face);
      faces.imposeRandom(face, side);
      boundary.impose(face);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        // the trace of the side in the quantities of a state, and what it is at the points
        const Matrix trace =
            inQuantities(faces.integrated(face, side, sim), ofSide.quantities, ofSide.quantities);
        const Matrix sideFunctions = functionsAt(ofSide.rule, ofSide.degree, side == 1);
        const auto atSide = [&](const Matrix& trace) -> Matrix {
          return sideFunctions * trace * ofSide.intoFault.transpose();
        };

        // the states as a whole, also of a velocity that is given as the change of it
        Matrix ofFriction = faces.imposed(face, side, sim);
        if (ofFace.velocityAsChange) {
          ofFriction = withVelocityOf(ofFriction, faces.read(face, side, sim), ofFace.quantities);
        }
        Matrix ofLift = faces.applied(face, sim);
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

TEST_CASE_TEMPLATE_DEFINE("A side in another configuration takes the traction of a fault" *
                              doctest::test_suite("dr"),
                          Cfg,
                          FaultConfigBoundaryHandsTraction) {
  using namespace faultconfigboundary;
  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    const auto ofSide = propertiesOf(other);
    if (!ofFace.handsTraction && !ofSide.handsTraction) {
      return; // (see the case before)
    }
    const double tolerance = ofFace.isDouble && ofSide.isDouble ? 1e-11 : 1e-4;
    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    faces.spoil();
    for (std::size_t face = 0; face < 2; ++face) {
      // the side in the other configuration
      const std::size_t side = face;
      CAPTURE(side);
      boundary.interpolate(face);
      faces.imposeRandom(face, side);
      boundary.impose(face);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        // the traction in the functions of the face, the closest one at its points, and at those of
        // the side
        const Matrix functions = functionsAt(ofFace.rule, ofFace.degree);
        const Matrix weighted = functions.transpose() * ofFace.rule.weights.asDiagonal();
        Matrix traction =
            functionsAt(ofSide.rule, ofSide.degree) * projection(ofFace.degree, ofSide.degree) *
            (weighted * functions).ldlt().solve(weighted * faces.tractionImposed(face, side, sim));

        // the trace of the side at its points: the first three columns are the traction, the next
        // three the velocity
        const Matrix trace =
            inQuantities(faces.integrated(face, side, sim), ofSide.quantities, ofSide.quantities);
        const auto atSide = [&](const Matrix& trace) -> Matrix {
          return functionsAt(ofSide.rule, ofSide.degree, side == 1) * trace *
                 ofSide.intoFault.transpose();
        };
        const auto solidAtSide = [&](const Matrix& trace) -> Matrix {
          return imposedOf(atSide(trace), ofSide.quantities);
        };
        // a wave out of the cell has the traction Z v at the minus side, and -Z v at the plus side,
        // with the impedance Z, which is symmetric; one into the cell has the other sign
        const Matrix impedance = (side == 0 ? -1.0 : 1.0) * faces.impedance(face);

        if (ofFace.degree < ofSide.degree) {
          // the wave out of the cell of what the face does not see
          const Matrix unseen =
              solidAtSide(trace - projection(ofFace.degree, ofSide.degree) *
                                      projection(ofSide.degree, ofFace.degree) * trace);
          const Matrix outgoing = 0.5 * (unseen.leftCols(3) + unseen.middleCols(3, 3) * impedance);
          CHECK(outgoing.cwiseAbs().maxCoeff() > 1e-3);
          traction += outgoing;
        }

        if (ofSide.handsTraction) {
          checkEqual(faces.handed(face, sim), ofTraction(traction, ofSide.quantities), tolerance);
          continue;
        }
        // the state of the side, changed by a wave into its cell
        Matrix expected = solidAtSide(trace);
        expected.middleCols(3, 3) -= (traction - expected.leftCols(3)) * impedance.inverse();
        expected.leftCols(3) = traction;
        Matrix applied = faces.applied(face, sim);
        if (ofSide.velocityAsChange) {
          applied = withVelocityOf(applied, atSide(trace), ofSide.quantities);
        }
        checkEqual(imposedOf(applied, ofSide.quantities), expected, 10 * tolerance);
      }
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryHandsTraction, DynamicRuptureConfigs);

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
      faces.imposeRead(face, side);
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
        if (ofSide.handsTraction) {
          // the traction, and nothing else
          const Matrix traction = imposedOf(expected, ofSide.quantities).leftCols(3);
          checkEqual(faces.handed(face, sim), ofTraction(traction, ofSide.quantities), tolerance);
        } else {
          checkEqual(imposedOf(faces.applied(face, sim), ofSide.quantities),
                     imposedOf(expected, ofSide.quantities),
                     tolerance);
        }
      }
    }
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryKeeps, DynamicRuptureConfigs);

#ifdef ACL_DEVICE
TEST_CASE_TEMPLATE_DEFINE(
    "On GPUs a fault reads and moves a side in another configuration as on the host" *
        doctest::test_suite("dr"),
    Cfg,
    FaultConfigBoundaryOnDevice) {
  using namespace faultconfigboundary;
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();

  const auto ofFace = propertiesOf(configIdOf<Cfg>());
  forEachOther<Cfg>([&](ConfigId other) {
    if (!dr::deviceFaultConvertible(configIdOf<Cfg>(), other)) {
      return;
    }
    const auto ofSide = propertiesOf(other);
    memory::ManagedAllocator allocator;
    GlobalDataStore globalData;
    for (const auto config : {configIdOf<Cfg>(), other}) {
      dispatchConfig(config, [&](auto cfg) {
        using OneCfg = decltype(cfg);
        initializer::GlobalDataInitializerOnDevice::init<OneCfg>(
            globalData.onDevice<OneCfg>(), allocator, memory::Memkind::DeviceGlobalMemory);
      });
    }

    FaultFaces<Cfg> faces(other);
    kernels::FaultConfigBoundary<Cfg> boundary(faces.layer(), faces.sides());
    boundary.setDeviceGlobalData(globalData);
    boundary.setStep(timePoints<Cfg>(), timeWeights<Cfg>(), Timestep);
    faces.imposeRandom(0, 0);
    faces.imposeRandom(1, 1);

    // what the friction law reads of the faces, or of their sides in the other configuration, and
    // what these sides get
    const auto results = [&] {
      std::vector<Matrix> values;
      for (std::size_t face = 0; face < 2; ++face) {
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
            if constexpr (FaultHandsTraction<Cfg>) {
              values.push_back(faces.load(face, point, sim));
            } else {
              values.push_back(faces.interpolated(face, face, point, sim));
            }
          }
          values.push_back(ofSide.handsTraction ? faces.handed(face, sim)
                                                : faces.applied(face, sim));
        }
      }
      return values;
    };

    faces.spoil();
    faces.toDevice();
    {
      auto& table = faces.layer().getConditionalTable();
      parallel::runtime::StreamRuntime runtime;
      boundary.interpolateBatched(table, runtime);
      kernels::writeTractionTraces<Cfg>(globalData.onDevice<Cfg>(), table, runtime);
      boundary.imposeBatched(table, runtime);
      runtime.wait();
    }
    faces.synchronizeTo(initializer::AllocationPlace::Host);
    const auto onDevice = results();

    faces.spoil();
    for (std::size_t face = 0; face < 2; ++face) {
      boundary.interpolate(face);
      faces.writeTractionTraces(face);
      boundary.impose(face);
    }
    const auto onHost = results();

    REQUIRE(onDevice.size() == onHost.size());
    for (std::size_t i = 0; i < onHost.size(); ++i) {
      CAPTURE(i);
      checkEqual(onDevice[i], onHost[i], ofFace.isDouble && ofSide.isDouble ? 1e-12 : 1e-4);
    }
  });

  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryOnDevice, DynamicRuptureConfigs);
#endif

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
      for (std::size_t cellSide = 0; cellSide < Cell::NumFaces; ++cellSide) {
        CAPTURE(cellSide);
        alignas(Alignment) FaceTraceT<SideCfg> trace{};
        writeFaceTrace<SideCfg>(dofs.data(), cellSide, trace.data());
        kernels::faultTraceOfDofs<Cfg>(other, cellSide, dofs.data(), converted.data());
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          checkEqual(traceOf<Cfg>(converted.data(), sim),
                     inFace(traceOf<SideCfg>(trace.data(), sim)),
                     tolerance);
        }
      }
    });
  });
}

TEST_CASE_TEMPLATE_APPLY(FaultConfigBoundaryOutputs, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_T_H_
