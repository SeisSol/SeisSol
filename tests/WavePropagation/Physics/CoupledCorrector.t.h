// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_

// The corrector of the faces of a companion or a damaged solid towards a medium of another kind
// (kernels::CoupledCorrector), against the volume form of the lift with the state at the face that
// the materials of both sides make of theirs (facecouplingtest::stateAtFace, which goes through the
// coordinates of the face): the traces of both sides read and rotated, the state at the points of
// the face and what it lifts, for every pair of configurations of the build that has such a face.
// A damaged solid on either side has a background stress in its trace, which the state is without.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/BasisFunction.h"
#include "FaceCorrector.t.h"
#include "FaceCoupling.t.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "MaterialBuilders.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Setup/BackgroundTrace.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/TraceConversion.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace coupledcorrectortest {

/// The scale of the flux of the face.
constexpr double FluxScale = 0.37;

/// The length of the interval that the traces of both sides integrate over.
constexpr double Interval = 0.75;

/// The quantities that the faces of a cell of the configuration `Cfg` lift into, with the ones of
/// the relaxation.
template <typename Cfg>
constexpr std::size_t Written = weightadjusted::Lifted<Cfg>::Quantities;

/// The normal flux through a face with the scaled outward normal `normal`, as the faces of a cell
/// of the configuration `Cfg` lift it: applied from the right to a state of the quantities of its
/// Riemann problem (riemannMedium), a row. That of a companion is without the material; a damaged
/// solid strains at the rate of the symmetric gradient of its velocity, and its traction moves its
/// density.
template <typename Cfg>
Eigen::MatrixXd normalFlux(const model::MaterialOf<Cfg>& material, const Eigen::Vector3d& normal) {
  using MaterialT = model::MaterialOf<Cfg>;
  if constexpr (model::CarriesBackgroundStress<MaterialT>) {
    // the components of a symmetric tensor in Voigt order
    constexpr std::array<std::array<Eigen::Index, 2>, 6> Components{
        {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
    constexpr Eigen::Index VelocityRead = Components.size();
    constexpr auto Strain = static_cast<Eigen::Index>(
        model::roleOffset(MaterialT::PrimaryGroups, model::FaceRole::Traction));
    constexpr auto Velocity = static_cast<Eigen::Index>(MaterialT::VelocityOffset);
    Eigen::MatrixXd flux = Eigen::MatrixXd::Zero(VelocityRead + Cell::Dim, Written<Cfg>);
    for (Eigen::Index component = 0; component < VelocityRead; ++component) {
      const auto [i, j] = Components[component];
      flux(component, Velocity + i) = normal(j) / material.rho;
      flux(component, Velocity + j) = normal(i) / material.rho;
      flux(VelocityRead + i, Strain + component) += normal(j) / 2;
      flux(VelocityRead + j, Strain + component) += normal(i) / 2;
    }
    return flux;
  } else {
    constexpr auto Read = model::RiemannQuantitiesOf<MaterialT>::NumQuantities;
    Eigen::MatrixXd flux = Eigen::MatrixXd::Zero(Read, Written<Cfg>);
    for (unsigned d = 0; d < Cell::Dim; ++d) {
      alignas(Alignment) std::array<Real<Cfg>, tensor::star<Cfg>::size(0)> star{};
      auto view = init::star<Cfg>::template view<0>::create(star.data());
      model::getTransposedUnweightedCoefficientMatrix<Cfg>(material, d, view);
      flux -= normal(d) * facecorrectortest::denseOf(view, Read, Written<Cfg>);
    }
    return flux;
  }
}

/// What the background stress of the damaged solid `material` is as a state of the quantities of
/// its Riemann problem, a row.
inline Eigen::RowVectorXd backgroundState(const model::DamageMaterial& material) {
  const auto stress = material.transportedBackground();
  Eigen::RowVectorXd state = Eigen::RowVectorXd::Zero(9);
  for (std::size_t component = 0; component < stress.size(); ++component) {
    state(static_cast<Eigen::Index>(component)) = stress[component];
  }
  return state;
}

/// What a face of a cell lifts of a state of the cell (`own`) and one of its neighbor
/// (`neighbor`), each applied from the right to the state, a row in the quantities of the Riemann
/// problem of either side (riemannMedium), and whatever the states are per unit of time
/// (`background`).
struct LiftedFlux {
  Eigen::MatrixXd own;
  Eigen::MatrixXd neighbor;
  Eigen::RowVectorXd background;
};

/// The one of a cell of the configuration `Cfg`: the normal flux of the state at the face, less the
/// one of the cell as far as its volume term has that already: all of it, or where a cell may be
/// curved that of the velocity alone, or nothing in a damaged solid. The state at the face is the
/// one of what both sides carry without the background stress of a damaged one, which goes back on
/// top in the damaged cell.
template <typename Cfg, typename NeighborT>
LiftedFlux liftedFlux(const model::MaterialOf<Cfg>& own,
                      const NeighborT& neighbor,
                      const facecouplingtest::Face& face) {
  using MaterialT = model::MaterialOf<Cfg>;
  const auto& medium = riemannMedium(own);
  const auto& neighborMedium = riemannMedium(neighbor);
  using Medium = std::remove_cvref_t<decltype(medium)>;
  using NeighborMedium = std::remove_cvref_t<decltype(neighborMedium)>;
  constexpr auto OwnQuantities = model::RiemannQuantitiesOf<Medium>::NumQuantities;
  constexpr auto NeighborQuantities = model::RiemannQuantitiesOf<NeighborMedium>::NumQuantities;
  const Eigen::MatrixXd flux = normalFlux<Cfg>(own, FluxScale * face.n());
  const auto fluxAtFace = [&](const Eigen::VectorXd& ownState,
                              const Eigen::VectorXd& neighborState) -> Eigen::RowVectorXd {
    return facecouplingtest::stateAtFace(medium, neighborMedium, face, ownState, neighborState)
               .transpose() *
           flux;
  };

  LiftedFlux lifted{.own = Eigen::MatrixXd::Zero(OwnQuantities, Written<Cfg>),
                    .neighbor = Eigen::MatrixXd::Zero(NeighborQuantities, Written<Cfg>),
                    .background = Eigen::RowVectorXd::Zero(Written<Cfg>)};
  const Eigen::VectorXd noState = Eigen::VectorXd::Zero(OwnQuantities);
  const Eigen::VectorXd noNeighborState = Eigen::VectorXd::Zero(NeighborQuantities);
  for (std::size_t q = 0; q < OwnQuantities; ++q) {
    lifted.own.row(q) = fluxAtFace(Eigen::VectorXd::Unit(OwnQuantities, q), noNeighborState);
    if constexpr (!model::CarriesBackgroundStress<MaterialT>) {
      for (std::size_t column = 0; column < Written<Cfg>; ++column) {
        if (!Curvilinear<Cfg> || !isVelocity<Medium>(column)) {
          lifted.own(q, column) -= flux(q, column);
        }
      }
    }
  }
  for (std::size_t q = 0; q < NeighborQuantities; ++q) {
    lifted.neighbor.row(q) = fluxAtFace(noState, Eigen::VectorXd::Unit(NeighborQuantities, q));
  }
  if constexpr (model::CarriesBackgroundStress<MaterialT>) {
    lifted.background = backgroundState(own) * (flux - lifted.own);
  } else if constexpr (model::CarriesBackgroundStress<NeighborT>) {
    lifted.background = -backgroundState(neighbor) * lifted.neighbor;
  }
  return lifted;
}

/// What a damaged solid of the material `material` has at rest on a face with the scaled outward
/// normal `normal`, in the interface variables at each point (InterfaceFace::Background): its
/// traction, and no velocity.
template <typename Cfg>
initializer::InterfaceFace<Cfg>::Background uniformBackground(const model::DamageMaterial& material,
                                                              const Eigen::Vector3d& normal) {
  Eigen::Matrix<double, 6, 1> variables = Eigen::Matrix<double, 6, 1>::Zero();
  variables.head<3>() =
      facecouplingtest::stressTensor(backgroundState(material).transpose()) * normal;
  typename initializer::InterfaceFace<Cfg>::Background background;
  background.fill(variables);
  return background;
}

/// The trace that a cell writes on its face `side` of a field, a quantity after the other: read off
/// the kernel that writes it, as a matrix from the modes of the cell to those of the face.
template <typename Cfg>
Eigen::MatrixXd writtenTrace(std::size_t side) {
  using real = Real<Cfg>;
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Basis = tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg>];
  Eigen::MatrixXd matrix(Modes, Basis);
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    auto viewI = init::I<Cfg>::view::create(dofs.data());
    multisim::multisimWrap<Cfg>(viewI, 0, mode, 0) = 1;
    alignas(Alignment) FaceTraceT<Cfg> trace{};
    writeFaceTrace<Cfg>(dofs.data(), side, trace.data());
    auto viewTrace = init::faceTrace<Cfg>::view::create(trace.data());
    for (std::size_t row = 0; row < Modes; ++row) {
      matrix(row, mode) = multisim::multisimWrap<Cfg>(viewTrace, 0, row, 0);
    }
  }
  return matrix;
}

template <typename Cfg, typename NeighborCfg>
void checkCorrector() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using NeighborMaterial = model::MaterialOf<NeighborCfg>;
  using FaceFlux = initializer::InterfaceFace<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
  constexpr std::size_t Basis = tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Transported = tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
  // the trace of the neighbor: in the quantities of the canonical form of its family, or in those
  // of the cell
  constexpr std::size_t NeighborColumns =
      tensor::coupledTrace<Cfg>::Shape[Family][multisim::BasisDim<Cfg> + 1];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261224);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const facecorrectortest::VolumeForm<Cfg> volume;
  kernels::CoupledCorrectorT<Cfg> corrector{};
  corrector.bindGlobals(seissol::Pool<Cfg>::host());

  // the function that is one, in the modes of the cell
  Eigen::VectorXd one(Basis);
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    one(static_cast<Eigen::Index>(mode)) = basis_function::constantCoefficient(mode);
  }

  // the columns of `field`, all that a cell of the material `MaterialT` transports, that its
  // Riemann problem has, `count` of them
  const auto read = []<typename MaterialT>(const MaterialT& /*material*/,
                                           const Eigen::MatrixXd& field,
                                           Eigen::Index count) -> Eigen::MatrixXd {
    Eigen::MatrixXd columns(field.rows(), count);
    for (Eigen::Index quantity = 0; quantity < count; ++quantity) {
      columns.col(quantity) = field.col(static_cast<Eigen::Index>(
          transportedQuantity<MaterialT>(static_cast<std::size_t>(quantity))));
    }
    return columns;
  };

  const auto face = facecouplingtest::generalFace();
  for (std::size_t sample = 0; sample < 2; ++sample) {
    const auto own = coefficients::configuredMaterial<Material>(rng);
    const auto neighbor = coefficients::configuredMaterial<NeighborMaterial>(rng);
    const auto flux = liftedFlux<Cfg>(own, neighbor, face);
    REQUIRE(static_cast<std::size_t>(flux.neighbor.rows()) <= NeighborColumns);

    std::array<Material, FluxFaceNodes<Cfg>> ownAtFace{};
    std::array<NeighborMaterial, FluxFaceNodes<Cfg>> neighborAtFace{};
    ownAtFace.fill(own);
    neighborAtFace.fill(neighbor);
    const auto background = [&]() -> typename FaceFlux::Background {
      if constexpr (model::CarriesBackgroundStress<Material>) {
        return uniformBackground<Cfg>(own, FluxScale * face.n());
      } else if constexpr (model::CarriesBackgroundStress<NeighborMaterial>) {
        return uniformBackground<Cfg>(neighbor, FluxScale * face.n());
      } else {
        return {};
      }
    }();
    alignas(Alignment) std::array<real, kernels::CouplingLayout<Cfg>::size(Family)> coupling{};
    FaceFlux::template setCoupled<NeighborCfg>(
        FaceFlux::straightNormals(face.normal, FluxScale),
        ownAtFace,
        neighborAtFace,
        facecouplingtest::regionConductance(riemannMedium(own), riemannMedium(neighbor)),
        own.rho,
        background,
        coupling.data());

    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    std::ranges::generate(dofs, [&] { return static_cast<real>(gauss(rng)); });

    // the neighbor as a cell of the order and the basis of this one, which its trace comes in
    // (ConfigBoundary), here on its face 0
    std::array<Eigen::MatrixXd, Cfg::NumSimulations> fieldAcross;
    for (auto& field : fieldAcross) {
      field = Eigen::MatrixXd::NullaryExpr(Basis, NeighborColumns, [&] { return gauss(rng); });
    }
    alignas(Alignment) std::array<real, tensor::coupledTrace<Cfg>::size(Family)> across{};
    auto viewAcross = init::coupledTrace<Cfg>::template view<Family>::create(across.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const Eigen::MatrixXd trace = writtenTrace<Cfg>(0) * fieldAcross[simulation];
      for (std::size_t mode = 0; mode < Modes; ++mode) {
        for (Eigen::Index quantity = 0; quantity < trace.cols(); ++quantity) {
          multisim::multisimWrap<Cfg>(viewAcross, simulation, mode, quantity) =
              static_cast<real>(trace(static_cast<Eigen::Index>(mode), quantity));
        }
      }
    }

    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      alignas(Alignment) FaceTraceT<Cfg> trace{};
      writeFaceTrace<Cfg>(dofs.data(), side, trace.data());
      alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};
      corrector.apply(side,
                      Family,
                      trace.data(),
                      across.data(),
                      coupling.data(),
                      Interval,
                      liftTarget<Cfg>(update.data()));

      for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
        const auto field = facecorrectortest::fieldOf<Cfg>(
            init::I<Cfg>::view::create(dofs.data()), simulation, Transported);
        const Eigen::MatrixXd expected =
            volume.rDivM[side] *
            (volume.fMrT[side] *
                 (read(own, field, flux.own.rows()) * flux.own + Interval * one * flux.background) +
             volume.neighborRead * volume.fMrT[0] *
                 read(neighbor, fieldAcross[simulation], flux.neighbor.rows()) * flux.neighbor);
        const auto got =
            weightadjusted::fieldOf<Cfg>(Lifted::Init::view::create(update.data()), simulation);
        facecorrectortest::requireUpdate<Cfg>(got, expected);
      }
    }
  }
}

/// What a difference in each column of `field`, a field of a cell, is measured against: the
/// largest value there, or in one of zeros the smallest one of the other columns, as the
/// quantities of a medium differ by the orders of magnitude of its material.
inline std::vector<double> columnScales(const Eigen::MatrixXd& field) {
  std::vector<double> scales;
  double smallest = std::numeric_limits<double>::infinity();
  for (Eigen::Index column = 0; column < field.cols(); ++column) {
    scales.push_back(field.col(column).cwiseAbs().maxCoeff());
    if (scales.back() > 0) {
      smallest = std::min(smallest, scales.back());
    }
  }
  REQUIRE(std::isfinite(smallest));
  for (auto& scale : scales) {
    scale = scale > 0 ? scale : smallest;
  }
  return scales;
}

/// As long as nothing moves, a face between a damaged solid, whose background stress varies inside
/// its cells, and another medium gives the damaged cell the flux of its own background, which its
/// volume term has as well, and a companion on the other side nothing. What the setup takes for
/// that background is what the damaged cell writes on the face (InterfaceFace::backgroundOf).
template <typename Cfg, typename NeighborCfg>
void checkRest() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using NeighborMaterial = model::MaterialOf<NeighborCfg>;
  using FaceFlux = initializer::InterfaceFace<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
  constexpr bool DamagedCell = model::CarriesBackgroundStress<Material>;
  using DamagedCfg = std::conditional_t<DamagedCell, Cfg, NeighborCfg>;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261225);
  const auto own = coefficients::configuredMaterial<Material>(rng);
  const auto neighbor = coefficients::configuredMaterial<NeighborMaterial>(rng);
  std::array<Material, FluxFaceNodes<Cfg>> ownAtFace{};
  std::array<NeighborMaterial, FluxFaceNodes<Cfg>> neighborAtFace{};
  ownAtFace.fill(own);
  neighborAtFace.fill(neighbor);
  const auto stressAt = [&](std::size_t node) {
    std::array<double, 6> stress{};
    if constexpr (DamagedCell) {
      stress = own.transportedBackground();
    } else {
      stress = neighbor.transportedBackground();
    }
    for (std::size_t component = 0; component < stress.size(); ++component) {
      stress[component] *= 1 + 0.3 * std::sin(1.7 * static_cast<double>(node) +
                                              0.9 * static_cast<double>(component));
    }
    return stress;
  };

  const auto face = facecouplingtest::generalFace();
  auto normals = FaceFlux::straightNormals(face.normal, FluxScale);
  if (!DamagedCell) {
    // the companion lifts nothing on a curved face either
    for (std::size_t node = 0; node < normals.size(); ++node) {
      const auto angle = static_cast<double>(node);
      normals[node] += 0.1 * FluxScale * Eigen::Vector3d(std::sin(angle), std::cos(angle), 0.5);
    }
  }

  kernels::CoupledCorrectorT<Cfg> corrector{};
  corrector.bindGlobals(seissol::Pool<Cfg>::host());
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    CAPTURE(side);
    // what the damaged cell writes on its side of the face, per unit of time and over the interval
    const std::size_t damagedSide = DamagedCell ? side : (side + 1) % Cell::NumFaces;
    alignas(Alignment) FaceTraceT<DamagedCfg> rest{};
    initializer::backgroundTrace<DamagedCfg>(stressAt, damagedSide, rest.data());
    alignas(Alignment) std::array<real, kernels::CouplingLayout<Cfg>::size(Family)> coupling{};
    FaceFlux::template setCoupled<NeighborCfg>(
        normals,
        ownAtFace,
        neighborAtFace,
        facecouplingtest::regionConductance(riemannMedium(own), riemannMedium(neighbor)),
        own.rho,
        FaceFlux::template backgroundOf<DamagedCfg>(rest.data(), normals),
        coupling.data());

    for (auto& value : rest) {
      value *= static_cast<Real<DamagedCfg>>(Interval);
    }
    alignas(Alignment) FaceTraceT<Cfg> trace{};
    alignas(Alignment) std::array<real, kernels::neighborTraceSize<Cfg>()> across{};
    if constexpr (DamagedCell) {
      trace = rest;
    } else {
      kernels::convertNeighborTrace<Cfg, NeighborCfg>(
          rest.data(), across.data(), nullptr, Interval);
    }
    // over an interval of no length, the face leaves the background in the traces
    const auto lift = [&](double interval) -> Eigen::MatrixXd {
      alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};
      corrector.apply(side,
                      Family,
                      trace.data(),
                      across.data(),
                      coupling.data(),
                      interval,
                      liftTarget<Cfg>(update.data()));
      return weightadjusted::fieldOf<Cfg>(Lifted::Init::view::create(update.data()), 0);
    };
    const auto got = lift(Interval);
    const auto scales = columnScales(lift(0));

    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(got.rows(), got.cols());
    if constexpr (DamagedCell) {
      // the background as the cell transports it
      alignas(Alignment) std::array<real, tensor::backgroundNodal<Cfg>::size()> nodal{};
      auto view = init::backgroundNodal<Cfg>::view::create(nodal.data());
      for (std::size_t node = 0; node < view.shape(0); ++node) {
        const auto stress = stressAt(node);
        for (std::size_t component = 0; component < stress.size(); ++component) {
          view(node, component) = static_cast<real>(stress[component]);
        }
      }
      alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> transported{};
      kernel::backgroundTransport<Cfg> krnl{};
      krnl.bindGlobals(seissol::Pool<Cfg>::host());
      krnl.backgroundNodal = nodal.data();
      krnl.I = transported.data();
      krnl.execute();

      const auto field =
          facecorrectortest::fieldOf<Cfg>(init::I<Cfg>::view::create(transported.data()),
                                          0,
                                          tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg> + 1]);
      const Eigen::MatrixXd flux = normalFlux<Cfg>(own, FluxScale * face.n());
      const facecorrectortest::VolumeForm<Cfg> volume;
      for (Eigen::Index quantity = 0; quantity < flux.rows(); ++quantity) {
        const auto column = static_cast<Eigen::Index>(
            transportedQuantity<Material>(static_cast<std::size_t>(quantity)));
        expected += Interval * volume.rDivM[side] * volume.fMrT[side] * field.col(column) *
                    flux.row(quantity);
      }
    }

    constexpr double Tolerance =
        std::is_same_v<real, float> || std::is_same_v<Real<DamagedCfg>, float> ? 1e-4 : 1e-10;
    for (Eigen::Index column = 0; column < got.cols(); ++column) {
      CAPTURE(column);
      REQUIRE((got.col(column) - expected.col(column)).cwiseAbs().maxCoeff() <=
              Tolerance * scales[static_cast<std::size_t>(column)]);
    }
  }
}

} // namespace coupledcorrectortest

TEST_CASE("The corrector of a face towards a medium of another kind lifts the state at the face" *
          doctest::test_suite("model")) {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg>) {
        const auto cell = configName(configValue(configIdOf<Cfg>()));
        const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
        CAPTURE(cell);
        CAPTURE(neighbor);
        coupledcorrectortest::checkCorrector<Cfg, NeighborCfg>();
      }
    });
  });
}

TEST_CASE("A face between a damaged solid at rest and another medium moves neither of them" *
          doctest::test_suite("model")) {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg> &&
                    (model::CarriesBackgroundStress<model::MaterialOf<Cfg>> ||
                     model::CarriesBackgroundStress<model::MaterialOf<NeighborCfg>>)) {
        const auto cell = configName(configValue(configIdOf<Cfg>()));
        const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
        CAPTURE(cell);
        CAPTURE(neighbor);
        coupledcorrectortest::checkRest<Cfg, NeighborCfg>();
      }
    });
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_
