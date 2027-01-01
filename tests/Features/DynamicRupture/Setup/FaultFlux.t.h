// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_T_H_

// The lift of a fault face takes the imposed state of a side, given in the coordinates of the
// face, into the side's cell. Three things are checked here: that the matrix a face keeps per side
// is the flux of the fault normal, whatever the orientation of the face and whatever the material;
// that where a face carries the lift per point, every point lifts with the material there, just as
// that matrix does for the material of the point -- and, where the face may be curved, with the
// rotation and the scale of the point; and that the side of a weight-adjusted cell, which lifts
// without material, lifts what the side of a plain one does once the weight is applied.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultFlux.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/MaterialBuilders.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/WeightApplication.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/MaterialOperators.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace faultflux {

/// A random right-handed orthonormal frame: the fault normal and the two tangents.
struct Frame {
  CoordinateT normal;
  CoordinateT tangent1;
  CoordinateT tangent2;
};

inline Frame randomFrame(std::mt19937& rng) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::Matrix3d noise;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      noise(i, j) = gauss(rng);
    }
  }
  Eigen::Matrix3d frame = Eigen::HouseholderQR<Eigen::Matrix3d>(noise).householderQ();
  if (frame.determinant() < 0) {
    frame.col(2) *= -1.0;
  }
  return Frame{.normal = {frame(0, 0), frame(1, 0), frame(2, 0)},
               .tangent1 = {frame(0, 1), frame(1, 1), frame(2, 1)},
               .tangent2 = {frame(0, 2), frame(1, 2), frame(2, 2)}};
}

/// The entries a view stores, as a dense matrix.
template <typename ViewT>
Eigen::MatrixXd denseOf(const ViewT& view, std::size_t rows, std::size_t columns) {
  Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(rows, columns);
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t column = 0; column < columns; ++column) {
      if (view.isInRange(row, column)) {
        dense(row, column) = view(row, column);
      }
    }
  }
  return dense;
}

/// The rotation of a face of the configuration `Cfg` with the frame `frame`: T, which takes
/// quantities in the coordinates of the face back to global ones.
template <typename Cfg>
std::array<Real<Cfg>, tensor::T<Cfg>::size()> rotationOf(const Frame& frame) {
  alignas(Alignment) std::array<Real<Cfg>, tensor::T<Cfg>::size()> matT{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::Tinv<Cfg>::size()> matTinv{};
  auto viewT = init::T<Cfg>::view::create(matT.data());
  auto viewTinv = init::Tinv<Cfg>::view::create(matTinv.data());
  seissol::model::getFaceRotationMatrix<Cfg>(
      frame.normal, frame.tangent1, frame.tangent2, viewT, viewTinv);
  return matT;
}

/// The matrix of one side, formed by what a build that keeps one per side runs.
template <typename Cfg, typename MaterialT>
Eigen::MatrixXd matrixForm(const MaterialT& material,
                           const std::array<double, 36>& bond,
                           const Real<Cfg>* matT,
                           double fluxScale) {
  alignas(Alignment) std::array<Real<Cfg>, tensor::fluxSolver<Cfg>::size()> fluxSolver{};
  seissol::initializer::setMatrixFaultFlux<Cfg>(fluxSolver.data(), matT, fluxScale, material, bond);
  return denseOf(init::fluxSolver<Cfg>::view::create(fluxSolver.data()),
                 tensor::fluxSolver<Cfg>::Shape[0],
                 tensor::fluxSolver<Cfg>::Shape[1]);
}

/// The lift is the coefficient matrix of the normal direction, in global coordinates, applied to
/// the imposed state turned back into them: T A' = (n_x A + n_y B + n_z C) T, with A' the matrix
/// of the first direction of the material seen in face coordinates. Checked on the matrix the
/// setup folds; a material taken in the wrong coordinates -- which an isotropic one cannot show
/// -- fails it.
template <typename Cfg>
void liftIsNormalFlux() {
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Rows = tensor::fluxSolver<Cfg>::Shape[0];
  constexpr std::size_t Columns = tensor::fluxSolver<Cfg>::Shape[1];
  // the coefficient matrices are written whole, with the memory variables of a solver that keeps
  // them in its field; the lift reads the block of the quantities of the face
  constexpr std::size_t Full =
      std::max({Rows, Columns, static_cast<std::size_t>(Material::NumQuantities)});

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260928);
  std::uniform_real_distribution<double> positive(0.4, 2.5);

  for (std::size_t sample = 0; sample < 8; ++sample) {
    const auto material = coefficients::configuredMaterial<Material>(rng);
    const auto frame = randomFrame(rng);

    alignas(Alignment) auto matT = rotationOf<Cfg>(frame);
    std::array<double, 36> bond{};
    seissol::model::getBondMatrix(frame.normal, frame.tangent1, frame.tangent2, bond);

    const double fluxScale = -0.37 * positive(rng);
    const Eigen::MatrixXd lift = matrixForm<Cfg>(material, bond, matT.data(), fluxScale);

    // the coefficient matrices of the three global directions, transposed as SeisSol keeps them
    std::array<Eigen::MatrixXd, 3> transposed{};
    for (unsigned dim = 0; dim < 3; ++dim) {
      Eigen::MatrixXd full = Eigen::MatrixXd::Zero(Full, Full);
      seissol::model::getTransposedCoefficientMatrix<Cfg>(material, dim, full);
      transposed[dim] = full.topLeftCorner(Rows, Columns);
    }
    const Eigen::MatrixXd rotation =
        denseOf(init::T<Cfg>::view::create(matT.data()), Columns, Columns)
            .topLeftCorner(Rows, Rows);

    // lift(q, p) is what face quantity q gives global quantity p; `magnitude` adds up the size of
    // the terms each entry of it is a sum of
    Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(Rows, Columns);
    Eigen::MatrixXd magnitude = Eigen::MatrixXd::Zero(Rows, Columns);
    for (std::size_t dim = 0; dim < 3; ++dim) {
      const double weight = fluxScale * frame.normal[dim];
      expected += weight * (transposed[dim].transpose() * rotation).transpose();
      magnitude += std::abs(weight) *
                   (transposed[dim].cwiseAbs().transpose() * rotation.cwiseAbs()).transpose();
    }

    // The entries are orders of magnitude apart -- a face stress enters the velocities with the
    // inverse density, a face velocity the stresses with the moduli and the memory variables with
    // a weight of one -- so every entry is measured against the size of the terms of its row
    // within the quantity group of its column, and a small entry is not hidden behind a large
    // one. The terms rather than the entries, since a row may cancel to zero exactly in one form
    // and to roundoff in the other; an entry without any terms has to vanish exactly.
    std::array<std::size_t, Columns> groupOf{};
    std::size_t groups = 0;
    std::size_t covered = 0;
    for (const auto& group : Material::template RotationGroups<kernels::SolverOf<Cfg>>) {
      for (std::size_t i = 0; i < group.extent() && covered < Columns; ++i) {
        groupOf[covered++] = groups;
      }
      ++groups;
    }
    REQUIRE(covered == Columns);

    constexpr double Tolerance = std::is_same_v<Real<Cfg>, double> ? 1e-10 : 1e-4;
    for (std::size_t row = 0; row < Rows; ++row) {
      std::vector<double> scaleOfGroup(groups, 0.0);
      for (std::size_t column = 0; column < Columns; ++column) {
        scaleOfGroup[groupOf[column]] =
            std::max(scaleOfGroup[groupOf[column]], magnitude(row, column));
      }
      for (std::size_t column = 0; column < Columns; ++column) {
        const double scale = scaleOfGroup[groupOf[column]];
        if (scale == 0.0) {
          REQUIRE(lift(row, column) == expected(row, column));
        } else {
          REQUIRE(lift(row, column) ==
                  doctest::Approx(expected(row, column)).epsilon(Tolerance).scale(scale));
        }
      }
    }
  }
}

/// The rotation a face of the configuration `Cfg` stores (see kernels::FaultFluxLayout): the one
/// of the face, or, where the face may be curved, the one of every point.
template <typename Cfg>
std::array<Real<Cfg>, kernels::FaultFluxLayout<Cfg>::RotationSize>
    storedRotation(std::vector<std::array<Real<Cfg>, tensor::T<Cfg>::size()>>& matT) {
  std::array<Real<Cfg>, kernels::FaultFluxLayout<Cfg>::RotationSize> rotation{};
  if constexpr (Curvilinear<Cfg>) {
    init::TPoints<Cfg>::view::create(rotation.data()).forall([&](const auto* entry, auto& value) {
      value = init::T<Cfg>::view::create(matT[entry[0]].data())(entry[1], entry[2]);
    });
  } else {
    std::copy(matT[0].begin(), matT[0].end(), rotation.begin());
  }
  return rotation;
}

/// Lifts `imposed` into `target` with what a face of the configuration `Cfg` stores for a side,
/// `stored`, as the neighbour integral of the cell of that side does.
template <typename Cfg>
void lift(const Real<Cfg>* stored,
          const Real<Cfg>* imposed,
          Real<Cfg>* target,
          unsigned side,
          unsigned relation) {
  dynamicRupture::kernel::nodalFlux<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  kernels::bindOperands<Cfg>(krnl,
                             liftTarget<Cfg>(target),
                             kernels::operand<tensor::QInterpolated>(imposed),
                             kernels::laidOutAs<kernels::FaultFluxLayout<Cfg>>(stored));
  krnl.execute(side, relation);
}

/// Where the face carries the lift per point (NodalFaultFlux), every point lifts with the material
/// there, as the matrix form does for the material of that point.
template <typename Cfg>
void pointwiseAgainstMatrix() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t Basis = Lifted::Basis;
  constexpr std::size_t Points = dr::misc::NumBoundaryGaussPoints<Cfg>;
  constexpr std::size_t Quantities = tensor::QInterpolated<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
  constexpr std::size_t Written = tensor::fluxSolver<Cfg>::Shape[1];
  constexpr std::size_t Simulations = Cfg::NumSimulations;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260929);
  std::uniform_real_distribution<double> positive(0.4, 2.5);

  for (std::size_t sample = 0; sample < 4; ++sample) {
    const auto cell = coefficients::configuredMaterial<Material>(rng);
    const auto frame = randomFrame(rng);

    // Where the face may be curved, every point has a frame -- which turns the material into its
    // coordinates as well -- and a scale of its own.
    std::vector<std::array<real, tensor::T<Cfg>::size()>> matT(Points);
    std::array<double, Points> fluxScale{};
    seissol::initializer::FaultBondMatrices<Cfg> bond{};
    for (std::size_t point = 0; point < Points; ++point) {
      const auto frameOfPoint = Curvilinear<Cfg> && point > 0 ? randomFrame(rng) : frame;
      matT[point] = rotationOf<Cfg>(frameOfPoint);
      fluxScale[point] = Curvilinear<Cfg> || point == 0 ? -0.37 * positive(rng) : fluxScale[0];
      if (point < bond.matrices.size()) {
        seissol::model::getBondMatrix(frameOfPoint.normal,
                                      frameOfPoint.tangent1,
                                      frameOfPoint.tangent2,
                                      bond.matrices[point]);
      }
    }
    alignas(Alignment) const auto rotation = storedRotation<Cfg>(matT);

    // A material of its own at every point, set up the way the fault sets up the material at
    // its points: default constructed, with only the fields the material declares taken from
    // the samples, the same for every fused simulation, and the padding given the material of
    // the cell. What is derived rather than sampled -- the relaxation frequencies -- is left at
    // its default there, so a lift that took it from a point instead of the cell would show.
    // The reference of a point is the matrix form of the material that point stands for: the
    // cell's, with the sampled fields of the point.
    std::array<Material, dr::ImpedancePoints<Cfg>> atPoints{};
    std::vector<Eigen::MatrixXd> lifts(Points);
    for (std::size_t point = 0; point < Points; ++point) {
      const auto drawn = coefficients::configuredMaterial<Material>(rng);
      Material sampled{};
      Material reference = cell;
      for (const auto& [name, member] : Material::ParameterMap) {
        sampled.*member = drawn.*member;
        reference.*member = drawn.*member;
      }
      for (std::size_t simulation = 0; simulation < Simulations; ++simulation) {
        atPoints[point * Simulations + simulation] = sampled;
      }
      // the kernel of the matrix form takes its operands aligned
      alignas(Alignment) const std::array<real, tensor::T<Cfg>::size()> matTOfPoint = matT[point];
      lifts[point] =
          matrixForm<Cfg>(reference, bond.at(point), matTOfPoint.data(), fluxScale[point]);
    }
    for (std::size_t point = Points * Simulations; point < atPoints.size(); ++point) {
      atPoints[point] = cell;
    }

    alignas(Alignment) std::array<real, kernels::FaultFluxLayout<Cfg>::Size> pointwise{};
    seissol::initializer::setPointwiseFaultFlux<Cfg>(
        pointwise.data(), rotation.data(), fluxScale, atPoints, cell, bond);

    alignas(Alignment) std::array<real, tensor::QInterpolated<Cfg>::size()> imposed{};
    weightadjusted::fillRandom(imposed, rng);

    const auto checkSide = [&](auto sideTag, auto relationTag) {
      constexpr unsigned Side = decltype(sideTag)::value;
      constexpr unsigned Relation = decltype(relationTag)::value;

      alignas(Alignment) std::array<real, Lifted::Tensor::size()> dofs{};
      lift<Cfg>(pointwise.data(), imposed.data(), dofs.data(), Side, Relation);

      // a build that bundles simulations stores the global matrices the other way round
      constexpr auto Index = tensor::V3mTo2nTWDivM<Cfg>::index(Side, Relation);
      // the view only reads, but takes its data mutable
      // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
      const auto viewLift = init::V3mTo2nTWDivM<Cfg>::template view<Side, Relation>::create(
          const_cast<real*>(init::V3mTo2nTWDivM<Cfg>::Values[Index]));
      const Eigen::MatrixXd project =
          Simulations > 1 ? Eigen::MatrixXd(denseOf(viewLift, Points, Basis).transpose())
                          : denseOf(viewLift, Basis, Points);

      auto viewImposed = init::QInterpolated<Cfg>::view::create(imposed.data());
      auto viewDofs = Lifted::Init::view::create(dofs.data());
      // the material is shared by the simulations a build bundles, the state is not
      for (std::size_t simulation = 0; simulation < Simulations; ++simulation) {
        auto stateOfSim = multisim::simtensor<Cfg>(viewImposed, simulation);
        auto dofsOfSim = multisim::simtensor<Cfg>(viewDofs, simulation);

        // the lift of every point applied to the state there, projected into the cell; and
        // the size of the terms that adds up
        Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(Basis, Written);
        Eigen::MatrixXd magnitude = Eigen::MatrixXd::Zero(Basis, Written);
        for (std::size_t point = 0; point < Points; ++point) {
          Eigen::RowVectorXd state = Eigen::RowVectorXd::Zero(Quantities);
          for (std::size_t quantity = 0; quantity < Quantities; ++quantity) {
            state(quantity) = stateOfSim(point, quantity);
          }
          expected += project.col(point) * (state * lifts[point]);
          magnitude += project.col(point).cwiseAbs() * (state.cwiseAbs() * lifts[point].cwiseAbs());
        }

        // every quantity against its own size, as in the matrix check above
        constexpr double Tolerance = std::is_same_v<real, double> ? 1e-10 : 1e-4;
        for (std::size_t column = 0; column < Written; ++column) {
          const double scale = magnitude.col(column).maxCoeff();
          for (std::size_t row = 0; row < Basis; ++row) {
            if (scale == 0.0) {
              REQUIRE(dofsOfSim(row, column) == expected(row, column));
            } else {
              REQUIRE(dofsOfSim(row, column) ==
                      doctest::Approx(expected(row, column)).epsilon(Tolerance).scale(scale));
            }
          }
        }
      }
    };
    const auto forRelations = [&](auto sideTag) {
      checkSide(sideTag, std::integral_constant<unsigned, 0>{});
      checkSide(sideTag, std::integral_constant<unsigned, 1>{});
    };
    forRelations(std::integral_constant<unsigned, 0>{});
    forRelations(std::integral_constant<unsigned, 1>{});
    forRelations(std::integral_constant<unsigned, 2>{});
    forRelations(std::integral_constant<unsigned, 3>{});
  }
}

/// The same for the side of a weight-adjusted cell (see WeightAdjustable): it lifts the imposed
/// state without material, and with the weight applied that is the lift with the material.
template <typename Cfg>
void weightAdjustedSameWhereConstant() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Points = dr::misc::NumBoundaryGaussPoints<Cfg>;
  constexpr std::size_t Size = weightadjusted::Lifted<Cfg>::Tensor::size();

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261018);
  std::uniform_real_distribution<double> positive(0.4, 2.5);

  for (std::size_t sample = 0; sample < 3; ++sample) {
    const auto material = coefficients::configuredMaterial<Material>(rng);
    const auto frame = randomFrame(rng);
    std::vector<std::array<real, tensor::T<Cfg>::size()>> matT(Points, rotationOf<Cfg>(frame));
    seissol::initializer::FaultBondMatrices<Cfg> bond{};
    for (auto& matrix : bond.matrices) {
      seissol::model::getBondMatrix(frame.normal, frame.tangent1, frame.tangent2, matrix);
    }
    // the rotation the face stores: the one of the face, at every point where it may be curved
    alignas(Alignment) const auto rotation = storedRotation<Cfg>(matT);

    std::array<double, Points> fluxScale{};
    fluxScale.fill(-0.37 * positive(rng));
    // where a cell may be curved, the side of a weight-adjusted cell lifts with the surface
    // Jacobian alone, and its weight carries the 1 / J of the scale (see
    // initializer::CurvedCell::setWeightScale)
    const double determinant = Curvilinear<Cfg> ? positive(rng) : 1.0;
    std::array<double, Points> adjustedScale{};
    for (std::size_t point = 0; point < Points; ++point) {
      adjustedScale[point] = fluxScale[point] * determinant;
    }
    std::array<Material, dr::ImpedancePoints<Cfg>> atPoints{};
    atPoints.fill(material);

    alignas(Alignment) std::array<real, kernels::FaultFluxLayout<Cfg>::Size> plainLift{};
    alignas(Alignment) std::array<real, kernels::FaultFluxLayout<Cfg>::Size> adjustedLift{};
    seissol::initializer::setPointwiseFaultFlux<Cfg>(
        plainLift.data(), rotation.data(), fluxScale, atPoints, material, bond, false);
    seissol::initializer::setPointwiseFaultFlux<Cfg>(
        adjustedLift.data(), rotation.data(), adjustedScale, atPoints, material, bond, true);

    alignas(Alignment) std::array<real, tensor::QInterpolated<Cfg>::size()> imposed{};
    weightadjusted::fillRandom(imposed, rng);

    LocalIntegrationData<Cfg> local{};
    const auto values = seissol::model::getStarCoefficients<Cfg>(material);
    for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
      for (std::size_t a = 0; a < values.size(); ++a) {
        local.materialCoefficients[a][point] = values[a];
      }
      if constexpr (Curvilinear<Cfg>) {
        local.weightScale[point] = static_cast<real>(1.0 / determinant);
      }
    }

    for (unsigned side = 0; side < Cell::NumFaces; ++side) {
      for (unsigned relation = 0; relation < 2; ++relation) {
        alignas(Alignment) std::array<real, Size> plain{};
        lift<Cfg>(plainLift.data(), imposed.data(), plain.data(), side, relation);
        alignas(Alignment) std::array<real, Size> buffer{};
        alignas(Alignment) std::array<real, Size> adjusted{};
        lift<Cfg>(adjustedLift.data(), imposed.data(), buffer.data(), side, relation);
        weightadjusted::applyWeight<Cfg>(buffer.data(), adjusted.data(), local);
        weightadjusted::requireSameUpdate<Cfg>(adjusted.data(), plain.data());
      }
    }
  }
}

} // namespace faultflux

TEST_CASE_TEMPLATE_DEFINE("The lift of a fault face is the flux of its normal" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultLiftNormalFlux) {
  faultflux::liftIsNormalFlux<Cfg>();
}
TEST_CASE_TEMPLATE_APPLY(FaultLiftNormalFlux, LinearDynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE("Pointwise fault lift against the matrix form" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          FaultLiftPointwise) {
  // a face carries its lift per point only in a build of one configuration (NodalFaultFlux)
  if constexpr (NodalFaultFlux<Cfg>) {
    faultflux::pointwiseAgainstMatrix<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(FaultLiftPointwise, LinearDynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE(
    "A weight-adjusted fault side lifts what a plain one does where the material "
    "does not vary" *
        doctest::test_suite("dynamicrupture"),
    Cfg,
    FaultLiftWeightAdjusted) {
  if constexpr (WeightAdjustable<Cfg> && NodalFaultFlux<Cfg>) {
    faultflux::weightAdjustedSameWhereConstant<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(FaultLiftWeightAdjusted, LinearDynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_T_H_
