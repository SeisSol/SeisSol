// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALVOLUME_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALVOLUME_T_H_

// The volume kernel where the material varies inside a cell: the operator and
// the source term are both formed where the material is sampled. A material
// that does not vary has to give back exactly what the matrices give, and the
// reference here is those matrices, contracted by hand -- the strong form, which
// is what every build applies; that it is the weak one once the faces are added
// is NodalCorrector.t.h. A sample point read in
// the wrong order, a source placed at the wrong rows, or a projection left out
// shows up in that comparison.

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "VolumeTerm.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace nodalvolume {

/// The configurations whose volume term this compares: not the anelastic solver, which writes its
/// volume contribution into the extended quantities and carries its source term in a tensor of its
/// own, so this comparison has no kernel to run there; nor the nonlinear one, whose volume term is
/// the flux of the state of the step, in the weak form.
template <typename Cfg>
struct FormsFieldVolume : std::bool_constant<Cfg::Solver != SolverType::LinearCKAnelastic &&
                                             Cfg::Solver != SolverType::NonLinearCK> {};

template <typename Cfg>
void compareAgainstModal() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t NQ = tensor::star<Cfg>::Shape[0][0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20260927);
  std::normal_distribution<double> gauss(0.0, 1.0);

  const auto denseOf = [](auto view, std::size_t rows, std::size_t columns) {
    Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(rows, columns);
    for (std::size_t row = 0; row < rows; ++row) {
      for (std::size_t column = 0; column < columns; ++column) {
        if (view.isInRange(row, column)) {
          dense(row, column) = view(row, column);
        }
      }
    }
    return dense;
  };

  for (std::size_t sample = 0; sample < 4; ++sample) {
    const auto material = coefficients::configuredMaterial<Material>(rng);

    double gradients[3][3];
    for (auto& row : gradients) {
      for (auto& value : row) {
        value = gauss(rng) / CellSize;
      }
    }

    // 1. what the cell carries: the same coefficients at every sample point, since the material
    //    does not vary here
    LocalIntegrationData<Cfg> localIntegration{};
    Eigen::Matrix3d inverse;
    for (std::size_t dim = 0; dim < 3; ++dim) {
      for (std::size_t component = 0; component < 3; ++component) {
        inverse(dim, component) = gradients[dim][component];
      }
    }
    // at every point the operator is formed at, where a cell may be curved
    initializer::CurvedCell<Cfg>::setConstantGradients(inverse,
                                                       localIntegration.referenceGradients);
    const auto starCoefficients = seissol::model::getStarCoefficients<Cfg>(material);
    for (std::size_t i = 0; i < starCoefficients.size(); ++i) {
      for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
        localIntegration.materialCoefficients[i][point] = starCoefficients[i];
      }
    }
    if constexpr (NodalSource<Cfg>) {
      const auto sourceCoefficients = seissol::model::getSourceCoefficients<Cfg>(material);
      for (std::size_t i = 0; i < sourceCoefficients.size(); ++i) {
        for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
          localIntegration.sourceCoefficients[i][point] = sourceCoefficients[i];
        }
      }
    }

    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    for (auto& value : dofs) {
      value = static_cast<real>(gauss(rng));
    }
    alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> update{};

    addVolumeTerm<Cfg, kernel::volume<Cfg>>(dofs.data(), update.data(), localIntegration);

    // 2. the same thing out of the matrices it is made of
    std::array<Eigen::MatrixXd, 3> directional;
    for (std::size_t dim = 0; dim < 3; ++dim) {
      alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> data{};
      auto view = init::star<Cfg>::template view<0>::create(data.data());
      seissol::model::getTransposedCoefficientMatrix<Cfg>(material, dim, view);
      directional[dim] = denseOf(view, NQ, Columns);
    }
    alignas(Alignment) std::array<real, tensor::ET<Cfg>::size()> sourceData{};
    auto sourceView = init::ET<Cfg>::view::create(sourceData.data());
    seissol::model::getTransposedSourceCoefficientTensor<Cfg>(material, sourceView);
    const auto source = denseOf(sourceView, NQ, Columns);

    auto viewI = init::I<Cfg>::view::create(dofs.data());
    auto viewQ = init::Q<Cfg>::view::create(update.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      auto slicedI = multisim::simtensor<Cfg>(viewI, simulation);
      auto slicedQ = multisim::simtensor<Cfg>(viewQ, simulation);

      Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, NQ);
      for (std::size_t row = 0; row < Basis; ++row) {
        for (std::size_t column = 0; column < NQ; ++column) {
          field(row, column) = slicedI(row, column);
        }
      }

      Eigen::MatrixXd expected = field * source;
      // every member of a family has a layout of its own, so it has to be read through its own
      // view
      const auto addDirection = [&](auto tag) {
        constexpr std::size_t Dim = decltype(tag)::value;
        Eigen::MatrixXd star = Eigen::MatrixXd::Zero(NQ, Columns);
        for (std::size_t component = 0; component < 3; ++component) {
          star += gradients[Dim][component] * directional[component];
        }
        // the volume term is the strong form: the derivative of the field, which the generator
        // stores with the sign of the term it stands for
        const auto stiffness =
            coefficients::mathMatrix<Cfg>(init::kDivMT<Cfg>::template view<Dim>::create(
                                              const_cast<real*>(init::kDivMT<Cfg>::Values[Dim])),
                                          tensor::kDivMT<Cfg>::Shape[Dim][0],
                                          tensor::kDivMT<Cfg>::Shape[Dim][1]);
        expected += stiffness * field * star;
      };
      addDirection(std::integral_constant<std::size_t, 0>{});
      addDirection(std::integral_constant<std::size_t, 1>{});
      addDirection(std::integral_constant<std::size_t, 2>{});

      for (std::size_t row = 0; row < Basis; ++row) {
        for (std::size_t column = 0; column < Columns; ++column) {
          // entries of the update cancel against each other, so what an entry may be off by
          // follows the size of the update, not its own
          const double scale = std::max(1.0, expected.cwiseAbs().maxCoeff());
          REQUIRE(slicedQ(row, column) == doctest::Approx(expected(row, column))
                                              .epsilon(std::is_same_v<real, double> ? 1e-11 : 1e-4)
                                              .scale(scale));
        }
      }
    }
  }
}

} // namespace nodalvolume

// the volume kernel where the material varies inside a cell
TEST_CASE_TEMPLATE_DEFINE("Nodal volume against the matrix form" * doctest::test_suite("model"),
                          Cfg,
                          NodalVolumeAgainstMatrixForm) {
  if constexpr (NodalMaterial<Cfg>) {
    nodalvolume::compareAgainstModal<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(NodalVolumeAgainstMatrixForm, ConfigsWhere<nodalvolume::FormsFieldVolume>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALVOLUME_T_H_
