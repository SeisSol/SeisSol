// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTAPPLICATION_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTAPPLICATION_H_

// What the tests of a weight-adjusted cell (see WeightAdjustable) compare: the field the faces of a
// cell lift into, the inverse weight applied to the buffer of such a cell, and two updates of a
// cell measured against each other. Shared by the tests of the cells (WeightAdjusted.t.h) and of
// the faults, whose side of a weight-adjusted cell lifts without material as well.

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Kernels/Operands.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "VolumeTerm.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test::weightadjusted {

/// What the volume term and the faces of a cell of the configuration `Cfg` go to, and what the
/// weight of a weight-adjusted cell comes back to: the field, or the extended field of the solver
/// that keeps the memory variables apart, which hands both on to the field and the memory variables
/// alike.
template <typename Cfg, bool Extended = Cfg::Solver == SolverType::LinearCKAnelastic>
struct Lifted {
  using Tensor = tensor::Q<Cfg>;
  using Init = init::Q<Cfg>;
  static constexpr std::size_t Basis = Tensor::Shape[multisim::BasisDim<Cfg>];
  static constexpr std::size_t Quantities = Tensor::Shape[multisim::BasisDim<Cfg> + 1];

#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
  // (the volume kernel of the field, which a build of the anelastic solver alone does not have)
  template <typename LocalT>
  static void addVolume(Real<Cfg>* timeIntegrated, Real<Cfg>* target, const LocalT& local) {
    addVolumeTerm<Cfg, kernel::volume<Cfg>>(timeIntegrated, target, local);
  }
#endif
};

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
template <typename Cfg>
struct Lifted<Cfg, true> {
  using Tensor = tensor::Qext<Cfg>;
  using Init = init::Qext<Cfg>;
  static constexpr std::size_t Basis = Tensor::Shape[multisim::BasisDim<Cfg>];
  static constexpr std::size_t Quantities = Tensor::Shape[multisim::BasisDim<Cfg> + 1];

  template <typename LocalT>
  static void addVolume(Real<Cfg>* timeIntegrated, Real<Cfg>* target, const LocalT& local) {
    kernel::volumeExt<Cfg> volume{};
    volume.bindGlobals(seissol::Pool<Cfg>::host());
    kernels::bindOperands<Cfg>(volume,
                               kernels::heldBy(local),
                               kernels::operand<tensor::I>(timeIntegrated),
                               kernels::operand<tensor::Qext>(target));
    volume.execute();
  }
};
#endif // SEISSOL_KERNELS_LINEARCKANELASTIC

/// What a lifted field of the configuration `Cfg` holds for one fused simulation, as a matrix of
/// modes by quantities.
template <typename Cfg, typename ViewT>
Eigen::MatrixXd fieldOf(ViewT view, std::size_t simulation) {
  auto sliced = multisim::simtensor<Cfg>(view, simulation);
  Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Lifted<Cfg>::Basis, Lifted<Cfg>::Quantities);
  for (std::size_t row = 0; row < Lifted<Cfg>::Basis; ++row) {
    for (std::size_t column = 0; column < Lifted<Cfg>::Quantities; ++column) {
      field(row, column) = sliced(row, column);
    }
  }
  return field;
}

/// Two updates of a cell of the configuration `Cfg` agree, every quantity measured against the size
/// of its group: the quantities differ by orders of magnitude, a stress by the moduli and a
/// velocity by the inverse density, and within a group they mix as a face turns them. A fluid shows
/// why the group and not the column: the isotropic stress a face lifts in its own coordinates comes
/// back with a shear component of roundoff, which the weight, without shear modulus, makes zero.
/// `floor` is the size a group is given at least.
template <typename Cfg>
void requireSameUpdate(Real<Cfg>* candidate, Real<Cfg>* reference, double floor = 1.0) {
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Quantities = Lifted<Cfg>::Quantities;
  std::array<std::size_t, Quantities> groupOf{};
  std::size_t groups = 0;
  std::size_t covered = 0;
  for (const auto& group : Material::template RotationGroups<kernels::SolverOf<Cfg>>) {
    for (std::size_t i = 0; i < group.extent() && covered < Quantities; ++i) {
      groupOf[covered++] = groups;
    }
    ++groups;
  }
  REQUIRE(covered == Quantities);

  const auto viewCandidate = Lifted<Cfg>::Init::view::create(candidate);
  const auto viewReference = Lifted<Cfg>::Init::view::create(reference);
  constexpr double Tolerance = std::is_same_v<Real<Cfg>, double> ? 1e-10 : 1e-4;
  for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
    const auto got = fieldOf<Cfg>(viewCandidate, simulation);
    const auto expected = fieldOf<Cfg>(viewReference, simulation);
    std::vector<double> scaleOfGroup(groups, floor);
    for (std::size_t column = 0; column < Quantities; ++column) {
      scaleOfGroup[groupOf[column]] =
          std::max(scaleOfGroup[groupOf[column]], expected.col(column).cwiseAbs().maxCoeff());
    }
    for (std::size_t column = 0; column < Quantities; ++column) {
      for (Eigen::Index row = 0; row < expected.rows(); ++row) {
        REQUIRE(got(row, column) == doctest::Approx(expected(row, column))
                                        .epsilon(Tolerance)
                                        .scale(scaleOfGroup[groupOf[column]]));
      }
    }
  }
}

/// Adds the inverse weight applied to `buffer` to `target`, with the coefficients `local` carries
/// at the sample points, as a weight-adjusted cell of the configuration `Cfg` does at the end of
/// its neighbour integral. Only a build whose cells can be weight-adjusted has the kernel.
template <typename Cfg>
void applyWeight(Real<Cfg>* buffer, Real<Cfg>* target, const LocalIntegrationData<Cfg>& local) {
  kernel::weightAdjust<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  kernels::bindOperands<Cfg>(krnl,
                             liftTarget<Cfg>(target),
                             kernels::operand<tensor::fluxBuffer>(buffer),
                             kernels::heldBy(local));
  krnl.execute();
}

/// Fills `values` with numbers of a standard normal distribution.
template <typename T>
void fillRandom(T& values, std::mt19937& rng) {
  using ValueT = T::value_type;
  std::normal_distribution<double> gauss(0.0, 1.0);
  for (auto& value : values) {
    value = static_cast<ValueT>(gauss(rng));
  }
}

} // namespace seissol::unit_test::weightadjusted

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTAPPLICATION_H_
