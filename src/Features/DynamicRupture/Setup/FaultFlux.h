// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_H_

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace seissol::initializer {

/**
 * The rotation of a material into the coordinates of a fault face of the configuration `Cfg` (see
 * model::getBondMatrix) at each of its quadrature points: one for the whole face, or one per point
 * where the face may be curved.
 */
template <typename Cfg>
struct FaultBondMatrices {
  static constexpr std::size_t Count = Curvilinear<Cfg> ? dr::misc::NumBoundaryGaussPoints<Cfg> : 1;
  std::array<std::array<double, 36>, Count> matrices{};

  [[nodiscard]] const std::array<double, 36>& at(std::size_t point) const {
    return matrices[Curvilinear<Cfg> ? point : 0];
  }
};

/**
 * The lift of one side of a fault face of the configuration `Cfg`, where the face carries it as one
 * matrix (see kernels::FaultFluxLayout); `target` takes tensor::fluxSolver<Cfg>::size() reals.
 *
 * The lift applies the coefficient matrix of the fault normal to the imposed state, which is given
 * in the coordinates of the face. So it is the star of the first direction of the material seen in
 * those coordinates -- the rotated material, which the impedance matrices of an anisotropic or a
 * poroelastic face and the flux of a regular face are formed from as well; rotating an isotropic
 * material changes nothing. The scale of the side and the rotation back to global coordinates are
 * folded into the matrix.
 *
 * The side of a weight-adjusted cell lifts with the matrix without material instead, as its other
 * faces do (see liftedCoefficientMatrix).
 *
 * A solver whose flux is not the flux of a state (kernels::FluxSolverFromTable: a damaged solid)
 * lifts the flux of what the friction imposed instead: an imposed traction enters the momentum of
 * the cell, an imposed velocity its strain. The code generator writes that from tables of the
 * build (drFluxSolverStatements), and the inverse density is all it takes of the material.
 */
template <typename Cfg, typename MaterialT>
void setMatrixFaultFlux(Real<Cfg>* target,
                        const Real<Cfg>* rotation,
                        double fluxScale,
                        const MaterialT& material,
                        const std::array<double, 36>& bond,
                        bool weightAdjusted = false) {
  constexpr auto Variant = configIdOf<Cfg>();
  runtime::dynamicRupture::kernel::rotateFluxMatrix krnl;
  krnl.T = runtime::init::T::view(Variant, rotation);
  krnl.fluxSolver = runtime::init::fluxSolver::view(Variant, target);
  krnl.fluxScaleDR = fluxScale;
  if constexpr (kernels::FluxSolverFromTable<Cfg>) {
    // (through a generic lambda, since only a build with such a solver has the member)
    [&](auto& kernel) { kernel.rhoInv = 1.0 / material.getDensity(); }(krnl);
    krnl.execute(Variant);
  } else {
    alignas(Alignment) std::array<Real<Cfg>, tensor::star<Cfg>::size(0)> star{};
    auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
    liftedCoefficientMatrix<Cfg>(
        seissol::model::getRotatedMaterialCoefficients(bond, material), weightAdjusted, viewStar);
    // (likewise, since a build of damaged configurations alone has no kernel with the member)
    [&](auto& kernel) {
      kernel.star(0) = runtime::init::star::view(Variant, 0, star.data());
    }(krnl);
    krnl.execute(Variant);
  }
}

/**
 * The lift of one side of a fault face of the configuration `Cfg`, where the face carries it per
 * point (see kernels::FaultFluxLayout).
 *
 * The lift applies the coefficient matrix of the fault normal to the imposed state, which is given
 * in the coordinates of the face. So at every point it is the star of the first direction of the
 * material there, turned into those coordinates -- as setMatrixFaultFlux takes it, and as the
 * impedance matrices of that point take it where the material has them. The rotation back is
 * stored once, and the scale of the side rides on the scalars, just as the matrix form folds both
 * into one matrix.
 *
 * A scalar that the solver does not read off the material -- a relaxation frequency, or the unit
 * weight of a relaxation block -- is not among what the fault evaluates at its points, and it is
 * one number for the whole domain anyway, so it is taken from the cell.
 *
 * `atPoints` holds the material at the points of the face in the order the impedances read it,
 * with the fused simulations innermost, and `bond` the rotation of a material into the coordinates
 * of the face there.
 *
 * The side of a weight-adjusted cell lifts with the matrix without material instead, as its other
 * faces do (see liftedCoefficientMatrix).
 */
template <typename Cfg, typename MaterialT, std::size_t Points>
void setPointwiseFaultFlux(
    Real<Cfg>* target,
    const Real<Cfg>* rotation,
    const std::array<double, dr::misc::NumBoundaryGaussPoints<Cfg>>& fluxScale,
    const std::array<MaterialT, Points>& atPoints,
    const MaterialT& cellMaterial,
    const FaultBondMatrices<Cfg>& bond,
    bool weightAdjusted = false) {
  using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, MaterialT>;
  using Layout = kernels::FaultFluxLayout<Cfg>;
  // a build that keeps one matrix per side never calls this, but still compiles it
  static_assert(!NodalFaultFlux<Cfg> ||
                    Points >= dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations,
                "The fault lift reads more points than the material is given at.");

  std::fill_n(target, Layout::Size, static_cast<Real<Cfg>>(0));
  std::copy_n(rotation, Layout::RotationSize, target + Layout::RotationOffset);

  const auto coefficientsOf = [&](const MaterialT& material) {
    if constexpr (WeightAdjustable<Cfg>) {
      if (weightAdjusted) {
        return seissol::model::getUnweightedCoefficients<Cfg>(material);
      }
    }
    return seissol::model::getStarCoefficients<Cfg>(material);
  };
  const auto ofCell = coefficientsOf(cellMaterial);
  for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    // the material is one field, so every fused simulation sees the same at a point
    const auto ofPoint = coefficientsOf(seissol::model::getRotatedMaterialCoefficients(
        bond.at(point), atPoints[point * Cfg::NumSimulations]));
    for (std::size_t coefficient = 0; coefficient < FaultFluxCoefficientCount<Cfg>; ++coefficient) {
      const auto index = generated::OperatorTables<Cfg>::FaultFluxCoefficientIndices[coefficient];
      const double value =
          Setup::CoefficientOrigins[index] == seissol::model::CoefficientOrigin::Material
              ? ofPoint[index]
              : ofCell[index];
      target[Layout::coefficientOffset(coefficient) + point] =
          static_cast<Real<Cfg>>(fluxScale[point] * value);
    }
  }
}

/**
 * The lift of one side of a fault face of the configuration `Cfg` where it reads two scales at each
 * point (PointwiseFaultFlux without NodalFaultFlux: a damaged cell that may be curved, see the
 * codegen damage.py, pointwiseFaultFlux): the rotation of each point back out of the coordinates of
 * the fault, the scale of the point for the imposed velocity, and the same over the density of the
 * side at the point for the imposed traction. `fluxScale` carries the sign of the side and the
 * surface Jacobian at the point, without the inverse Jacobian determinant of the cell, which the
 * cell applies after its faces have lifted.
 *
 * `atPoints` holds the material of the side at the points of the face, with the fused simulations
 * innermost, as the impedances read it.
 */
template <typename Cfg, typename MaterialT, std::size_t Points>
void setScaledPointwiseFaultFlux(
    Real<Cfg>* target,
    const Real<Cfg>* rotation,
    const std::array<double, dr::misc::NumBoundaryGaussPoints<Cfg>>& fluxScale,
    const std::array<MaterialT, Points>& atPoints) {
  using Layout = kernels::FaultFluxLayout<Cfg>;
  static_assert(!PointwiseFaultFlux<Cfg> || NodalFaultFlux<Cfg> ||
                    PointwiseFaultFluxCount<Cfg> == 2,
                "The lift of a damaged cell that may be curved reads two scales per point.");
  static_assert(!PointwiseFaultFlux<Cfg> ||
                    Points >= dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations,
                "The fault lift reads more points than the material is given at.");

  std::fill_n(target, Layout::Size, static_cast<Real<Cfg>>(0));
  std::copy_n(rotation, Layout::RotationSize, target + Layout::RotationOffset);
  for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    // the material is one field, so every fused simulation sees the same at a point
    const double density = atPoints[point * Cfg::NumSimulations].getDensity();
    target[Layout::coefficientOffset(0) + point] = static_cast<Real<Cfg>>(fluxScale[point]);
    target[Layout::coefficientOffset(1) + point] =
        static_cast<Real<Cfg>>(fluxScale[point] / density);
  }
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTFLUX_H_
