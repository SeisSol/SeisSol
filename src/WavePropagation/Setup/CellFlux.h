// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLFLUX_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLFLUX_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/FluxStates.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>

namespace seissol::initializer {

/**
 * Turns the Godunov state of the local side of a face of a cell of the configuration `Cfg` into the
 * one the corrector applies.
 *
 * The volume term of the corrector is in the strong form: it differentiates the field, not the
 * test function, so the trace of the cell's own field on its faces is not in it (see
 * volumeDerivatives in the generator). The local flux then subtracts the normal flux of the cell's
 * own trace: the identity comes off the Godunov state. Only the diagonal the state stores is
 * touched -- a solver that folds the relaxation into its quantities keeps the elastic rows alone,
 * and what the relaxation contributes to the normal flux is read through the coefficient matrix
 * the state is contracted with.
 *
 * On a regular face the Godunov states of the two sides add up to the identity, so there the
 * local flux is the neighbor's negated, and the corrector applies it to the jump of the two traces
 * alone (see the corrector in the generator; at a skin the states do not add up, see
 * splitGodunovStates); any other face reads a trace of zeros as the neighbor's. A face towards a
 * neighbor of another family of configurations, whose Godunov state for the side of the neighbor is
 * the identity with the contribution of the neighbor in the coupling matrix of the face (see
 * kernels::ConfigBoundary), reads a trace of zeros as well, and its corrector applies the flux for
 * the side of the neighbor to the converted trace apart.
 */
template <typename Cfg, typename ViewT>
void toCorrectorForm(ViewT& godunovLocal) {
  constexpr std::size_t Diagonal =
      std::min(tensor::QgodLocal<Cfg>::Shape[0], tensor::QgodLocal<Cfg>::Shape[1]);
  for (std::size_t i = 0; i < Diagonal; ++i) {
    if (godunovLocal.isInRange(i, i)) {
      godunovLocal(i, i) -= 1;
    }
  }
}

/**
 * Takes the Godunov states of a face, `local` (tensor::QgodLocal, in the form of toCorrectorForm)
 * and `neighbor` (tensor::QgodNeighbor), apart in the way the corrector applies them where they do
 * not add up to the identity.
 *
 * The corrector applies one matrix to the jump of the two traces, which is the flux of both sides
 * as long as the states add up (see toCorrectorForm). At a skin between two poroelastic cells they
 * do not (model::interfaceGodunov): the skin lets through what the pore pressures of both sides
 * drive, and not the filtration that the two cells have in common. Then the jump takes the state of
 * the side of the neighbor, negated, and the rest, the sum of the two, applies to the trace of the
 * cell alone. Afterwards, `local` is the state of the matrix for the jump
 * (LocalIntegrationData::nApNm1), and `neighbor` the one of the matrix for the trace of the cell
 * (NeighboringIntegrationData::nAmNm1), which CellLocalInformation::ownTraceFluxes announces. See
 * kernels::applyFaceCorrectors.
 */
template <typename Cfg>
void splitGodunovStates(Real<Cfg>* local, Real<Cfg>* neighbor) {
  static_assert(tensor::QgodLocal<Cfg>::size() == tensor::QgodNeighbor<Cfg>::size());
  for (std::size_t i = 0; i < tensor::QgodLocal<Cfg>::size(); ++i) {
    const auto rest = local[i] + neighbor[i];
    local[i] = -neighbor[i];
    neighbor[i] = rest;
  }
}

/**
 * Whether the flux of a face of this type has an operator for the side of the face outside the cell
 * (NeighboringIntegrationData::nAmNm1), the one a boundary condition applies to the state it builds
 * outside the cell. A free surface builds none, and its Godunov state for that side is a signalling
 * NaN that nothing may read (getTransposedFreeSurfaceGodunovState).
 */
constexpr bool hasExteriorOperator(FaceType faceType) { return faceType != FaceType::FreeSurface; }

/**
 * Whether a boundary condition of this type builds a state outside the cell. That operator takes it
 * into the flux with the one material of the cell; the part of the cell's own side then takes the
 * same one, also where the material varies along the face. With two materials, a state that is the
 * same on both sides of the face would change.
 */
constexpr bool buildsExteriorState(FaceType faceType) {
  return faceType == FaceType::FreeSurfaceGravity || faceType == FaceType::Dirichlet ||
         faceType == FaceType::Analytical;
}

/**
 * Whether the flux of a face of this type takes the one material of the cell along the whole face,
 * also where the material varies there (see buildsExteriorState). Where the cell may be curved, the
 * matrix of the face at its points takes both sides into the flux, with the material there; but
 * what moves the displaced surface under gravity has the one of the cell
 * (GravitationalFreeSurfaceBc), and with another one in the flux, the surface could gain energy.
 */
template <typename Cfg>
constexpr bool takesOneMaterial(FaceType faceType) {
  return Curvilinear<Cfg> ? faceType == FaceType::FreeSurfaceGravity
                          : buildsExteriorState(faceType);
}

/**
 * The transposed coefficient matrix of the face normal a side of a cell of the configuration `Cfg`
 * lifts its flux with: the one of its material, or the one without material where the cell applies
 * the inverse weight of its medium after the lift (see WeightAdjustable).
 */
template <typename Cfg, typename MaterialT, typename MatrixT>
void liftedCoefficientMatrix(const MaterialT& material, bool weightAdjusted, MatrixT& matrix) {
  if constexpr (WeightAdjustable<Cfg>) {
    if (weightAdjusted) {
      seissol::model::getTransposedUnweightedCoefficientMatrix<Cfg>(material, 0, matrix);
      return;
    }
  }
  seissol::model::getTransposedCoefficientMatrix<Cfg>(material, 0, matrix);
}

/**
 * The scalars the flux operator of one node is built from, in the coordinates of the face: ten for
 * the Godunov flux of an elastic medium, and one more for the damping of the Rusanov flux on the
 * part of the diagonal the Godunov state never reads, which is zero without that damping. The other
 * parts of a flux setting (toFluxStates) scale the entries of the Godunov states and add to their
 * diagonal, the two directions in the face alike, and so need no scalars of their own.
 *
 * The matrix form folds the rotation into what a face stores; here it stays in the kernel, because
 * rotated the operator no longer has ten degrees of freedom but fifty-eight. What is stored is the
 * operator as the Riemann problem states it, read at the positions the generated table names.
 *
 * The shape mirrors computeFluxSolverLocal and its neighbour exactly, down to both sides
 * contracting the Godunov state with the coefficient matrix of the *local* material, and the scale
 * the matrix form carries in AplusT riding on the scalars instead.
 *
 * A fault face has no Riemann problem of its own here -- the fault supplies its flux -- so its
 * state is zero. What the local side then still carries is the subtraction of the normal flux of
 * the cell's own trace, see toCorrectorForm.
 *
 * A weight-adjusted cell contracts the state with the coefficient matrix without material instead
 * (liftedCoefficientMatrix): the Riemann problem is the same, and the material of the cell comes
 * in at its sample points after the lift. The states of a flux alone have that form; the damping of
 * the Rusanov flux acts on the jumps of the quantities and would have to be weighed with the
 * material at the face, so the faces of such a cell take the Godunov flux in place of a flux with
 * that damping.
 */
template <typename Cfg, typename MaterialT>
void fluxScalarsOfNode(const MaterialT& local,
                       const MaterialT& neighbor,
                       FaceType faceType,
                       const parameters::FluxSetting& setting,
                       double fluxScale,
                       std::array<double, FluxCoefficientCount<Cfg>>& plus,
                       std::array<double, FluxCoefficientCount<Cfg>>& minus,
                       bool weightAdjusted = false) {
  using real = Real<Cfg>;
  assert(!weightAdjusted || setting.rusanovFactor() == 0.0);
  // the Riemann problem is stated over the quantities the Godunov state spans,
  // which is not the count the material declares where a solver carries the
  // relaxation in the same matrix
  constexpr std::size_t N = tensor::QgodLocal<Cfg>::Shape[1];
  constexpr std::size_t Diagonal =
      std::min(tensor::QgodLocal<Cfg>::Shape[0], tensor::QgodLocal<Cfg>::Shape[1]);

  alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocalData{};
  alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighborData{};
  auto godLocal = init::QgodLocal<Cfg>::view::create(godLocalData.data());
  auto godNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighborData.data());

  alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> starData{};
  auto star = init::star<Cfg>::template view<0>::create(starData.data());
  liftedCoefficientMatrix<Cfg>(local, weightAdjusted, star);

  // the states of the flux, and the damping of the Rusanov flux on the diagonal
  double correction = 0.0;
  if (faceType == FaceType::DynamicRupture) {
    godLocal.setZero();
    godNeighbor.setZero();
  } else {
    seissol::model::getTransposedGodunovState(local, neighbor, faceType, godLocal, godNeighbor);
    toFluxStates<Cfg>(setting, godLocal, godNeighbor);
    correction = std::max(local.getMaxWaveSpeed(), neighbor.getMaxWaveSpeed()) * 0.5 *
                 setting.rusanovFactor();
  }
  toCorrectorForm<Cfg>(godLocal);

  const auto read = [&](auto& godunov,
                        double correctionSign,
                        std::array<double, FluxCoefficientCount<Cfg>>& target) {
    for (std::size_t c = 0; c < FluxCoefficientCount<Cfg>; ++c) {
      const auto& source = generated::OperatorTables<Cfg>::FluxCoefficientSources[c];
      double value = 0.0;
      for (std::size_t k = 0; k < N; ++k) {
        const double g = godunov.isInRange(source.row, k) ? godunov(source.row, k) : 0.0;
        const double a = star.isInRange(k, source.column) ? star(k, source.column) : 0.0;
        value += g * a;
      }
      // Qcorr is the damping of the Rusanov flux, on the diagonal the Godunov state has: a solver
      // that folds the relaxation into its quantities keeps only the elastic rows of the state
      if (source.row == source.column && source.row < Diagonal &&
          godunov.isInRange(source.row, source.row)) {
        value += correctionSign * correction;
      }
      target[c] = fluxScale * value;
    }
  };
  read(godLocal, 1.0, plus);
  read(godNeighbor, -1.0, minus);
}

/**
 * The one set of scalars the corrector of a face applies, to the jump of the two traces of the face
 * -- the neighbor's less the cell's own -- out of the two parts of the flux fluxScalarsOfNode gives
 * (see the corrector in the generator). A regular face takes the neighbor's part. A face without a
 * neighbor reads a zero trace as the neighbor's, and takes the cell's own part negated, which then
 * applies the cell's own part to its trace. For a regular face the two agree: the cell's own part
 * is the Godunov state less the identity (toCorrectorForm), which is the neighbor's part negated.
 */
template <typename ArrayT>
void correctorScalars(FaceType faceType, const ArrayT& plus, const ArrayT& minus, ArrayT& scalars) {
  for (std::size_t c = 0; c < scalars.size(); ++c) {
    scalars[c] = faceType == FaceType::Regular ? minus[c] : -plus[c];
  }
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLFLUX_H_
