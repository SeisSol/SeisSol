// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_DATA_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_DATA_H_

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/tensor.h"

#include <array>
#include <cstddef>

namespace seissol::kernels::solver::nonlinearck {

/// What the nonlinear kernels need about a cell beyond its material.
template <typename Cfg>
struct NonLinearLocalData {
  /// Strain the cell carries before the first timestep, in the precision the kernels work in. The
  /// material holds it as parameters; the step kernel reads it once per time node and adds it to
  /// every strain it forms.
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> epsInit[zeroGuard(kernels::size<tensor::epsInit<Cfg>>())]{};

  /// Largest wave speed the material can ever reach, from alpha in [0, 1] and the invariant ratio
  /// in [-sqrt(3), sqrt(3)].
  Real<Cfg> maxWaveSpeedBound{};

  /// Whether every node of the cell stops growing at its own bound rather than the cell as a whole
  /// (DamageStop). What the nodes have beyond the polynomials is in LTS::InternalDeviation then.
  bool stopsAtPoints{false};

  /// The material as the kernels read it: in the precision they work in, converted once rather
  /// than per timestep, and in one array rather than as arguments -- a kernel argument that is a
  /// scalar is uniform over a batch, and a material is not. Which entry is which parameter is the
  /// codegen's order (generated::Quantities<Cfg>::MaterialParameterNames).
  // NOLINTNEXTLINE
  alignas(Alignment)
      Real<Cfg> parameters[zeroGuard(kernels::size<tensor::materialParameters<Cfg>>())]{};

  /// Where the material varies inside the cell (NodalParameters): the same at each point the step
  /// evaluates the response at, and the initial strain there. The ones above are then those of the
  /// cell as a whole, which the operator of the recursion and the flux of a face linearise about.
  // NOLINTNEXTLINE
  alignas(Alignment)
      Real<Cfg> parametersNodal[zeroGuard(kernels::size<tensor::materialParametersNodal<Cfg>>())]{};
  // NOLINTNEXTLINE
  alignas(
      Alignment) Real<Cfg> epsInitNodal[zeroGuard(kernels::size<tensor::epsInitNodal<Cfg>>())]{};

  /// Where a cell may be curved (CurvedParameters, see initializer::CurvedDamagedCell): at the
  /// points the step evaluates the response at, the rows of the inverse Jacobian, one array per
  /// reference direction with the physical directions of each point together, and those times the
  /// Jacobian determinant J, which the recursion and the volume term apply there, and 1 / J, which
  /// the inverse of the mass matrix weighed with J reads; per face, the outward unit normal and the
  /// scale at the points its flux is integrated at, and what the face is.
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> curvedGradients[Cell::Dim][zeroGuard(
      kernels::size<tensor::curvedGradients<Cfg>>(0))]{};
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> curvedCofactor[Cell::Dim][zeroGuard(
      kernels::size<tensor::curvedCofactor<Cfg>>(0))]{};
  // NOLINTNEXTLINE
  alignas(
      Alignment) Real<Cfg> curvedWeight[zeroGuard(kernels::size<tensor::curvedWeight<Cfg>>())]{};
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> curvedFaceNormal[Cell::NumFaces][zeroGuard(
      kernels::size<tensor::curvedFaceNormal<Cfg>>())]{};
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> curvedFaceScale[Cell::NumFaces][zeroGuard(
      kernels::size<tensor::curvedFaceScale<Cfg>>())]{};
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> curvedFaceKind[Cell::NumFaces][zeroGuard(
      kernels::size<tensor::curvedFaceKind<Cfg>>())]{};

  template <template <typename> class... TensorT>
  using Is = OperandOf<Cfg, TensorT...>;

  [[nodiscard]] const auto& at(Is<tensor::epsInit> /*operand*/) const { return epsInit; }
  [[nodiscard]] const auto& at(Is<tensor::materialParameters> /*operand*/) const {
    return parameters;
  }
  [[nodiscard]] const auto& at(Is<tensor::materialParametersNodal> /*operand*/) const {
    return parametersNodal;
  }
  [[nodiscard]] const auto& at(Is<tensor::epsInitNodal> /*operand*/) const { return epsInitNodal; }
  [[nodiscard]] const auto& at(Is<tensor::curvedGradients> /*operand*/, std::size_t dim) const {
    return curvedGradients[dim];
  }
  [[nodiscard]] const auto& at(Is<tensor::curvedCofactor> /*operand*/, std::size_t dim) const {
    return curvedCofactor[dim];
  }
  [[nodiscard]] const auto& at(Is<tensor::curvedWeight> /*operand*/) const { return curvedWeight; }
  [[nodiscard]] const auto& at(Is<tensor::curvedFaceNormal> /*operand*/, std::size_t face) const {
    return curvedFaceNormal[face];
  }
  [[nodiscard]] const auto& at(Is<tensor::curvedFaceScale> /*operand*/, std::size_t face) const {
    return curvedFaceScale[face];
  }
  [[nodiscard]] const auto& at(Is<tensor::curvedFaceKind> /*operand*/, std::size_t face) const {
    return curvedFaceKind[face];
  }
};

/// The same, for the far side of each of the four faces, and the second half of the dissipation of
/// a face: the matrix the shear family is scaled with (the first one, of the compressional family,
/// is NeighboringIntegrationData::nAmNm1).
template <typename Cfg>
struct NonLinearNeighborData {
  std::array<Real<Cfg>, Cell::NumFaces> maxWaveSpeedBound{};
  // NOLINTNEXTLINE
  alignas(Alignment) Real<Cfg> nAmNm1Shear[Cell::NumFaces][zeroGuard(
      kernels::size<tensor::fluxDissipationShear<Cfg>>())]{};

  [[nodiscard]] const auto& at(OperandOf<Cfg, tensor::fluxDissipationShear> /*operand*/,
                               std::size_t face) const {
    return nAmNm1Shear[face];
  }
};

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_DATA_H_
