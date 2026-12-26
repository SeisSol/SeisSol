// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXLAYOUT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXLAYOUT_H_

#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/OperandOf.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <cstddef>

namespace seissol::kernels {

/**
 * How a fault face of the configuration `Cfg` stores the lift of one side (CellDRMapping::
 * fluxSolver): the operator that takes the imposed state of that side, given in the coordinates of
 * the face at its quadrature points, into the side's cell. The fault writes it, the neighbor
 * integral of the cell applies it.
 *
 * Where the material does not vary inside a cell, that is one matrix, fluxSolver, with the scale of
 * the side and the rotation back to global coordinates folded in. Where it does (NodalFaultFlux),
 * the operator differs from point to point; the face then stores its rotation once and, for every
 * point, the scalars the coefficient matrix of the fault normal is linear in, scaled. A damaged
 * cell that may be curved stores the same way the two scales of a point (PointwiseFaultFlux, see
 * the codegen damage.py, pointwiseFaultFlux). Where a cell may be curved, the rotation is one per
 * point. Each block starts at a multiple of the vector width.
 */
template <typename Cfg>
struct FaultFluxLayout {
  /// How many points of a fault face the lift is integrated at.
  static constexpr std::size_t Points = init::QInterpolated<Cfg>::Shape[multisim::BasisDim<Cfg>];

  /// Where the rotation starts, in reals.
  static constexpr std::size_t RotationOffset = 0;

  /// How many reals the rotation takes: one for the face, or one per point where it may be curved.
  static constexpr std::size_t RotationSize =
      MayBeCurved<Cfg> ? tensor::TPoints<Cfg>::size() : tensor::T<Cfg>::size();

  /// A count of reals rounded up to the vector width.
  static constexpr std::size_t paddedToVector(std::size_t count) {
    constexpr std::size_t Width = Alignment / sizeof(Real<Cfg>);
    return (count + Width - 1) / Width * Width;
  }

  /// Where the scalars of the first coefficient start.
  static constexpr std::size_t CoefficientsOffset = paddedToVector(RotationSize);

  /// How far apart the scalars of two coefficients are.
  static constexpr std::size_t CoefficientStride = paddedToVector(Points);

  /// Where the scalars of one coefficient start, one per quadrature point of the face.
  static constexpr std::size_t coefficientOffset(std::size_t coefficient) {
    return CoefficientsOffset + coefficient * CoefficientStride;
  }

  /// How many reals the lift of one side takes.
  static constexpr std::size_t Size =
      PointwiseFaultFlux<Cfg>
          ? CoefficientsOffset + PointwiseFaultFluxCount<Cfg> * CoefficientStride
          : tensor::fluxSolver<Cfg>::size();

  /// Where the operands of the lift start (see kernels::laidOutAs).
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::fluxSolver> /*operand*/) {
    return 0;
  }
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::T, tensor::TPoints> /*operand*/) {
    return RotationOffset;
  }
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::faultFluxCoefficients> /*operand*/,
                                        std::size_t coefficient) {
    return coefficientOffset(coefficient);
  }
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTFLUXLAYOUT_H_
