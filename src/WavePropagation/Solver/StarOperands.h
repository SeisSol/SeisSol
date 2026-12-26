// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STAROPERANDS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STAROPERANDS_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Offset.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/BatchData.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"

#include <cstddef>
#include <yateto.h>

namespace seissol::kernels {

/// Hands a kernel the operator of a cell of the configuration `Cfg`, in whichever of the two shapes
/// the cell carries it.
template <typename Cfg, typename KernelT, typename LocalIntegrationT>
void bindStarOperands(KernelT& krnl, const LocalIntegrationT& localIntegration) {
  if constexpr (NodalMaterial<Cfg>) {
    for (std::size_t a = 0; a < StarCoefficientCount<Cfg>; ++a) {
      krnl.nodalCoefficients(a) = localIntegration.materialCoefficients[a];
    }
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      krnl.referenceGradients(dim) = localIntegration.referenceGradients[dim];
    }
  } else if constexpr (FactoredStar<Cfg>) {
    krnl.materialCoefficients = localIntegration.materialCoefficients[0];
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      krnl.referenceGradients(dim) = localIntegration.referenceGradients[dim];
    }
  } else {
    for (std::size_t dim = 0; dim < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++dim) {
      krnl.star(dim) = localIntegration.starMatrices[dim];
    }
  }
}

/// Hands a kernel the source term of a cell, where it is formed from what the material says at the
/// sample points rather than from one matrix.
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindSourceOperands(KernelT& krnl, const LocalIntegrationT<Cfg>& localIntegration) {
  if constexpr (NodalSource<Cfg>) {
    for (std::size_t a = 0; a < SourceCoefficientCount<Cfg>; ++a) {
      krnl.sourceCoefficients(a) = localIntegration.sourceCoefficients[a];
    }
  }
}

/// The same for what a sample point deviates from the source term a cell carries for itself.
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindSourceDeviationOperands(KernelT& krnl, const LocalIntegrationT<Cfg>& localIntegration) {
  if constexpr (NodalSourceDeviation<Cfg>) {
    for (std::size_t a = 0; a < SourceDeviationCount<Cfg>; ++a) {
      krnl.sourceDeviation(a) = localIntegration.sourceDeviation[a];
    }
  }
}

/// The same as bindStarOperands for a batch of cells of the configuration `Cfg`, where the
/// operands are offsets into what the cells hold (`localIntegration`) rather than pointers.
template <typename Cfg, typename KernelT>
void bindStarOperandsBatched(KernelT& krnl,
                             const recording::BatchData<Real<Cfg>>& localIntegration) {
  using real = Real<Cfg>;
  using Data = LocalIntegrationData<Cfg>;
  if constexpr (NodalMaterial<Cfg>) {
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, materialCoefficients);
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, referenceGradients);
    for (std::size_t a = 0; a < StarCoefficientCount<Cfg>; ++a) {
      SEISSOL_BIND_BATCH(krnl,
                         nodalCoefficients,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, materialCoefficients, a),
                         a);
    }
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      SEISSOL_BIND_BATCH(krnl,
                         referenceGradients,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, referenceGradients, dim),
                         dim);
    }
  } else if constexpr (FactoredStar<Cfg>) {
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, materialCoefficients);
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, referenceGradients);
    SEISSOL_BIND_BATCH(krnl,
                       materialCoefficients,
                       localIntegration,
                       SEISSOL_ARRAY_OFFSET(Data, materialCoefficients, 0));
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      SEISSOL_BIND_BATCH(krnl,
                         referenceGradients,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, referenceGradients, dim),
                         dim);
    }
  } else {
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, starMatrices);
    for (std::size_t dim = 0; dim < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++dim) {
      SEISSOL_BIND_BATCH(
          krnl, star, localIntegration, SEISSOL_ARRAY_OFFSET(Data, starMatrices, dim), dim);
    }
  }
}

/// The source term of a batch, where it is formed at the sample points.
template <typename Cfg, typename KernelT>
void bindSourceOperandsBatched(KernelT& krnl,
                               const recording::BatchData<Real<Cfg>>& localIntegration) {
  if constexpr (NodalSource<Cfg>) {
    using real = Real<Cfg>;
    using Data = LocalIntegrationData<Cfg>;
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, sourceCoefficients);
    for (std::size_t a = 0; a < SourceCoefficientCount<Cfg>; ++a) {
      SEISSOL_BIND_BATCH(krnl,
                         sourceCoefficients,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, sourceCoefficients, a),
                         a);
    }
  }
}

/// The same for what a sample point deviates from the source term of its cell.
template <typename Cfg, typename KernelT>
void bindSourceDeviationOperandsBatched(KernelT& krnl,
                                        const recording::BatchData<Real<Cfg>>& localIntegration) {
  if constexpr (NodalSourceDeviation<Cfg>) {
    using real = Real<Cfg>;
    using Data = LocalIntegrationData<Cfg>;
    SEISSOL_ARRAY_OFFSET_ASSERT(Data, sourceDeviation);
    for (std::size_t a = 0; a < SourceDeviationCount<Cfg>; ++a) {
      SEISSOL_BIND_BATCH(krnl,
                         sourceDeviation,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, sourceDeviation, a),
                         a);
    }
  }
}

/// Hands the lift of a fault face of the configuration `Cfg` the operator of one side, in
/// whichever of the two shapes the face stores it (see FaultFluxLayout): the rotation of the
/// face together with the scalars at its points, or the matrix the two fold into.
template <typename Cfg, typename KernelT>
void bindFaultFluxOperands(KernelT& krnl, const Real<Cfg>* fluxSolver) {
  if constexpr (PointwiseFaultFlux<Cfg>) {
    using Layout = FaultFluxLayout<Cfg>;
    if constexpr (MayBeCurved<Cfg>) {
      krnl.TPoints = fluxSolver + Layout::RotationOffset;
    } else {
      krnl.T = fluxSolver + Layout::RotationOffset;
    }
    for (std::size_t coefficient = 0; coefficient < PointwiseFaultFluxCount<Cfg>; ++coefficient) {
      krnl.faultFluxCoefficients(coefficient) = fluxSolver + Layout::coefficientOffset(coefficient);
    }
  } else {
    krnl.fluxSolver = fluxSolver;
  }
}

/// Hands a kernel that takes the values at the points of a fault face into the coordinates of the
/// fault the rotation of the face (DRGodunovData::dataTinvT), or a batch of kernels those of their
/// faces: one for the face, or one per point where the face may be curved.
template <typename Cfg, typename KernelT, typename PtrT>
void bindFaultRotation(KernelT& krnl, PtrT rotation) {
  if constexpr (MayBeCurved<Cfg>) {
    krnl.TinvTPoints = rotation;
  } else {
    krnl.TinvT = rotation;
  }
}

/// The same as bindFaultFluxOperands for a batch, where the operands are offsets into what each
/// face stores.
template <typename Cfg, typename KernelT>
void bindFaultFluxOperandsBatched(KernelT& krnl, const Real<Cfg>** fluxSolvers) {
  if constexpr (PointwiseFaultFlux<Cfg>) {
    using Layout = FaultFluxLayout<Cfg>;
    if constexpr (MayBeCurved<Cfg>) {
      krnl.TPoints = fluxSolvers;
      krnl.extraOffset_TPoints = Layout::RotationOffset;
    } else {
      krnl.T = fluxSolvers;
      krnl.extraOffset_T = Layout::RotationOffset;
    }
    for (std::size_t coefficient = 0; coefficient < PointwiseFaultFluxCount<Cfg>; ++coefficient) {
      krnl.faultFluxCoefficients(coefficient) = fluxSolvers;
      krnl.extraOffset_faultFluxCoefficients(coefficient) = Layout::coefficientOffset(coefficient);
    }
  } else {
    krnl.fluxSolver = fluxSolvers;
  }
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STAROPERANDS_H_
