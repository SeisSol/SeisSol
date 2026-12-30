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
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/Setup.h"

#include <cstddef>
#include <yateto.h>

namespace seissol::kernels {

namespace internal {
/// Whether the coefficients the generator works out for the operator of the configuration `Cfg`
/// (GeneratedCode/coefficients.h, for the one configuration of a build that factors the star)
/// agree entry for entry with the declaration of its solver.
template <typename Cfg>
constexpr bool originsAgree() {
  // a build that does not factor the star carries no coefficients, and the generator emits an
  // empty table for it
  if (generated::OperatorTables<Cfg>::SolverCoefficientOrigins.empty()) {
    return true;
  }
  using Setup = model::SolverSetup<SolverOf<Cfg>, model::MaterialOf<Cfg>>;
  constexpr auto Declared = Setup::CoefficientOrigins;
  if (Declared.size() != generated::OperatorTables<Cfg>::SolverCoefficientOrigins.size()) {
    return false;
  }
  for (std::size_t i = 0; i < Declared.size(); ++i) {
    if (Declared[i] != generated::OperatorTables<Cfg>::SolverCoefficientOrigins[i]) {
      return false;
    }
  }
  return true;
}

/// Checks the coefficients of the factored star of the configuration `Cfg` against its solver.
template <typename Cfg>
constexpr void checkFactoredStar() {
  if constexpr (FactoredStar<Cfg>) {
    using Setup = model::SolverSetup<SolverOf<Cfg>, model::MaterialOf<Cfg>>;
    static_assert(StarCoefficientCount<Cfg> == Setup::NumCoefficients,
                  "the generated coefficient count and the solver's declaration disagree");
    static_assert(originsAgree<Cfg>(),
                  "the generated coefficient origins and the solver's declaration disagree");
  }
}
} // namespace internal

/// Hands a kernel the operator of a cell of the configuration `Cfg`, in whichever of the two shapes
/// the cell carries it.
template <typename Cfg, typename KernelT, typename LocalIntegrationT>
void bindStarOperands(KernelT& krnl, const LocalIntegrationT& localIntegration) {
  internal::checkFactoredStar<Cfg>();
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

/// Hands the kernel that applies the inverse weight of the medium (kernel::weightAdjust) what the
/// material of the cell says at its sample points: the coefficients of its operator, of which the
/// weight reads the material's own; and where a cell may be curved, the 1 / J the weight carries
/// at those points on top (see initializer::CurvedCell::setWeightScale).
template <typename KernelT, typename Cfg, template <typename> class LocalIntegrationT>
void bindWeightOperands(KernelT& krnl, const LocalIntegrationT<Cfg>& localIntegration) {
  for (std::size_t a = 0; a < StarCoefficientCount<Cfg>; ++a) {
    krnl.nodalCoefficients(a) = localIntegration.materialCoefficients[a];
  }
  if constexpr (Curvilinear<Cfg>) {
    krnl.weightScale = localIntegration.weightScale;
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
  internal::checkFactoredStar<Cfg>();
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

/// The same as bindWeightOperands for a batch, where the operands are offsets into the cells
/// rather than pointers.
template <typename Cfg, typename KernelT>
void bindWeightOperandsBatched(KernelT& krnl, const Real<Cfg>** localIntegrationPtrs) {
  using real = Real<Cfg>;
  using Data = LocalIntegrationData<Cfg>;
  SEISSOL_ARRAY_OFFSET_ASSERT(Data, materialCoefficients);
  for (std::size_t a = 0; a < StarCoefficientCount<Cfg>; ++a) {
    krnl.nodalCoefficients(a) = localIntegrationPtrs;
    krnl.extraOffset_nodalCoefficients(a) = SEISSOL_ARRAY_OFFSET(Data, materialCoefficients, a);
  }
  if constexpr (Curvilinear<Cfg>) {
    krnl.weightScale = localIntegrationPtrs;
    krnl.extraOffset_weightScale = SEISSOL_OFFSET(Data, weightScale);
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

namespace internal {
/// Where the scalars of one flux coefficient of one face start in the data of a cell, in reals.
template <typename DataT, typename RealT>
constexpr std::size_t fluxCoefficientOffset(std::size_t face, std::size_t coefficient) {
  using real = RealT;
  constexpr std::size_t PerCoefficient = sizeof(DataT::fluxCoefficients[0][0]) / sizeof(real);
  return SEISSOL_ARRAY_OFFSET(DataT, fluxCoefficients, face) + coefficient * PerCoefficient;
}
} // namespace internal

/// What the correctors of the four faces of a cell apply to the jumps of their traces, for a batch
/// of the kernel that takes the four at once (see bindCorrectorOperands), from the cell's own data:
/// each face the rotation of the face and its scalars, the normal and the matrices at its points,
/// or the matrix of the cell's own side.
template <typename Cfg, typename KernelT>
void bindFaceCorrectorOperandsBatched(KernelT& krnl,
                                      const recording::BatchData<Real<Cfg>>& localIntegration) {
  using real = Real<Cfg>;
  using Data = LocalIntegrationData<Cfg>;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if constexpr (NodalFlux<Cfg>) {
      SEISSOL_ARRAY_OFFSET_ASSERT(Data, faceRotation);
      SEISSOL_ARRAY_OFFSET_ASSERT(Data, fluxCoefficients);
      SEISSOL_BIND_BATCH(
          krnl, faceT, localIntegration, SEISSOL_ARRAY_OFFSET(Data, faceRotation, face), face);
      for (std::size_t coefficient = 0; coefficient < FluxCoefficientCount<Cfg>; ++coefficient) {
        const auto offset = internal::fluxCoefficientOffset<Data, real>(face, coefficient);
        SEISSOL_BIND_BATCH(krnl, faceFluxCoefficients, localIntegration, offset, face, coefficient);
      }
    } else if constexpr (InterfaceFlux<Cfg>) {
      SEISSOL_ARRAY_OFFSET_ASSERT(Data, faceNormal);
      SEISSOL_ARRAY_OFFSET_ASSERT(Data, interfaceFlux);
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        const auto offset = SEISSOL_ARRAY_OFFSET(Data, faceNormal, face) + d * FluxFaceNodes<Cfg>;
        SEISSOL_BIND_BATCH(krnl, faceNormals, localIntegration, offset, face, d);
      }
      SEISSOL_BIND_BATCH(krnl,
                         faceInterfaceFlux,
                         localIntegration,
                         SEISSOL_ARRAY_OFFSET(Data, interfaceFlux, face),
                         face);
      if constexpr (InterfaceSkin<Cfg>) {
        SEISSOL_ARRAY_OFFSET_ASSERT(Data, interfaceSkin);
        SEISSOL_BIND_BATCH(krnl,
                           faceInterfaceSkin,
                           localIntegration,
                           SEISSOL_ARRAY_OFFSET(Data, interfaceSkin, face),
                           face);
      }
    } else {
      SEISSOL_ARRAY_OFFSET_ASSERT(Data, nApNm1);
      SEISSOL_BIND_BATCH(
          krnl, faceAplusT, localIntegration, SEISSOL_ARRAY_OFFSET(Data, nApNm1, face), face);
    }
  }
}

/// Hands the kernel that takes the flux of the four faces of a cell from the numbers of their waves
/// (FactoredFlux) those of the cells of a batch, from their own data.
template <typename Cfg, typename KernelT>
void bindFluxNumbersBatched(KernelT& krnl,
                            const recording::BatchData<Real<Cfg>>& localIntegration) {
  using real = Real<Cfg>;
  using Data = LocalIntegrationData<Cfg>;
  SEISSOL_ARRAY_OFFSET_ASSERT(Data, faceFluxNumbers);
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    SEISSOL_BIND_BATCH(krnl,
                       faceFluxNumbers,
                       localIntegration,
                       SEISSOL_ARRAY_OFFSET(Data, faceFluxNumbers, face),
                       face);
  }
  SEISSOL_OFFSET_ASSERT(Data, cellFluxNumbers);
  SEISSOL_BIND_BATCH(
      krnl, cellFluxNumbers, localIntegration, SEISSOL_OFFSET(Data, cellFluxNumbers));
}

/// Hands the lift of a fault face of the configuration `Cfg` the operator of one side, in
/// whichever of the two shapes the face stores it (see FaultFluxLayout): the rotation of the
/// face together with the scalars at its points, or the matrix the two fold into.
template <typename Cfg, typename KernelT>
void bindFaultFluxOperands(KernelT& krnl, const Real<Cfg>* fluxSolver) {
  if constexpr (NodalFaultFlux<Cfg>) {
    using Layout = FaultFluxLayout<Cfg>;
    if constexpr (Curvilinear<Cfg>) {
      krnl.TPoints = fluxSolver + Layout::RotationOffset;
    } else {
      krnl.T = fluxSolver + Layout::RotationOffset;
    }
    for (std::size_t coefficient = 0; coefficient < FaultFluxCoefficientCount<Cfg>; ++coefficient) {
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
  if constexpr (Curvilinear<Cfg>) {
    krnl.TinvTPoints = rotation;
  } else {
    krnl.TinvT = rotation;
  }
}

/// The same as bindFaultFluxOperands for a batch, where the operands are offsets into what each
/// face stores.
template <typename Cfg, typename KernelT>
void bindFaultFluxOperandsBatched(KernelT& krnl, const Real<Cfg>** fluxSolvers) {
  if constexpr (NodalFaultFlux<Cfg>) {
    using Layout = FaultFluxLayout<Cfg>;
    if constexpr (Curvilinear<Cfg>) {
      krnl.TPoints = fluxSolvers;
      krnl.extraOffset_TPoints = Layout::RotationOffset;
    } else {
      krnl.T = fluxSolvers;
      krnl.extraOffset_T = Layout::RotationOffset;
    }
    for (std::size_t coefficient = 0; coefficient < FaultFluxCoefficientCount<Cfg>; ++coefficient) {
      krnl.faultFluxCoefficients(coefficient) = fluxSolvers;
      krnl.extraOffset_faultFluxCoefficients(coefficient) = Layout::coefficientOffset(coefficient);
    }
  } else {
    krnl.fluxSolver = fluxSolvers;
  }
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STAROPERANDS_H_
