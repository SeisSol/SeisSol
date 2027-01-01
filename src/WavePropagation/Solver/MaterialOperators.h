// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_MATERIALOPERATORS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_MATERIALOPERATORS_H_

#include "Config.h"
#include "Core/Common/Constants.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/Setup.h" // IWYU pragma: export
#include "WavePropagation/Solver/SolverSelector.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>

// The operators of a material as the solver of a configuration lays them out, which join the
// physics of the materials (MaterialSetup) to the solvers (SolverSetup). The physics describes a
// material without a solver; the specializations of SolverSetup that this header gathers say how
// each solver lays it out.

namespace seissol::model {

namespace detail {

/// True if the groups have the kinds the codegen laid the tensors out for.
template <std::size_t N, std::size_t M>
constexpr bool kindsMatch(const std::array<QuantityGroup, N>& groups,
                          const std::array<QuantityKind, M>& kinds) {
  if constexpr (N != M) {
    return false;
  } else {
    for (std::size_t i = 0; i < N; ++i) {
      if (groups[i].kind != kinds[i]) {
        return false;
      }
    }
    return true;
  }
}

/// True if the solver of the configuration `Cfg` declares the coefficients that the codegen factors
/// the operator of a cell into (see FactoredStar), entry for entry.
template <typename Cfg>
constexpr bool coefficientsMatch() {
  if constexpr (FactoredStar<Cfg>) {
    using Setup = SolverSetup<kernels::SolverOf<Cfg>, MaterialOf<Cfg>>;
    return Setup::NumCoefficients == StarCoefficientCount<Cfg> &&
           std::ranges::equal(Setup::CoefficientOrigins,
                              generated::OperatorTables<Cfg>::SolverCoefficientOrigins);
  } else {
    return true;
  }
}

} // namespace detail

// The codegen and the material headers declare their groups and their coefficients
// independently -- the generator cannot read C++, and the material headers are not generated.
// This is what keeps the two from drifting apart: a disagreement becomes a
// compile error rather than a rotation matrix with blocks in the wrong places.
// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_CHECK_LAYOUT(Cfg)                                                                  \
  static_assert(detail::kindsMatch(MaterialOf<Cfg>::RotationGroups<kernels::SolverOf<Cfg>>,        \
                                   generated::Quantities<Cfg>::RotationGroupKinds),                \
                "the material's quantity groups disagree with the generated layout");              \
  static_assert(detail::kindsMatch(MaterialOf<Cfg>::InverseRotationGroups<kernels::SolverOf<Cfg>>, \
                                   generated::Quantities<Cfg>::InverseRotationGroupKinds),         \
                "the material's inverse quantity groups disagree with the generated layout");      \
  static_assert(detail::coefficientsMatch<Cfg>(),                                                  \
                "the solver's coefficients disagree with the generated layout");
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_CHECK_LAYOUT)
#undef SEISSOL_CHECK_LAYOUT

/// The operators of a material as the solver of the configuration `Cfg` lays them out.
template <typename Cfg, typename Tmaterial, typename Tmatrix>
void getTransposedCoefficientMatrix(const Tmaterial& material, unsigned dim, Tmatrix& matM) {
  SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getTransposedCoefficientMatrix(
      material, dim, matM);
}

template <typename Cfg, typename Tmaterial, typename T>
void getTransposedSourceCoefficientTensor(const Tmaterial& material, T& mE) {
  SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getTransposedSourceCoefficientTensor(material,
                                                                                       mE);
}

/// Builds the star matrix of one reference direction from the material's
/// scalar coefficients and the corresponding row of the Jacobian, so that a
/// cell can carry the two apart and put them together where the operator is
/// applied (FACTORED_STAR).
template <typename Cfg,
          typename Tmaterial,
          typename Tcoefficient,
          typename Tgradient,
          typename Tmatrix>
void assembleStarMatrix(const Tcoefficient* coefficients,
                        const Tgradient* gradient,
                        Tmatrix& starMatrix) {
  using Setup = SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>;
  static_assert(Setup::NumCoefficients > 0,
                "the material does not declare its coefficient decomposition");
  starMatrix.setZero();
  Setup::forEachCoefficientEntry([&](std::size_t coefficient,
                                     std::size_t dim,
                                     std::size_t row,
                                     std::size_t column,
                                     double factor) {
    starMatrix(row, column) += gradient[dim] * factor * coefficients[coefficient];
  });
}

/// The coefficients of the operator a cell applies, as the solver of `Cfg` composes them.
template <typename Cfg, typename Tmaterial>
auto getStarCoefficients(const Tmaterial& material) {
  return SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getCoefficients(material);
}

/// The same for the operator without material, A_d = W^-1 B_d (see WeightEntry).
template <typename Cfg, typename Tmaterial>
auto getUnweightedCoefficients(const Tmaterial& material) {
  return SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getUnweightedCoefficients(material);
}

/// The transposed coefficient matrix of one direction without material, B_d^T, in the layout of
/// getTransposedCoefficientMatrix.
template <typename Cfg, typename Tmaterial, typename Tmatrix>
void getTransposedUnweightedCoefficientMatrix(const Tmaterial& material,
                                              unsigned dim,
                                              Tmatrix& matM) {
  const auto coefficients = getUnweightedCoefficients<Cfg>(material);
  std::array<double, 3> gradient{};
  gradient[dim] = 1.0;
  assembleStarMatrix<Cfg, Tmaterial>(coefficients.data(), gradient.data(), matM);
}

/// The same for the source term the solver of `Cfg` applies.
template <typename Cfg, typename Tmaterial>
auto getSourceCoefficients(const Tmaterial& material) {
  return SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getSourceCoefficients(material);
}

template <typename Cfg, typename T>
void getPlaneWaveOperator(const T& material,
                          const double n[3],
                          std::complex<double> mdata[T::NumQuantities * T::NumQuantities]) {
  SolverSetup<kernels::SolverOf<Cfg>, T>::getPlaneWaveOperator(material, n, mdata);
}

/// Prepares the data the solver of the configuration `Cfg` keeps per cell.
template <typename Cfg, typename T>
void initializeSpecificLocalData(const T& material,
                                 double timeStepWidth,
                                 typename kernels::SolverOf<Cfg>::LocalData* localData) {
  SolverSetup<kernels::SolverOf<Cfg>, T>::initializeSpecificLocalData(
      material, timeStepWidth, localData);
}

/// The source term of a cell whose material varies inside it, for a solver that solves a system
/// with it once for the cell (NodalSourceDeviation): the data of the solver take one source term
/// for all of the cell, and `deviation` what each of the `samples`, the materials at the sample
/// points, deviates from that. After initializeSpecificLocalData, whose source term is that of one
/// material.
template <typename Cfg, typename SamplesT, typename DeviationT>
void splitSource(const SamplesT& samples,
                 double timeStepWidth,
                 DeviationT& deviation,
                 typename kernels::SolverOf<Cfg>::LocalData* localData) {
  SolverSetup<kernels::SolverOf<Cfg>, MaterialOf<Cfg>>::splitSource(
      samples, timeStepWidth, deviation, localData);
}

template <typename Cfg, typename T>
void initializeSpecificNeighborData(const T& material,
                                    typename kernels::SolverOf<Cfg>::NeighborData* neighborData) {
  SolverSetup<kernels::SolverOf<Cfg>, T>::initializeSpecificNeighborData(material, neighborData);
}

/// Tinv of getFaceRotationMatrix alone, into a matrix of its shape of any datatype.
template <typename Cfg, typename InverseViewT>
void getInverseFaceRotationMatrix(const CoordinateT& normal,
                                  const CoordinateT& tangent1,
                                  const CoordinateT& tangent2,
                                  InverseViewT& matTinv) {
  detail::writeRotationBlocks<true>(
      MaterialOf<Cfg>::template InverseRotationGroups<kernels::SolverOf<Cfg>>,
      normal,
      tangent1,
      tangent2,
      matTinv);
}

/**
 * Assembles the face rotation from the material's group declaration.
 *
 * T and Tinv do not always span the same quantities. A solver that keeps the
 * mechanism index in a separate tensor dimension needs the forward rotation to
 * reach one anelastic block, because the flux solver contracts over it, but
 * never applies the inverse there -- so Tinv covers the primary quantities
 * alone and is correspondingly smaller. Each therefore follows its own group
 * list.
 *
 * The inverse is not the transpose for a symmetric second-order tensor, the
 * Voigt weights differ, so each kind supplies a forward and an inverse writer.
 */
template <typename Cfg>
void getFaceRotationMatrix(const CoordinateT& normal,
                           const CoordinateT& tangent1,
                           const CoordinateT& tangent2,
                           typename init::T<Cfg>::view::type& matT,
                           typename init::Tinv<Cfg>::view::type& matTinv) {
  using MaterialT = MaterialOf<Cfg>;
  using SolverT = kernels::SolverOf<Cfg>;
  detail::writeRotationBlocks<false>(
      MaterialT::template RotationGroups<SolverT>, normal, tangent1, tangent2, matT);
  getInverseFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, matTinv);
}

template <typename Cfg>
void getFaceRotationMatrix(const Eigen::Vector3d& normal,
                           const Eigen::Vector3d& tangent1,
                           const Eigen::Vector3d& tangent2,
                           typename init::T<Cfg>::view::type& matT,
                           typename init::Tinv<Cfg>::view::type& matTinv) {
  const CoordinateT n = {normal(0), normal(1), normal(2)};
  const CoordinateT s = {tangent1(0), tangent1(1), tangent1(2)};
  const CoordinateT t = {tangent2(0), tangent2(1), tangent2(2)};
  getFaceRotationMatrix<Cfg>(n, s, t, matT, matTinv);
}

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_MATERIALOPERATORS_H_
