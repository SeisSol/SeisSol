// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SETUP_H_

#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Solver/GodunovFaceFlux.h"
#include "WavePropagation/Solver/STP/Data.h"
#include "WavePropagation/Solver/STP/Solver.h"

#include <Eigen/Dense>
#include <algorithm>
#include <cstddef>
#include <yateto.h>

namespace seissol::model {

/// True if the predictor has to factorise this row separately.
template <typename MaterialT>
constexpr bool isStiffRow(std::size_t quantity) {
  return std::ranges::any_of(MaterialT::StiffSourceRows,
                             [quantity](const auto& row) { return row.quantity == quantity; });
}

template <typename Cfg, typename Tview>
inline void calcZinv(yateto::DenseTensorView<2, Real<Cfg>, unsigned>& zInv,
                     const Tview& sourceMatrix,
                     size_t quantity,
                     bool isStiff,
                     double timeStepWidth) {
  constexpr auto Order = Cfg::ConvergenceOrder;
  using Matrix = Eigen::Matrix<Real<Cfg>, Order, Order>;
  using Vector = Eigen::Matrix<Real<Cfg>, Order, 1>;

  Matrix matZ{init::Z<Cfg>::Values};
  // Only a stiff row carries a diagonal source entry. The check is not
  // cosmetic: for every other row the source matrix has no entry at
  // (quantity, quantity), so the lookup itself would be out of pattern.
  if (isStiff) {
    matZ -= timeStepWidth * sourceMatrix(quantity, quantity) * Matrix::Identity();
  }

  const auto solver = matZ.colPivHouseholderQr();
  for (std::size_t col = 0; col < Order; col++) {
    Vector rhs = Vector::Zero();
    rhs(col) = 1.0;
    const auto zInvCol = solver.solve(rhs);
    for (std::size_t row = 0; row < Order; row++) {
      // save as transposed
      zInv(col, row) = zInvCol(row);
    }
  }
}

/// Computes the inverses `Zinv` of the space-time predictor on construction: those of the
/// quantities from `Istart` to `Iend` - 1 for the time step `timeStepWidth`, back to back into
/// `zInvData`. A loop at compile time, as every member of the family of tensors has a view type of
/// its own.
template <typename Cfg, typename MaterialT, size_t Istart, size_t Iend, typename Tview>
struct ZInvInitializer {
  ZInvInitializer(Real<Cfg>* zInvData, const Tview& sourceMatrix, Real<Cfg> timeStepWidth) {
    auto zInv = init::Zinv<Cfg>::template view<Istart>::create(zInvData);
    calcZinv<Cfg>(zInv, sourceMatrix, Istart, isStiffRow<MaterialT>(Istart), timeStepWidth);
    if constexpr (Istart < Iend - 1) {
      auto* nextZInvData = zInvData + init::Zinv<Cfg>::size(Istart);
      ZInvInitializer<Cfg, MaterialT, Istart + 1, Iend, Tview>(
          nextZInvData, sourceMatrix, timeStepWidth);
    }
  };
};

/**
 * The space-time predictor factorises the stiff rows of the source term
 * separately, so the per-cell data holds the inverses that go with them and
 * the off-diagonal entries they feed back. Which rows those are comes from the
 * material.
 */
template <typename Cfg, typename MaterialT>
struct SolverSetup<kernels::solver::stp::Solver<Cfg>, MaterialT>
    : public SolverSetupDefaults<kernels::solver::stp::Solver<Cfg>, MaterialT>,
      public GodunovFaceFluxSetup<Cfg> {
  static void initializeSpecificLocalData(const MaterialT& material,
                                          double timeStepWidth,
                                          kernels::solver::stp::STPLocalData<Cfg>* localData) {
    auto sourceMatrix = init::ET<Cfg>::view::create(localData->sourceMatrix);
    sourceMatrix.setZero();
    MaterialSetup<MaterialT>::getTransposedSourceCoefficientTensor(material, sourceMatrix);

    ZInvInitializer<Cfg, MaterialT, 0, MaterialT::NumQuantities, decltype(sourceMatrix)>(
        localData->Zinv, sourceMatrix, timeStepWidth);

    static_assert(MaterialT::StiffSourceRows.size() ==
                      generated::Quantities<Cfg>::StiffSourceRowCount,
                  "the material and the generated kernels disagree on the stiff rows");
    for (std::size_t i = 0; i < MaterialT::StiffSourceRows.size(); ++i) {
      const auto& row = MaterialT::StiffSourceRows[i];
      localData->G[i] = sourceMatrix(row.quantity, row.target);
    }

    localData->typicalTimeStepWidth = timeStepWidth;
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SETUP_H_
