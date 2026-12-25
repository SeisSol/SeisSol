// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_SETUP_H_

#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Solver/GodunovFaceFlux.h"
#include "WavePropagation/Solver/LinearCK/Data.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace seissol::model {

/**
 * The memory variables, where there are any, sit in Q alongside the elastic
 * quantities. The whole system is therefore one operator, and the source term
 * is one matrix over all of it -- which is why the plane wave operator needs
 * nothing beyond the defaults.
 */
template <typename Cfg, typename MaterialT>
struct SolverSetup<kernels::solver::linearck::Solver<Cfg>, MaterialT>
    : public SolverSetupDefaults<kernels::solver::linearck::Solver<Cfg>, MaterialT>,
      public GodunovFaceFluxSetup<Cfg> {
  /// The material's coefficients, then the weight of the coupling block of every mechanism: its
  /// relaxation frequency.
  static constexpr std::size_t NumCoefficients =
      MaterialSetup<MaterialT>::NumCoefficients + MaterialT::Mechanisms;

  /// The material's are fields; the relaxation frequencies follow the frequency band of the run, so
  /// they are the same in every cell.
  static constexpr std::array<CoefficientOrigin, NumCoefficients> CoefficientOrigins = [] {
    std::array<CoefficientOrigin, NumCoefficients> origins{};
    origins.fill(CoefficientOrigin::Global);
    const auto base = materialCoefficientOrigins<MaterialT>();
    for (std::size_t i = 0; i < base.size(); ++i) {
      origins[i] = base[i];
    }
    return origins;
  }();

  static std::array<double, NumCoefficients> getCoefficients(const MaterialT& material) {
    std::array<double, NumCoefficients> coefficients{};
    std::ranges::copy(MaterialSetup<MaterialT>::getCoefficients(material), coefficients.begin());
    if constexpr (MaterialT::Mechanisms > 0) {
      std::copy_n(material.omega,
                  MaterialT::Mechanisms,
                  coefficients.begin() + MaterialSetup<MaterialT>::NumCoefficients);
    }
    return coefficients;
  }

  /// The same for the operator without material (see WeightEntry). The coupling blocks enter with
  /// one: the relaxation frequencies come with the inverse weight, which has them on the diagonal
  /// of the memory variables (the kernel weightAdjust).
  static std::array<double, NumCoefficients> getUnweightedCoefficients(const MaterialT& material) {
    std::array<double, NumCoefficients> coefficients{};
    coefficients.fill(1.0);
    std::ranges::copy(MaterialSetup<MaterialT>::getUnweightedCoefficients(material),
                      coefficients.begin());
    return coefficients;
  }

  template <typename F>
  static void forEachCoefficientEntry(const F& write) {
    for (const auto& entry : MaterialSetup<MaterialT>::CoefficientEntries) {
      write(entry.coefficient, entry.dim, entry.row, entry.column, entry.factor);
    }
    if constexpr (MaterialT::Mechanisms > 0) {
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        const std::size_t offset =
            MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
        for (const auto& entry : MaterialSetup<MaterialT>::AnelasticEntries) {
          write(MaterialSetup<MaterialT>::NumCoefficients + mech,
                entry.dim,
                entry.row,
                offset + entry.columnOffset,
                entry.factor);
        }
      }
    }
  }

  /// One anelastic block per mechanism, each weighted by its own relaxation
  /// frequency, because the memory variables share the quantity axis.
  template <typename T>
  static void getTransposedCoefficientMatrix(const MaterialT& material, std::size_t dim, T& matM) {
    MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(material, dim, matM);
    if constexpr (MaterialT::Mechanisms > 0) {
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        MaterialSetup<MaterialT>::getTransposedAnelasticCoefficientMatrix(
            material.omega[mech], dim, mech, matM);
      }
    }
  }

  /// E^T = [E_1^T ... E_L^T] stacked below the elastic quantities, with the
  /// relaxation on the diagonal.
  /// The source of every mechanism, each with its own relaxation frequency on
  /// the diagonal: the material's scalars per block, then that frequency.
  static constexpr std::size_t SourcePerMechanism =
      MaterialSetup<MaterialT>::NumSourceCoefficients + 1;
  static constexpr std::size_t NumSourceCoefficients =
      MaterialT::Mechanisms > 0 ? SourcePerMechanism * MaterialT::Mechanisms
                                : MaterialSetup<MaterialT>::NumSourceCoefficients;

  static std::array<double, NumSourceCoefficients>
      getSourceCoefficients(const MaterialT& material) {
    std::array<double, NumSourceCoefficients> coefficients{};
    if constexpr (MaterialT::Mechanisms == 0) {
      if constexpr (NumSourceCoefficients > 0) {
        coefficients = MaterialSetup<MaterialT>::getSourceCoefficients(material, 0);
      }
    } else {
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        const auto block = MaterialSetup<MaterialT>::getSourceCoefficients(material, mech);
        for (std::size_t i = 0; i < block.size(); ++i) {
          coefficients[mech * SourcePerMechanism + i] = block[i];
        }
        coefficients[mech * SourcePerMechanism + block.size()] = material.omega[mech];
      }
    }
    return coefficients;
  }

  template <typename F>
  static void forEachSourceCoefficientEntry(const F& write) {
    if constexpr (MaterialT::Mechanisms == 0) {
      SolverSetupDefaults<kernels::solver::linearck::Solver<Cfg>,
                          MaterialT>::forEachSourceCoefficientEntry(write);
    } else {
      constexpr std::size_t PerBlock = MaterialSetup<MaterialT>::NumSourceCoefficients;
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        const std::size_t offset =
            MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
        for (const auto& entry : MaterialSetup<MaterialT>::SourceEntries) {
          write(mech * SourcePerMechanism + entry.coefficient,
                offset + entry.row,
                entry.column,
                entry.factor);
        }
        for (std::size_t i = 0; i < MaterialT::NumberPerMechanism; ++i) {
          write(mech * SourcePerMechanism + PerBlock, offset + i, offset + i, -1.0);
        }
      }
    }
  }

  template <typename T>
  static void getTransposedSourceCoefficientTensor(const MaterialT& material, T& sourceMatrix) {
    sourceMatrix.setZero();
    if constexpr (MaterialT::Mechanisms == 0) {
      MaterialSetup<MaterialT>::getTransposedSourceCoefficientTensor(material, sourceMatrix);
      return;
    } else {
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        const std::size_t offset =
            MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
        MaterialSetup<MaterialT>::forEachSourceEntry(
            material, mech, [&](std::size_t i, std::size_t j, double value) {
              sourceMatrix(offset + i, j) = value;
            });
        for (std::size_t i = 0; i < MaterialT::NumberPerMechanism; ++i) {
          sourceMatrix(offset + i, offset + i) = -material.omega[mech];
        }
      }
    }
  }

  static void
      initializeSpecificLocalData(const MaterialT& material,
                                  double /*timeStepWidth*/,
                                  kernels::solver::linearck::LinearLocalData<Cfg>* localData) {
    auto sourceMatrix = init::ET<Cfg>::view::create(localData->sourceMatrix);
    sourceMatrix.setZero();
    getTransposedSourceCoefficientTensor(material, sourceMatrix);
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_SETUP_H_
