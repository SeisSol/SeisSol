// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SETUP_H_

#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"

#include <array>
#include <complex>
#include <cstddef>
#include <yateto.h>

namespace seissol::model {

/**
 * The memory variables live in a tensor dimension of their own, so the star
 * matrix carries a single anelastic block and the relaxation frequencies are
 * held separately. Nothing of that is visible in the material's description of
 * itself: it supplies one coupling block and one source prototype, and what
 * follows is this solver's arithmetic.
 */
template <typename MaterialT>
struct SolverSetup<kernels::solver::linearckanelastic::Solver, MaterialT>
    : public SolverSetupDefaults<kernels::solver::linearckanelastic::Solver, MaterialT> {
  /// The material's coefficients, plus a trailing one that is always one: the
  /// single coupling block enters with unit weight, since the relaxation
  /// frequencies are held in w rather than in the flux.
  static constexpr std::size_t NumCoefficients =
      MaterialSetup<MaterialT>::NumCoefficients + (MaterialT::Mechanisms > 0 ? 1 : 0);

  /// The material's are fields; the trailing unit weight is not a field at
  /// all, so a cell does not have to carry it.
  static constexpr std::array<CoefficientOrigin, NumCoefficients> CoefficientOrigins = [] {
    std::array<CoefficientOrigin, NumCoefficients> origins{};
    const auto base = materialCoefficientOrigins<MaterialT>();
    for (std::size_t i = 0; i < base.size(); ++i) {
      origins[i] = base[i];
    }
    if constexpr (MaterialT::Mechanisms > 0) {
      origins[base.size()] = CoefficientOrigin::Global;
    }
    return origins;
  }();

  static std::array<double, NumCoefficients> getCoefficients(const MaterialT& material) {
    std::array<double, NumCoefficients> coefficients{};
    const auto base = MaterialSetup<MaterialT>::getCoefficients(material);
    for (std::size_t i = 0; i < base.size(); ++i) {
      coefficients[i] = base[i];
    }
    if constexpr (MaterialT::Mechanisms > 0) {
      coefficients[base.size()] = 1.0;
    }
    return coefficients;
  }

  /// The same for the operator without material (see WeightEntry). The coupling block keeps its
  /// unit weight: it carries no material.
  static std::array<double, NumCoefficients> getUnweightedCoefficients(const MaterialT& material) {
    std::array<double, NumCoefficients> coefficients{};
    const auto base = MaterialSetup<MaterialT>::getUnweightedCoefficients(material);
    for (std::size_t i = 0; i < base.size(); ++i) {
      coefficients[i] = base[i];
    }
    if constexpr (MaterialT::Mechanisms > 0) {
      coefficients[base.size()] = 1.0;
    }
    return coefficients;
  }

  template <typename F>
  static void forEachCoefficientEntry(const F& write) {
    for (const auto& entry : MaterialSetup<MaterialT>::CoefficientEntries) {
      write(entry.coefficient, entry.dim, entry.row, entry.column, entry.factor);
    }
    if constexpr (MaterialT::Mechanisms > 0) {
      for (const auto& entry : MaterialSetup<MaterialT>::AnelasticEntries) {
        write(MaterialSetup<MaterialT>::NumCoefficients,
              entry.dim,
              entry.row,
              MaterialT::NumElasticQuantities + entry.columnOffset,
              entry.factor);
      }
    }
  }

  /// A single anelastic block with unit weight: the relaxation frequencies
  /// are held in w, not folded into the flux. A material without relaxation
  /// (e.g. when the impedance of another material is computed) has none.
  template <typename T>
  static void getTransposedCoefficientMatrix(const MaterialT& material, std::size_t dim, T& matM) {
    MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(material, dim, matM);
    if constexpr (MaterialT::Mechanisms > 0) {
      MaterialSetup<MaterialT>::getTransposedAnelasticCoefficientMatrix(1.0, dim, 0, matM);
    }
  }

  /// E(i, mech, j): the prototype in its own tensor dimension, with the
  /// relaxation held separately in w.
  template <typename T>
  static void getTransposedSourceCoefficientTensor(const MaterialT& material, T& E) {
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      MaterialSetup<MaterialT>::forEachSourceEntry(
          material, mech, [&](std::size_t i, std::size_t j, double value) {
            E(i, mech, j) = value;
          });
    }
  }

  static void getPlaneWaveOperator(
      const MaterialT& material,
      const double n[3],
      std::complex<double> Mdata[MaterialT::NumQuantities * MaterialT::NumQuantities]) {
    yateto::DenseTensorView<2, std::complex<double>> M(
        Mdata, {MaterialT::NumQuantities, MaterialT::NumQuantities});
    M.setZero();

    double data[MaterialT::NumQuantities * MaterialT::NumQuantities];
    yateto::DenseTensorView<2, double> Coeff(data,
                                             {MaterialT::NumQuantities, MaterialT::NumQuantities});

    for (std::size_t d = 0; d < 3; ++d) {
      Coeff.setZero();
      MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(material, d, Coeff);
      for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
        MaterialSetup<MaterialT>::getTransposedAnelasticCoefficientMatrix(
            material.omega[mech], d, mech, Coeff);
      }

      for (std::size_t i = 0; i < MaterialT::NumQuantities; ++i) {
        for (std::size_t j = 0; j < MaterialT::NumQuantities; ++j) {
          M(i, j) += n[d] * Coeff(j, i);
        }
      }
    }
    double Edata[MaterialT::NumQuantities * MaterialT::NumQuantities];
    yateto::DenseTensorView<3, double> E(Edata, tensor::E::Shape);
    E.setZero();
    getTransposedSourceCoefficientTensor(material, E);
    Coeff.setZero();
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      std::size_t offset = MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
      for (std::size_t i = 0; i < tensor::E::Shape[0]; ++i) {
        for (std::size_t j = 0; j < tensor::E::Shape[2]; ++j) {
          Coeff(offset + i, j) = E(i, mech, j);
        }
      }
    }

    // E' = diag(-omega_1 I, ..., -omega_L I)
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      std::size_t offset = MaterialT::NumElasticQuantities + MaterialT::NumberPerMechanism * mech;
      yateto::DenseTensorView<2, double> ETblock(
          data + offset + offset * MaterialT::NumQuantities,
          {MaterialT::NumQuantities, MaterialT::NumberPerMechanism});
      for (std::size_t i = 0; i < MaterialT::NumberPerMechanism; ++i) {
        ETblock(i, i) = -material.omega[mech];
      }
    }

    for (std::size_t i = 0; i < MaterialT::NumQuantities; ++i) {
      for (std::size_t j = 0; j < MaterialT::NumQuantities; ++j) {
        M(i, j) -= std::complex<double>(0.0, Coeff(j, i));
      }
    }
  }
  /// The source of every mechanism. The relaxation frequency is not among
  /// them: this solver keeps it in w and W, outside the source term.
  static constexpr std::size_t SourcePerMechanism = MaterialSetup<MaterialT>::NumSourceCoefficients;
  static constexpr std::size_t NumSourceCoefficients = SourcePerMechanism * MaterialT::Mechanisms;

  static std::array<double, NumSourceCoefficients>
      getSourceCoefficients(const MaterialT& material) {
    std::array<double, NumSourceCoefficients> coefficients{};
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      const auto block = MaterialSetup<MaterialT>::getSourceCoefficients(material, mech);
      for (std::size_t i = 0; i < block.size(); ++i) {
        coefficients[mech * SourcePerMechanism + i] = block[i];
      }
    }
    return coefficients;
  }

  /// The entries carry the mechanism as an index of its own, so the callback
  /// takes one more than the folded form does.
  template <typename F>
  static void forEachSourceCoefficientEntry(const F& write) {
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      for (const auto& entry : MaterialSetup<MaterialT>::SourceEntries) {
        write(mech * SourcePerMechanism + entry.coefficient,
              entry.row,
              mech,
              entry.column,
              entry.factor);
      }
    }
  }

  static void initializeSpecificLocalData(const MaterialT& material,
                                          double timeStepWidth,
                                          typename MaterialT::Solver::LocalData* localData) {
    auto E = init::E::view::create(localData->E);
    E.setZero();
    getTransposedSourceCoefficientTensor(material, E);

    auto w = init::w::view::create(localData->w);
    auto W = init::W::view::create(localData->W);
    W.setZero();
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      w(mech) = material.omega[mech];
      W(mech, mech) = -material.omega[mech];
    }
  }
  static void
      initializeSpecificNeighborData(const MaterialT& localMaterial,
                                     typename MaterialT::Solver::NeighborData* neighborData) {
    // We only need the local omegas
    auto w = init::w::view::create(neighborData->w);
    for (std::size_t mech = 0; mech < MaterialT::Mechanisms; ++mech) {
      w(mech) = localMaterial.omega[mech];
    }
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SETUP_H_
