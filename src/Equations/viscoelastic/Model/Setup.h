// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_EQUATIONS_VISCOELASTIC_MODEL_SETUP_H_
#define SEISSOL_SRC_EQUATIONS_VISCOELASTIC_MODEL_SETUP_H_

#include "Equations/viscoelastic/Model/Datastructures.h"
#include "GeneratedCode/init.h"
#include "Kernels/Common.h"
#include "Model/Common.h"
#include "Numerical/Transformation.h"

#include <yateto.h>

namespace seissol::model {

/**
 * The parts of the setup that do not depend on how the solver lays out the
 * memory variables: the Riemann problem is the base material's, and the
 * anelastic coupling block is the same matrix either way. Only its
 * coefficient and how often it is written differ, and that is the solver's
 * business.
 */
template <std::size_t N>
struct MaterialSetup<ViscoElasticMaterial<N>>
    : public MaterialSetupDefaults<ViscoElasticMaterial<N>> {
  using MaterialT = ViscoElasticMaterial<N>;

  /// The flux of the base material alone. How the anelastic blocks are added
  /// on top -- once per mechanism weighted by its relaxation frequency, or
  /// once with the frequency held elsewhere -- is the solver's decision.
  template <typename T>
  static void getTransposedCoefficientMatrix(const MaterialT& material, std::size_t dim, T& matM) {
    MaterialSetup<ElasticMaterial>::getTransposedCoefficientMatrix(
        dynamic_cast<const ElasticMaterial&>(material), dim, matM);
  }

  /**
   * The source entries one relaxation mechanism contributes, as (row, column,
   * value) within its own block. Where the block ends up -- appended to the
   * quantity axis or in a tensor dimension of its own -- is the solver's
   * business, so it is handed a writer rather than a matrix.
   */
  template <typename F>
  static void forEachSourceEntry(const MaterialT& material, std::size_t mech, const F& write) {
    const double* theta = material.theta[mech];
    write(0, 0, theta[0]);
    write(1, 0, theta[1]);
    write(2, 0, theta[1]);
    write(0, 1, theta[1]);
    write(1, 1, theta[0]);
    write(2, 1, theta[1]);
    write(0, 2, theta[1]);
    write(1, 2, theta[1]);
    write(2, 2, theta[0]);
    write(3, 3, theta[2]);
    write(4, 4, theta[2]);
    write(5, 5, theta[2]);
  }

  template <typename Tloc, typename Tneigh>
  static void getTransposedGodunovState(const MaterialT& local,
                                        const MaterialT& neighbor,
                                        FaceType faceType,
                                        Tloc& qGodLocal,
                                        Tneigh& qGodNeighbor) {
    seissol::model::getTransposedGodunovState(dynamic_cast<const ElasticMaterial&>(local),
                                              dynamic_cast<const ElasticMaterial&>(neighbor),
                                              faceType,
                                              qGodLocal,
                                              qGodNeighbor);
  }
  template <typename T>
  static void getTransposedAnelasticCoefficientMatrix(double omega,
                                                      std::size_t dim,
                                                      std::size_t mech,
                                                      T& matM) {
    const auto col = MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
    switch (dim) {
    case 0:
      matM(6, col) = -omega;
      matM(7, col + 3) = -0.5 * omega;
      matM(8, col + 5) = -0.5 * omega;
      break;

    case 1:
      matM(7, col + 1) = -omega;
      matM(6, col + 3) = -0.5 * omega;
      matM(8, col + 4) = -0.5 * omega;
      break;

    case 2:
      matM(8, col + 2) = -omega;
      matM(7, col + 4) = -0.5 * omega;
      matM(6, col + 5) = -0.5 * omega;
      break;

    default:
      break;
    }
  }

  /**
   * The anelastic block of a correction of the flux, `qCorr` (transposed, cf.
   * getTransposedAnelasticCoefficientMatrix): what the correction does to the stresses, it does to
   * the strain as well, which the memory variables follow. They get the strain that belongs to the
   * stresses by the unrelaxed moduli.
   */
  template <typename T>
  static void
      addAnelasticCorrection(const MaterialT& material, double omega, std::size_t mech, T& qCorr) {
    const auto col = MaterialT::NumElasticQuantities + mech * MaterialT::NumberPerMechanism;
    // (a solid that stands for a fluid has no memory of the shear strain)
    const double deviatoric = testIfAcoustic(material.mu) ? 0 : omega / (2 * material.mu);
    const double volumetric = omega / (3 * material.lambda + 2 * material.mu);
    for (std::size_t row = 0; row < MaterialT::NumElasticQuantities; ++row) {
      const double mean = (qCorr(row, 0) + qCorr(row, 1) + qCorr(row, 2)) / 3.0;
      for (std::size_t i = 0; i < MaterialT::NumberPerMechanism; ++i) {
        const double isotropic = i < 3 ? mean : 0;
        qCorr(row, col + i) = deviatoric * (qCorr(row, i) - isotropic) + volumetric * isotropic;
      }
    }
  }
};

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC

#endif

} // namespace seissol::model

#endif // SEISSOL_SRC_EQUATIONS_VISCOELASTIC_MODEL_SETUP_H_
