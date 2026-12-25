// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_SETUP_H_

#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/viscoelastic/Datastructures.h"

#include <array>
#include <cstddef>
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

  /// The boundary conditions are those of the base material, with what they ask of a cell: the
  /// attenuation acts inside the cells.
  static constexpr FaceTypeSupport supportsFaceType(FaceType faceType) {
    return MaterialSetup<ElasticMaterial>::supportsFaceType(faceType);
  }

  static constexpr FaceTypeSupport cellRequirementForFaceType(FaceType faceType) {
    return MaterialSetup<ElasticMaterial>::cellRequirementForFaceType(faceType);
  }

  static bool cellMeetsFaceType(FaceType faceType, const MaterialT& material) {
    return MaterialSetup<ElasticMaterial>::cellMeetsFaceType(faceType, material);
  }

  /// The flux is the base material's, and so is its decomposition.
  static constexpr std::size_t NumCoefficients = MaterialSetup<ElasticMaterial>::NumCoefficients;
  static constexpr auto CoefficientEntries = MaterialSetup<ElasticMaterial>::CoefficientEntries;

  static std::array<double, NumCoefficients> getCoefficients(const MaterialT& material) {
    return MaterialSetup<ElasticMaterial>::getCoefficients(
        dynamic_cast<const ElasticMaterial&>(material));
  }

  /// The inverse weight is the base material's as well (see WeightEntry). It reaches the elastic
  /// quantities alone: the memory variables take the strain rate times the relaxation frequency,
  /// which carries no material.
  static constexpr auto WeightEntries = MaterialSetup<ElasticMaterial>::WeightEntries;

  static std::array<double, NumCoefficients> getUnweightedCoefficients(const MaterialT& material) {
    return MaterialSetup<ElasticMaterial>::getUnweightedCoefficients(
        dynamic_cast<const ElasticMaterial&>(material));
  }

  /// The coupling block one mechanism contributes, with its columns relative
  /// to that mechanism's block. The weight is the solver's to supply.
  static constexpr auto AnelasticEntries = generated::ViscoElasticAnelasticEntries;

  /// The three theta values of one relaxation mechanism.
  static constexpr std::size_t NumSourceCoefficients = generated::ViscoElasticNumSourceCoefficients;

  static std::array<double, NumSourceCoefficients> getSourceCoefficients(const MaterialT& material,
                                                                         std::size_t mech) {
    return {material.theta[mech][0], material.theta[mech][1], material.theta[mech][2]};
  }

  static constexpr auto SourceEntries = generated::ViscoElasticSourceEntries;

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
};

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC

#endif

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_SETUP_H_
