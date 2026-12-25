// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_SETUP_H_

#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/viscoacoustic/Datastructures.h"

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
struct MaterialSetup<ViscoAcousticMaterial<N>>
    : public MaterialSetupDefaults<ViscoAcousticMaterial<N>> {
  using MaterialT = ViscoAcousticMaterial<N>;

  /// The boundary conditions are those of the base material: the attenuation acts inside the cells.
  static constexpr FaceTypeSupport supportsFaceType(FaceType faceType) {
    return MaterialSetup<AcousticMaterial>::supportsFaceType(faceType);
  }

  /// The flux of the base material alone. How the anelastic blocks are added
  /// on top -- once per mechanism weighted by its relaxation frequency, or
  /// once with the frequency held elsewhere -- is the solver's decision.
  /// The flux is the base material's, and so is its decomposition.
  static constexpr std::size_t NumCoefficients = MaterialSetup<AcousticMaterial>::NumCoefficients;
  static constexpr auto CoefficientEntries = MaterialSetup<AcousticMaterial>::CoefficientEntries;

  static std::array<double, NumCoefficients> getCoefficients(const MaterialT& material) {
    return MaterialSetup<AcousticMaterial>::getCoefficients(
        dynamic_cast<const AcousticMaterial&>(material));
  }

  /// The inverse weight is the base material's as well (see WeightEntry). It reaches the pressure
  /// and the velocity alone: the memory variables take the rate of the compression times the
  /// relaxation frequency, which carries no material.
  static constexpr auto WeightEntries = MaterialSetup<AcousticMaterial>::WeightEntries;

  static std::array<double, NumCoefficients> getUnweightedCoefficients(const MaterialT& material) {
    return MaterialSetup<AcousticMaterial>::getUnweightedCoefficients(
        dynamic_cast<const AcousticMaterial&>(material));
  }

  /// The coupling block one mechanism contributes, with its column relative
  /// to that mechanism's block. The weight is the solver's to supply.
  static constexpr auto AnelasticEntries = generated::ViscoAcousticAnelasticEntries;

  /// The single theta value of one relaxation mechanism.
  static constexpr std::size_t NumSourceCoefficients =
      generated::ViscoAcousticNumSourceCoefficients;

  static std::array<double, NumSourceCoefficients> getSourceCoefficients(const MaterialT& material,
                                                                         std::size_t mech) {
    return {material.theta[mech][0]};
  }

  static constexpr auto SourceEntries = generated::ViscoAcousticSourceEntries;

  template <typename T>
  static void getTransposedCoefficientMatrix(const MaterialT& material, std::size_t dim, T& matM) {
    MaterialSetup<AcousticMaterial>::getTransposedCoefficientMatrix(
        dynamic_cast<const AcousticMaterial&>(material), dim, matM);
  }

  /**
   * The source entries one relaxation mechanism contributes, as (row, column,
   * value) within its own block. Where the block ends up -- appended to the
   * quantity axis or in a tensor dimension of its own -- is the solver's
   * business, so it is handed a writer rather than a matrix.
   */
  template <typename F>
  static void forEachSourceEntry(const MaterialT& material, std::size_t mech, const F& write) {
    write(0, 0, material.theta[mech][0]);
  }

  template <typename Tloc, typename Tneigh>
  static void getTransposedGodunovState(const MaterialT& local,
                                        const MaterialT& neighbor,
                                        FaceType faceType,
                                        Tloc& qGodLocal,
                                        Tneigh& qGodNeighbor) {
    seissol::model::getTransposedGodunovState(dynamic_cast<const AcousticMaterial&>(local),
                                              dynamic_cast<const AcousticMaterial&>(neighbor),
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
      matM(1, col) = -omega;
      break;

    case 1:
      matM(2, col) = -omega;
      break;

    case 2:
      matM(3, col) = -omega;
      break;

    default:
      break;
    }
  }
};

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC

#endif

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_SETUP_H_
