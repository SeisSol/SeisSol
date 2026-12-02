// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMON_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMON_H_

#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/Eigenvalues.h"
#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Quantities.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utils/logger.h>

namespace seissol::model {

template <typename MaterialT, typename = void>
struct MaterialSetup;

/**
 * How a solver turns a material into the operators and the per-cell data it
 * works on. What belongs here rather than in MaterialSetup is anything that
 * changes when only the solver changes: the same material, described the same
 * way, is laid out differently depending on whether the memory variables sit
 * in Q or in a tensor dimension of their own.
 */
template <typename SolverT, typename MaterialT, typename = void>
struct SolverSetup;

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

} // namespace detail

// The codegen and the material headers declare their groups independently --
// the generator cannot read C++, and the material headers are not generated.
// This is what keeps the two from drifting apart: a disagreement becomes a
// compile error rather than a rotation matrix with blocks in the wrong places.
static_assert(detail::kindsMatch(MaterialT::RotationGroups, generated::RotationGroupKinds),
              "the material's quantity groups disagree with the generated layout");
static_assert(detail::kindsMatch(MaterialT::InverseRotationGroups,
                                 generated::InverseRotationGroupKinds),
              "the material's inverse quantity groups disagree with the generated layout");
static_assert(detail::kindsMatch(MaterialT::TransportGroups,
                                 generated::TransportRotationGroupKinds),
              "the material's transported quantity groups disagree with the generated layout");

/**
 * The face types that are defined for a material model as soon as it supplies a Godunov state
 * and a nodal ghost state -- which every material model does.
 *
 * The free surface with gravity is the exception: its surface elevation ODE closes over a
 * single pressure and the scalar impedance sqrt(K rho), both of which exist only when the
 * shear modulus vanishes. A material model that carries shear waves would need a different
 * closure, and one with a second pressure (poroelastic) a second equation.
 */
constexpr FaceTypeSupport genericFaceTypeSupport(FaceType faceType) {
  if (faceType == FaceType::FreeSurfaceGravity) {
    return faceTypeUnsupported(
        "the surface elevation ODE is closed with a single pressure and a scalar acoustic "
        "impedance");
  }
  return faceTypeSupported();
}

template <typename MaterialT>
constexpr FaceTypeSupport faceTypeSupport(FaceType faceType) {
  return MaterialSetup<MaterialT>::supportsFaceType(faceType);
}

/**
 * Some boundary conditions are defined for a material model only where the cell behind the face
 * meets an additional requirement. The requirement is stated without a cell, so that it can be
 * reported on ranks that hold no offending cell themselves.
 */
constexpr FaceTypeSupport genericFaceTypeCellRequirement(FaceType /*faceType*/) {
  return faceTypeSupported();
}

template <typename MaterialT>
constexpr FaceTypeSupport faceTypeCellRequirement(FaceType faceType) {
  return MaterialSetup<MaterialT>::cellRequirementForFaceType(faceType);
}

template <typename MaterialT>
bool faceTypeCellAdmissible(FaceType faceType, const MaterialT& material) {
  return MaterialSetup<MaterialT>::cellMeetsFaceType(faceType, material);
}

template <typename T>
constexpr bool testIfAcoustic(T mu) {
  return std::abs(mu) <= std::numeric_limits<T>::epsilon();
}

/**
 * Re-orthonormalizes the eigenvectors belonging to (numerically) degenerate eigenvalues.
 *
 * A general eigensolver (LAPACK zgeev, Eigen::ComplexEigenSolver) determines the eigenvectors of a
 * repeated eigenvalue only up to an arbitrary basis of the corresponding eigenspace, and it makes
 * no attempt to return a well-conditioned one. In practice it returns a nearly parallel pair: for
 * the doubly degenerate poroelastic shear eigenvalue the two vectors agree to 1 - |cos| ~ 1e-12,
 * which drives the condition number of the eigenvector matrix to ~1e12 and caps the accuracy of the
 * Godunov matrices at ~1e-11 -- independently of which linear solver is used afterwards.
 *
 * Replacing a cluster by an orthonormal basis of its span leaves every quantity derived from it
 * invariant: the Godunov construction only ever forms R * chi * R^-1 with a diagonal 0/1 selector
 * chi, and such a projector is unchanged when a block of columns that chi treats identically is
 * right-multiplied by an invertible matrix. To keep that guarantee we never merge eigenvalues
 * across the sign classification used by the selector -- an eigenvalue close to (but above)
 * zeroThreshold must not be pulled into the null-space cluster.
 */
template <typename T, std::size_t Dim>
void orthonormalizeDegenerateEigenvectors(seissol::eigenvalues::Eigenpair<T, Dim>& eigenpair,
                                          double zeroThreshold) {
  constexpr auto Size = static_cast<Eigen::Index>(Dim);
  using CMatrix = Eigen::Matrix<T, Size, Eigen::Dynamic>;

  const auto signClass = [zeroThreshold](const T& value) -> int {
    if (value.real() < -zeroThreshold) {
      return -1;
    }
    if (value.real() > zeroThreshold) {
      return 1;
    }
    return 0;
  };

  double spectralRadius = 1.0;
  for (std::size_t i = 0; i < Dim; ++i) {
    spectralRadius = std::max(spectralRadius, std::abs(eigenpair.values[i].real()));
  }
  // computeEigenvalues sorts by real part, so a cluster is always a contiguous index range
  const double clusterTolerance = 1e-8 * spectralRadius;

  auto vectors = Eigen::Map<Eigen::Matrix<T, Size, Size>>(eigenpair.vectors.data());

  std::size_t begin = 0;
  while (begin < Dim) {
    std::size_t end = begin;
    while (end + 1 < Dim &&
           signClass(eigenpair.values[end + 1]) == signClass(eigenpair.values[begin]) &&
           std::abs(eigenpair.values[end + 1] - eigenpair.values[begin]) <= clusterTolerance) {
      ++end;
    }
    const auto first = static_cast<Eigen::Index>(begin);
    const auto width = static_cast<Eigen::Index>(end - begin + 1);
    if (width > 1) {
      const CMatrix cluster = vectors.middleCols(first, width);
      const Eigen::HouseholderQR<CMatrix> qr(cluster);
      vectors.middleCols(first, width) = qr.householderQ() * CMatrix::Identity(Size, width);
    }
    begin = end + 1;
  }
}

template <typename Tmaterial, typename Tmatrix>
void getTransposedCoefficientMatrix(const Tmaterial& material, unsigned dim, Tmatrix& matM) {
  SolverSetup<typename Tmaterial::Solver, Tmaterial>::getTransposedCoefficientMatrix(
      material, dim, matM);
}

template <typename Tmaterial, typename T>
void getTransposedSourceCoefficientTensor(const Tmaterial& material, T& mE) {
  SolverSetup<typename Tmaterial::Solver, Tmaterial>::getTransposedSourceCoefficientTensor(material,
                                                                                           mE);
}

template <typename Tmaterial>
seissol::eigenvalues::Eigenpair<std::complex<double>, Tmaterial::NumQuantities>
    getEigenDecomposition(const Tmaterial& material, double zeroThreshold = 1e-7);

template <typename Tmaterial, typename Tloc, typename Tneigh>
void getTransposedGodunovState(const Tmaterial& local,
                               const Tmaterial& neighbor,
                               FaceType faceType,
                               Tloc& qGodLocal,
                               Tneigh& qGodNeighbor) {
  MaterialSetup<Tmaterial>::getTransposedGodunovState(
      local, neighbor, faceType, qGodLocal, qGodNeighbor);
}

// TODO: move to materials (currently not possible due to the acoustic-in-elastic "hack")
template <typename T, typename Tmatrix>
void getTransposedFreeSurfaceGodunovState(MaterialType materialtype,
                                          T& qGodLocal,
                                          T& qGodNeighbor,
                                          Tmatrix& matR);

template <typename T>
void getPlaneWaveOperator(const T& material,
                          const double n[3],
                          std::complex<double> mdata[T::NumQuantities * T::NumQuantities]) {
  SolverSetup<typename T::Solver, T>::getPlaneWaveOperator(material, n, mdata);
}

template <typename T>
void initializeSpecificLocalData(const T& material,
                                 double timeStepWidth,
                                 typename T::Solver::LocalData* localData) {
  SolverSetup<typename T::Solver, T>::initializeSpecificLocalData(
      material, timeStepWidth, localData);
}

template <typename T>
void initializeSpecificNeighborData(const T& material,
                                    typename T::Solver::NeighborData* neighborData) {
  SolverSetup<typename T::Solver, T>::initializeSpecificNeighborData(material, neighborData);
}

template <typename KernelT, typename T>
void bindFaultFluxSolver(KernelT& krnl, const T& material, const real* star) {
  SolverSetup<typename T::Solver, T>::bindFaultFluxSolver(krnl, material, star);
}

template <typename T, typename KernelT>
void bindFaultTimeCoefficient(KernelT& krnl,
                              std::size_t index,
                              const kernels::TimeCoefficients& coeffs,
                              std::size_t power) {
  SolverSetup<typename T::Solver, T>::bindFaultTimeCoefficient(krnl, index, coeffs, power);
}

/*
 * Calculates the so called Bond matrix. Anisotropic materials are characterized by
 * 21 different material parameters. Due to the directional dependence of anisotropic
 * materials the parameters are not independet of the choice of the coordinate system.
 * The Bond matrix transforms materials from one orthogonal coordinate system to
 * another one.
 * c.f. 10.1111/j.1365-246X.2007.03381.x
 * This method is not needed for isotropic materials.
 */
void getBondMatrix(const CoordinateT& normal,
                   const CoordinateT& tangent1,
                   const CoordinateT& tangent2,
                   std::array<double, 36>& matN);

namespace detail {

/// Writes one diagonal block per group, sized and shaped by its kind.
template <bool Inverse, typename View, std::size_t N>
void writeRotationBlocks(const std::array<QuantityGroup, N>& groups,
                         const CoordinateT& normal,
                         const CoordinateT& tangent1,
                         const CoordinateT& tangent2,
                         View& matrix) {
  matrix.setZero();
  std::size_t offset = 0;
  for (const auto& group : groups) {
    const auto origin = static_cast<std::uint32_t>(offset);
    switch (group.kind) {
    case QuantityKind::Scalar:
    case QuantityKind::Invariant:
      matrix(origin, origin) = 1.0;
      break;
    case QuantityKind::Vector:
      if constexpr (Inverse) {
        seissol::transformations::inverseTensor1RotationMatrix(
            normal, tangent1, tangent2, matrix, origin, origin);
      } else {
        seissol::transformations::tensor1RotationMatrix(
            normal, tangent1, tangent2, matrix, origin, origin);
      }
      break;
    case QuantityKind::SymTensor2:
      if constexpr (Inverse) {
        seissol::transformations::inverseSymmetricTensor2RotationMatrix(
            normal, tangent1, tangent2, matrix, origin, origin);
      } else {
        seissol::transformations::symmetricTensor2RotationMatrix(
            normal, tangent1, tangent2, matrix, origin, origin);
      }
      break;
    }
    offset += group.extent();
  }
}

} // namespace detail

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
template <typename MaterialT = seissol::model::MaterialT>
void getFaceRotationMatrix(const CoordinateT& normal,
                           const CoordinateT& tangent1,
                           const CoordinateT& tangent2,
                           init::T::view::type& matT,
                           init::Tinv::view::type& matTinv) {
  detail::writeRotationBlocks<false>(MaterialT::RotationGroups, normal, tangent1, tangent2, matT);
  detail::writeRotationBlocks<true>(
      MaterialT::InverseRotationGroups, normal, tangent1, tangent2, matTinv);
}

template <typename MaterialT = seissol::model::MaterialT>
void getFaceRotationMatrix(const Eigen::Vector3d& normal,
                           const Eigen::Vector3d& tangent1,
                           const Eigen::Vector3d& tangent2,
                           init::T::view::type& matT,
                           init::Tinv::view::type& matTinv) {
  const CoordinateT n = {normal(0), normal(1), normal(2)};
  const CoordinateT s = {tangent1(0), tangent1(1), tangent1(2)};
  const CoordinateT t = {tangent2(0), tangent2(1), tangent2(2)};
  getFaceRotationMatrix<MaterialT>(n, s, t, matT, matTinv);
}

template <typename MaterialT>
MaterialT getRotatedMaterialCoefficients(const std::array<double, 36>& rotationParameters,
                                         const MaterialT& material) {
  return MaterialSetup<MaterialT>::getRotatedMaterialCoefficients(rotationParameters, material);
}

constexpr void setStarMatrix(const real* matAT,
                             const real* matBT,
                             const real* matCT,
                             const double grad[3],
                             real* starMatrix) {
  for (std::size_t idx = 0; idx < seissol::tensor::star::size(0); ++idx) {
    starMatrix[idx] = grad[0] * matAT[idx];
  }

  for (std::size_t idx = 0; idx < seissol::tensor::star::size(1); ++idx) {
    starMatrix[idx] += grad[1] * matBT[idx];
  }

  for (std::size_t idx = 0; idx < seissol::tensor::star::size(2); ++idx) {
    starMatrix[idx] += grad[2] * matCT[idx];
  }
}

/**
 * What a material setup looks like when the material has nothing special to
 * say. Specialisations derive from this and override only what they actually
 * do differently; before, every one of them had to spell out all of it, and
 * most of the bodies were empty.
 */
template <typename MaterialT>
struct MaterialSetupDefaults {
  static MaterialT
      getRotatedMaterialCoefficients(const std::array<double, 36>& /*rotationParameters*/,
                                     const MaterialT& material) {
    return material;
  }

  template <typename T>
  static void getTransposedSourceCoefficientTensor(const MaterialT& /*material*/,
                                                   T& /*sourceMatrix*/) {}

  /// The directional flux Jacobian of the material, which is what
  /// getTransposedCoefficientMatrix writes and what a flux solver is built
  /// from. For a material whose operator is assembled per step this is wider
  /// than what a cell keeps for the recursion, so the two are named apart.
  using CoefficientView = init::star::view<0>;
  static constexpr std::size_t CoefficientSize = tensor::star::size(0);

  /// What the cell keeps for the recursion to transport by.
  ///
  /// For a material whose moduli are fixed this is the operator itself,
  /// assembled once from the three directional coefficient matrices and the
  /// Jacobian of the element. A material whose moduli follow the state keeps
  /// the Jacobian instead and assembles per step.
  static void fillStarMatrices(const MaterialT& material,
                               const double gradXi[3],
                               const double gradEta[3],
                               const double gradZeta[3],
                               real starMatrices[3][tensor::star::size(0)]) {
    real matATData[CoefficientSize];
    real matBTData[CoefficientSize];
    real matCTData[CoefficientSize];
    auto matAT = CoefficientView::create(matATData);
    auto matBT = CoefficientView::create(matBTData);
    auto matCT = CoefficientView::create(matCTData);
    matAT.setZero();
    matBT.setZero();
    matCT.setZero();
    getTransposedCoefficientMatrix(material, 0, matAT);
    getTransposedCoefficientMatrix(material, 1, matBT);
    getTransposedCoefficientMatrix(material, 2, matCT);
    setStarMatrix(matATData, matBTData, matCTData, gradXi, starMatrices[0]);
    setStarMatrix(matATData, matBTData, matCTData, gradEta, starMatrices[1]);
    setStarMatrix(matATData, matBTData, matCTData, gradZeta, starMatrices[2]);
  }

  /// The face types every material model supports; cf. genericFaceTypeSupport.
  static constexpr FaceTypeSupport supportsFaceType(FaceType faceType) {
    return genericFaceTypeSupport(faceType);
  }

  /// No requirement on the cell behind a face beyond the material model itself.
  static constexpr FaceTypeSupport cellRequirementForFaceType(FaceType faceType) {
    return genericFaceTypeCellRequirement(faceType);
  }

  static bool cellMeetsFaceType(FaceType /*faceType*/, const MaterialT& /*material*/) {
    return true;
  }
};

/**
 * What a solver setup looks like when the solver needs nothing beyond the
 * material's own operators: the plane wave operator follows from the
 * coefficient matrices and the source term, and there is no per-cell data to
 * prepare.
 */
template <typename SolverT, typename MaterialT>
struct SolverSetupDefaults {
  static void getPlaneWaveOperator(
      const MaterialT& material,
      const double n[3],
      std::complex<double> mdata[MaterialT::NumQuantities * MaterialT::NumQuantities]) {
    getElasticPlaneWaveOperator(material, n, mdata);
  }

  static void initializeSpecificLocalData(const MaterialT& /*material*/,
                                          double /*timeStepWidth*/,
                                          typename MaterialT::Solver::LocalData* /*localData*/) {}

  /// The pair of matrices a face applies, where the solver builds it from a
  /// Godunov state. Empty here; the solvers that do define it, in headers
  /// that are compiled only in their own build -- the kernels either kind
  /// names are generated for one of them and not the other.
  static void assembleGodunovFaceFlux(bool /*rusanov*/,
                                      double /*fluxScale*/,
                                      FaceType /*faceType*/,
                                      real* /*aPlusT*/,
                                      real* /*aMinusT*/,
                                      const real* /*centralFlux*/,
                                      const real* /*rusanovPlus*/,
                                      const real* /*rusanovMinus*/,
                                      const real* /*qGodLocal*/,
                                      const real* /*qGodNeighbor*/,
                                      const real* /*rusanovPlusNull*/,
                                      const real* /*rusanovMinusNull*/,
                                      const real* /*matT*/,
                                      const real* /*matTinv*/,
                                      const real* /*matATtilde*/) {}

  /// What a boundary condition folds into that pair, where it is constant
  /// over the face. Empty here for the reason the assembly is: the kernels
  /// that fold are generated only for a solver whose transport is its state,
  /// and this function is called from a plain function, where the branch not
  /// taken is compiled all the same.
  static void foldBoundaryIntoFaceFlux(FaceType /*faceType*/,
                                       real* /*aPlusT*/,
                                       real* /*aMinusT*/,
                                       const real* /*matTinv*/,
                                       const real* /*dirichletMap*/) {}

  /// The same pair, where the solver builds it from the flux of the face
  /// normal instead. Empty here for the same reason.
  static void assembleTabulatedFaceFlux(FaceType /*faceType*/,
                                        std::size_t /*side*/,
                                        double /*surface*/,
                                        double /*volume*/,
                                        const CoordinateT& /*normal*/,
                                        const CoordinateT& /*tangent1*/,
                                        const CoordinateT& /*tangent2*/,
                                        const MaterialT& /*material*/,
                                        real* /*aPlusT*/,
                                        real* /*aMinusT*/,
                                        real* /*aMinusTShear*/,
                                        bool /*upwind*/) {}

  /// Binds what a fault's flux solver is rotated from.
  ///
  /// The flux of a state is the star matrix rotated, so that is what a
  /// Godunov solver hands over. A template over the kernel, because which
  /// operands it has is a property of the build and a member of a dependent
  /// type is looked up when one is put in.
  template <typename KernelT>
  static void bindFaultFluxSolver(KernelT& krnl, const MaterialT& /*material*/, const real* star) {
    krnl.star(0) = star;
  }

  /// Binds the coefficients of one time evaluation a fault reads with.
  ///
  /// One expansion, so one set. A solver that keeps a second binds it too.
  template <typename KernelT>
  static void bindFaultTimeCoefficient(KernelT& krnl,
                                       std::size_t index,
                                       const kernels::TimeCoefficients& coeffs,
                                       std::size_t power) {
    krnl.coeffDR(index) = coeffs.state[power];
  }

  static void
      initializeSpecificNeighborData(const MaterialT& /*material*/,
                                     typename MaterialT::Solver::NeighborData* /*neighborData*/) {}

  /// Materials without relaxation describe their source term directly.
  template <typename T>
  static void getTransposedSourceCoefficientTensor(const MaterialT& material, T& sourceMatrix) {
    MaterialSetup<MaterialT>::getTransposedSourceCoefficientTensor(material, sourceMatrix);
  }

  /// Materials without relaxation describe their flux directly.
  template <typename T>
  static void getTransposedCoefficientMatrix(const MaterialT& material, std::size_t dim, T& matM) {
    MaterialSetup<MaterialT>::getTransposedCoefficientMatrix(material, dim, matM);
  }
};

template <typename MaterialT>
void getElasticPlaneWaveOperator(
    const MaterialT& material,
    const double n[3],
    std::complex<double> mdata[MaterialT::NumQuantities * MaterialT::NumQuantities]) {
  yateto::DenseTensorView<2, std::complex<double>> matM(
      mdata, {MaterialT::NumQuantities, MaterialT::NumQuantities});
  matM.setZero();

  double data[MaterialT::NumQuantities * MaterialT::NumQuantities];
  yateto::DenseTensorView<2, double> coeff(data,
                                           {MaterialT::NumQuantities, MaterialT::NumQuantities});

  for (unsigned d = 0; d < 3; ++d) {
    coeff.setZero();
    getTransposedCoefficientMatrix(material, d, coeff);

    for (unsigned i = 0; i < MaterialT::NumQuantities; ++i) {
      for (unsigned j = 0; j < MaterialT::NumQuantities; ++j) {
        matM(i, j) += n[d] * coeff(j, i);
      }
    }
  }
  coeff.setZero();
  getTransposedSourceCoefficientTensor(material, coeff);

  for (unsigned i = 0; i < MaterialT::NumQuantities; ++i) {
    for (unsigned j = 0; j < MaterialT::NumQuantities; ++j) {
      matM(i, j) -= std::complex<double>(0.0, coeff(j, i));
    }
  }
}

} // namespace seissol::model

template <typename T, typename Tmatrix, typename Tarray1, typename Tarray2>
void setBlocks(T qGodLocal, Tmatrix mS, Tarray1 tractionIndices, Tarray2 velocityIndices) {
  // set lower left block
  int col = 0;
  for (auto& t : tractionIndices) {
    int row = 0;
    for (auto& v : velocityIndices) {
      qGodLocal(t, v) = mS(row, col);
      row++;
    }
    col++;
  }

  // set lower right block
  for (auto& v : velocityIndices) {
    qGodLocal(v, v) = 1.0;
  }
}

template <typename Tmaterial>
seissol::eigenvalues::Eigenpair<std::complex<double>, Tmaterial::NumQuantities>
    seissol::model::getEigenDecomposition(const Tmaterial& material, double zeroThreshold) {
  std::array<std::complex<double>, Tmaterial::NumQuantities * Tmaterial::NumQuantities> dataAT;
  auto viewAT = yateto::DenseTensorView<2, std::complex<double>>(
      dataAT.data(), {Tmaterial::NumQuantities, Tmaterial::NumQuantities});
  getTransposedCoefficientMatrix(material, 0, viewAT);
  std::array<std::complex<double>, Tmaterial::NumQuantities * Tmaterial::NumQuantities> dataA;
  // transpose dataAT to get dataA
  for (std::size_t i = 0; i < Tmaterial::NumQuantities; i++) {
    for (std::size_t j = 0; j < Tmaterial::NumQuantities; j++) {
      dataA[i + Tmaterial::NumQuantities * j] = dataAT[Tmaterial::NumQuantities * i + j];
    }
  }
  seissol::eigenvalues::Eigenpair<std::complex<double>, Tmaterial::NumQuantities> eigenpair;

  seissol::eigenvalues::computeEigenvalues(dataA, eigenpair);

  // repair the eigenvector basis inside degenerate eigenspaces before anything derived from it is
  // computed; without this matR becomes numerically singular (cond ~ 1e12 instead of ~1e7)
  orthonormalizeDegenerateEigenvectors(eigenpair, zeroThreshold);

#ifndef NDEBUG
  using CMatrix =
      Eigen::Matrix<std::complex<double>, Tmaterial::NumQuantities, Tmaterial::NumQuantities>;
  using CVector = Eigen::Matrix<std::complex<double>, Tmaterial::NumQuantities, 1>;
  const CMatrix eigenvectors = CMatrix(eigenpair.vectors.data());
  const CVector eigenvalues = CVector(eigenpair.values.data());
  // check number of eigenvalues
  // also check that the imaginary parts are zero
  int evNeg = 0;
  int evPos = 0;
  for (std::size_t i = 0; i < Tmaterial::NumQuantities; ++i) {
    assert(std::abs(eigenvalues(i).imag()) < zeroThreshold);
    if (eigenvalues(i).real() < -zeroThreshold) {
      ++evNeg;
    } else if (eigenvalues(i).real() > zeroThreshold) {
      ++evPos;
    }
  }
  constexpr int ExpectedEv = Tmaterial::Type == MaterialType::Poroelastic ? 4 : 3;
  assert(evNeg == ExpectedEv);
  assert(evPos == ExpectedEv);

  // check whether eigensolver is good enough
  const CMatrix coeff(dataA.data());
  const CMatrix matrixMult = coeff * eigenvectors;
  CMatrix eigenvalueMatrix = CMatrix::Zero();
  for (std::size_t i = 0; i < Tmaterial::NumQuantities; i++) {
    eigenvalueMatrix(i, i) = eigenvalues(i);
  }
  const CMatrix vectorMult = eigenvectors * eigenvalueMatrix;
  const CMatrix diff = matrixMult - vectorMult;
  const double norm = diff.norm();

  std::stringstream messageStream;
  messageStream << "Residual " << norm << " is larger than " << zeroThreshold
                << ": Eigensolver is not accurate enough";
  assert(norm < zeroThreshold && messageStream.str().c_str());
#endif
  return eigenpair;
};

template <typename T, typename Tmatrix>
void seissol::model::getTransposedFreeSurfaceGodunovState(MaterialType materialtype,
                                                          T& qGodLocal,
                                                          T& qGodNeighbor,
                                                          Tmatrix& matR) {
  for (size_t i = 0; i < seissol::model::MaterialT::NumElasticQuantities; i++) {
    for (size_t j = 0; j < seissol::model::MaterialT::NumElasticQuantities; j++) {
      qGodNeighbor(i, j) = std::numeric_limits<double>::signaling_NaN();
    }
  }

  // matR == eigenvector matrix

  qGodLocal.setZero();
  switch (materialtype) {
  case MaterialType::Viscoacoustic:
    [[fallthrough]];
  case MaterialType::Acoustic: {
    // Acoustic material only has one traction (=pressure) and one velocity comp.
    // relevant to the Riemann problem
    qGodLocal(0, 6) = -1 * matR(6, 0) * 1 / matR(0, 0); // mS
    qGodLocal(6, 6) = 1.0;
    break;
  }
  case MaterialType::Poroelastic: {
    using Matrix44 = Eigen::Matrix<double, 4, 4>;
    using Matrix64 = Eigen::Matrix<double, 6, 4>;

    const std::array<int, 4> tractionIndices = {0, 3, 5, 9};
    const std::array<int, 6> velocityIndices = {6, 7, 8, 10, 11, 12};
    const std::array<int, 4> columnIndices = {0, 1, 2, 3};
    const Matrix44 matR11 = matR(tractionIndices, columnIndices);
    const Matrix64 matR21 = matR(velocityIndices, columnIndices);
    const Matrix64 matS = (-(matR21 * matR11.inverse())).eval();
    setBlocks(qGodLocal, matS, tractionIndices, velocityIndices);
    break;
  }
  default: {
    const std::array<int, 3> tractionIndices = {0, 3, 5};
    const std::array<int, 3> velocityIndices = {6, 7, 8};
    using Matrix33 = Eigen::Matrix<double, 3, 3>;
    const Matrix33 matR11 = matR(tractionIndices, {0, 1, 2});
    const Matrix33 matR21 = matR(velocityIndices, {0, 1, 2});
    const Matrix33 matS = (-(matR21 * matR11.inverse())).eval();
    setBlocks(qGodLocal, matS, tractionIndices, velocityIndices);
    break;
  }
  }
}

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMON_H_
