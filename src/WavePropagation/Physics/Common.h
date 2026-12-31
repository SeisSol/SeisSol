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

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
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
#include <type_traits>
#include <utility>
#include <utils/logger.h>

namespace seissol::model {

/**
 * The operators of a material, from which the set-up of the cells and the solvers make theirs: the
 * coefficient matrices, the source term, the Godunov state at a face, the material in the
 * coordinates of a face, and the face types that it supports. Specialized for each material in
 * WavePropagation/Physics/\<material\>/Setup.h, on top of MaterialSetupDefaults.
 */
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
 * Replaces the eigenvectors belonging to (numerically) degenerate eigenvalues of a real matrix by a
 * real orthonormal basis of their eigenspace, the null space of the matrix minus the eigenvalue.
 *
 * A general eigensolver (LAPACK zgeev, Eigen::ComplexEigenSolver) determines the eigenvectors of a
 * repeated eigenvalue only up to an arbitrary basis of the corresponding eigenspace, and it makes
 * no attempt to return a well-conditioned one. For the doubly degenerate poroelastic shear
 * eigenvalue, the two vectors it returns agree to 1 - |cos| ~ 1e-12, which drives the condition
 * number of the eigenvector matrix to ~1e12 and caps the accuracy of the Godunov matrices at
 * ~1e-11 -- independently of which linear solver is used afterwards; for some materials, they agree
 * exactly, so that their span misses part of the eigenspace. The basis here comes from the matrix
 * instead: the right singular vectors of the smallest singular values of A - lambda I, balanced as
 * computeEigenvalues balances A. For a real matrix and eigenvalue they are real, as the Godunov
 * state of a free surface, which takes the real parts of the eigenvectors, needs them.
 *
 * Replacing a cluster by another basis of its eigenspace leaves every quantity derived from it
 * invariant: the Godunov construction only ever forms R * chi * R^-1 with a diagonal 0/1 selector
 * chi, and such a projector is unchanged when a block of columns that chi treats identically is
 * right-multiplied by an invertible matrix. To keep that guarantee we never merge eigenvalues
 * across the sign classification used by the selector -- an eigenvalue close to (but above)
 * zeroThreshold must not be pulled into the null-space cluster.
 */
template <std::size_t Dim>
void replaceDegenerateEigenvectors(
    const std::array<std::complex<double>, Dim * Dim>& matrix,
    seissol::eigenvalues::Eigenpair<std::complex<double>, Dim>& eigenpair,
    double zeroThreshold) {
  constexpr auto Size = static_cast<Eigen::Index>(Dim);
  using CSquare = Eigen::Matrix<std::complex<double>, Size, Size>;
  using RSquare = Eigen::Matrix<double, Size, Size>;

  const auto signClass = [zeroThreshold](const std::complex<double>& value) -> int {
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

  const RSquare realMatrix = Eigen::Map<const CSquare>(matrix.data()).real();
  auto vectors = Eigen::Map<CSquare>(eigenpair.vectors.data());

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
      double lambda = 0;
      for (auto k = first; k < first + width; ++k) {
        lambda += eigenpair.values[k].real();
      }
      lambda /= static_cast<double>(width);
      RSquare shifted = realMatrix - lambda * RSquare::Identity();
      const auto scale = seissol::eigenvalues::balance(shifted);
      // (those of the smallest singular values come last)
      const auto singular = seissol::eigenvalues::rightSingularVectors(Eigen::MatrixXd(shifted));
      const Eigen::MatrixXd spanning = scale.asDiagonal() * singular.rightCols(width);
      vectors.middleCols(first, width) =
          seissol::eigenvalues::orthonormalBasis(spanning).cast<std::complex<double>>();
    }
    begin = end + 1;
  }
}

/// The eigenpairs of the normal Jacobian of a material without relaxation, which every solver
/// lays out as the material describes it.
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

/// The material in which the material `MaterialT` poses the Riemann problem at its faces.
template <typename MaterialT>
using RiemannMaterialOf = MaterialT::RiemannMaterial;

/// Whether the materials `MaterialT` and `NeighborT` pose the Riemann problem at their faces in the
/// same material.
template <typename MaterialT, typename NeighborT>
constexpr bool SameRiemannMaterial =
    std::is_same_v<RiemannMaterialOf<MaterialT>, RiemannMaterialOf<NeighborT>>;

/// The material whose quantities the Riemann problem of the material `MaterialT` has at its faces:
/// an anisotropic solid poses it in a material of its own, with the quantities of an elastic one.
template <typename MaterialT>
using RiemannQuantitiesOf =
    std::conditional_t<std::is_same_v<RiemannMaterialOf<MaterialT>, AnisotropicMaterial>,
                       ElasticMaterial,
                       RiemannMaterialOf<MaterialT>>;

/// Whether the Riemann problems of the materials `MaterialT` and `NeighborT` have the same
/// quantities, so that the time integral of a neighbor converts into the quantities of a cell as
/// they are: the configurations of such materials form a family.
template <typename MaterialT, typename NeighborT>
constexpr bool SameFamily =
    std::is_same_v<RiemannQuantitiesOf<MaterialT>, RiemannQuantitiesOf<NeighborT>>;

/// Whether one of the materials `MaterialT` and `NeighborT` is anisotropic and the other an
/// isotropic solid (elastic, viscoelastic): the Riemann problem at their face is posed in the
/// anisotropic material, into which the isotropic one converts exactly (see getFaceGodunovState).
template <typename MaterialT, typename NeighborT>
constexpr bool AnisotropicAndIsotropic =
    SameFamily<MaterialT, NeighborT> && !SameRiemannMaterial<MaterialT, NeighborT>;

/// The position of the family of the material `MaterialT`, by the quantities of its Riemann
/// problem, among the families of the code generator (FAMILIES in
/// codegen/kernels/configboundary.py): the solids, the fluids and the poroelastic solids. The
/// cells of any two families can be face neighbors; at their face, both meet in the interface
/// variables (see coupledGodunov).
template <typename MaterialT>
constexpr std::size_t familyIndex() {
  using QuantitiesT = RiemannQuantitiesOf<MaterialT>;
  if constexpr (std::is_same_v<QuantitiesT, ElasticMaterial>) {
    return 0;
  } else if constexpr (std::is_same_v<QuantitiesT, AcousticMaterial>) {
    return 1;
  } else {
    static_assert(std::is_same_v<QuantitiesT, PoroElasticMaterial>,
                  "the material is of none of the families");
    return 2;
  }
}

/// The number of the families of familyIndex.
constexpr std::size_t FamilyCount = 3;

/// The neighbor `neighbor` as a material `MaterialT` that poses the Riemann problem at its faces in
/// the same material, for the Riemann problem at their face: with the parameters it is posed with,
/// all others at their defaults.
template <typename MaterialT, typename NeighborT>
MaterialT neighborAs(const NeighborT& neighbor) {
  static_assert(SameRiemannMaterial<MaterialT, NeighborT>,
                "The materials pose the Riemann problem at their faces differently; between an "
                "anisotropic and an isotropic solid, it is posed in the anisotropic material, and "
                "between a solid and a fluid with the impedances of both (see coupledGodunov).");
  if constexpr (std::is_same_v<MaterialT, NeighborT>) {
    return neighbor;
  } else {
    using RiemannMaterialT = MaterialT::RiemannMaterial;
    MaterialT material{};
    static_cast<RiemannMaterialT&>(material) = static_cast<const RiemannMaterialT&>(neighbor);
    return material;
  }
}

/// The quantities of the Riemann problem of the material `Tmaterial` at a boundary that holds some
/// of them (see holdsQuantities()).
template <typename Tmaterial>
struct BoundaryQuantities {
  /// those that the boundary holds, one per wave that it sends back into the cell
  std::array<int, Tmaterial::FreeSurfaceTractions.size()> held;
  /// those that the state of the cell and these waves give
  std::array<int, Tmaterial::FreeSurfaceVelocities.size()> free;
};

/// The quantities at a boundary of the type `faceType`: a free surface holds the tractions, a rigid
/// wall the velocities that belong to them, and one on rollers the velocities across the face and
/// the tractions along it.
template <typename Tmaterial>
constexpr BoundaryQuantities<Tmaterial> boundaryQuantities(FaceType faceType) {
  BoundaryQuantities<Tmaterial> quantities{.held = Tmaterial::FreeSurfaceTractions,
                                           .free = Tmaterial::FreeSurfaceVelocities};
  for (std::size_t i = 0; i < quantities.held.size(); ++i) {
    const bool alongFace = i == 1 || i == 2;
    if (faceType == FaceType::Fixed || (faceType == FaceType::Roller && !alongFace)) {
      std::swap(quantities.held[i], quantities.free[i]);
    }
  }
  return quantities;
}

/**
 * The transposed Godunov state at a boundary of the type `faceType` that holds some of the
 * quantities (see holdsQuantities()), from the eigenvectors `matR` of the Riemann problem, those of
 * the waves into the cell first. `qGodLocal` gives what the state of the cell contributes, and
 * `qGodNeighbor` what a state with the values contributes that the boundary holds. If it holds
 * zeros, as in a run, `qGodLocal` is all there is.
 *
 * Tmaterial is the material the state is set up for, whose tractions and velocities pose the
 * Riemann problem (see boundaryQuantities()); `fluid` treats it as a fluid instead (e.g. an elastic
 * material without shear modulus), with a pressure and a normal velocity.
 */
template <typename Tmaterial, typename T, typename Tmatrix>
void getTransposedBoundaryGodunovState(
    FaceType faceType, bool fluid, T& qGodLocal, T& qGodNeighbor, Tmatrix& matR);

/// The transposed share `qGodNeighbor` of the outer state in the state of a face, from the one of
/// the cell, `qGodLocal`, for the first `quantities` of them: the two add up to the identity.
template <typename T>
void setComplement(std::size_t quantities, const T& qGodLocal, T& qGodNeighbor) {
  for (std::size_t i = 0; i < quantities; ++i) {
    for (std::size_t j = 0; j < quantities; ++j) {
      qGodNeighbor(i, j) = (i == j ? 1.0 : 0.0) - qGodLocal(i, j);
    }
  }
}

/**
 * Calculates the so called Bond matrix. Anisotropic materials are characterized by
 * 21 different material parameters. Due to the directional dependence of anisotropic
 * materials the parameters are not independent of the choice of the coordinate system.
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

template <typename MaterialT>
MaterialT getRotatedMaterialCoefficients(const std::array<double, 36>& rotationParameters,
                                         const MaterialT& material) {
  return MaterialSetup<MaterialT>::getRotatedMaterialCoefficients(rotationParameters, material);
}

/// The transposed Godunov state at the face of a cell of the material `local` towards the
/// neighbor `neighbor` of the same family, in the coordinates of the face that `rotation` gives
/// (cf. getBondMatrix). Between an anisotropic and an isotropic solid, it is the one of the
/// anisotropic material, into which the isotropic solid converts exactly (a viscoelastic one with
/// the elastic part it poses its Riemann problem with); otherwise, the one of the material of the
/// cell, with the neighbor as neighborAs gives it.
template <typename MaterialT, typename NeighborT, typename Tloc, typename Tneigh>
void getFaceGodunovState(const std::array<double, 36>& rotation,
                         const MaterialT& local,
                         const NeighborT& neighbor,
                         FaceType faceType,
                         Tloc& qGodLocal,
                         Tneigh& qGodNeighbor) {
  if constexpr (AnisotropicAndIsotropic<MaterialT, NeighborT>) {
    const auto asAnisotropic = [](const auto& material) {
      using SolidT = std::decay_t<decltype(material)>;
      if constexpr (std::is_same_v<SolidT, AnisotropicMaterial>) {
        return material;
      } else {
        return AnisotropicMaterial(static_cast<const ElasticMaterial&>(material));
      }
    };
    getTransposedGodunovState(getRotatedMaterialCoefficients(rotation, asAnisotropic(local)),
                              getRotatedMaterialCoefficients(rotation, asAnisotropic(neighbor)),
                              faceType,
                              qGodLocal,
                              qGodNeighbor);
  } else {
    getTransposedGodunovState(
        getRotatedMaterialCoefficients(rotation, local),
        getRotatedMaterialCoefficients(rotation, neighborAs<MaterialT>(neighbor)),
        faceType,
        qGodLocal,
        qGodNeighbor);
  }
}

/**
 * What a material setup looks like when the material has nothing special to
 * say. The specialisations of MaterialSetup derive from this and override only
 * what they actually do differently.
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

/// The plane wave operator from the operators of the material as `SolverT` lays them out.
template <typename SolverT, typename MaterialT>
void getElasticPlaneWaveOperator(
    const MaterialT& material,
    const double n[3],
    std::complex<double> mdata[MaterialT::NumQuantities * MaterialT::NumQuantities]);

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
    getElasticPlaneWaveOperator<SolverT>(material, n, mdata);
  }

  static void initializeSpecificLocalData(const MaterialT& /*material*/,
                                          double /*timeStepWidth*/,
                                          SolverT::LocalData* /*localData*/) {}

  static void initializeSpecificNeighborData(const MaterialT& /*material*/,
                                             SolverT::NeighborData* /*neighborData*/) {}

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

template <typename SolverT, typename MaterialT>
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
    SolverSetup<SolverT, MaterialT>::getTransposedCoefficientMatrix(material, d, coeff);

    for (unsigned i = 0; i < MaterialT::NumQuantities; ++i) {
      for (unsigned j = 0; j < MaterialT::NumQuantities; ++j) {
        matM(i, j) += n[d] * coeff(j, i);
      }
    }
  }
  coeff.setZero();
  SolverSetup<SolverT, MaterialT>::getTransposedSourceCoefficientTensor(material, coeff);

  for (unsigned i = 0; i < MaterialT::NumQuantities; ++i) {
    for (unsigned j = 0; j < MaterialT::NumQuantities; ++j) {
      matM(i, j) -= std::complex<double>(0.0, coeff(j, i));
    }
  }
}

} // namespace seissol::model

template <typename T, typename Tmatrix, typename Tarray1, typename Tarray2>
void setBlocks(T qGodLocal, Tmatrix mS, Tarray1 heldIndices, Tarray2 freeIndices) {
  // set lower left block
  int col = 0;
  for (const auto& h : heldIndices) {
    int row = 0;
    for (const auto& f : freeIndices) {
      qGodLocal(h, f) = mS(row, col);
      row++;
    }
    col++;
  }

  // set lower right block
  for (const auto& f : freeIndices) {
    qGodLocal(f, f) = 1.0;
  }
}

template <typename Tmaterial>
seissol::eigenvalues::Eigenpair<std::complex<double>, Tmaterial::NumQuantities>
    seissol::model::getEigenDecomposition(const Tmaterial& material, double zeroThreshold) {
  std::array<std::complex<double>, Tmaterial::NumQuantities * Tmaterial::NumQuantities> dataAT;
  auto viewAT = yateto::DenseTensorView<2, std::complex<double>>(
      dataAT.data(), {Tmaterial::NumQuantities, Tmaterial::NumQuantities});
  static_assert(Tmaterial::Mechanisms == 0,
                "The solvers lay out the operators of a material with relaxation differently.");
  MaterialSetup<Tmaterial>::getTransposedCoefficientMatrix(material, 0, viewAT);
  std::array<std::complex<double>, Tmaterial::NumQuantities * Tmaterial::NumQuantities> dataA;
  // transpose dataAT to get dataA
  for (std::size_t i = 0; i < Tmaterial::NumQuantities; i++) {
    for (std::size_t j = 0; j < Tmaterial::NumQuantities; j++) {
      dataA[i + Tmaterial::NumQuantities * j] = dataAT[Tmaterial::NumQuantities * i + j];
    }
  }
  seissol::eigenvalues::Eigenpair<std::complex<double>, Tmaterial::NumQuantities> eigenpair;

  seissol::eigenvalues::computeEigenvalues(dataA, eigenpair);

  // a basis of each degenerate eigenspace before anything derived from it is computed; without
  // it, matR becomes numerically singular (cond ~ 1e12 instead of ~1e7), or exactly so
  replaceDegenerateEigenvectors(dataA, eigenpair, zeroThreshold);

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
  // one wave per traction of the Riemann problem
  constexpr auto ExpectedEv = static_cast<int>(Tmaterial::FreeSurfaceTractions.size());
  assert(evNeg == ExpectedEv);
  assert(evPos == ExpectedEv);

  // check whether eigensolver is good enough: the eigenvectors have unit length, so that the
  // residual scales with the Jacobian, whose rows of the stresses hold moduli of ~1e10 in SI units
  const CMatrix coeff(dataA.data());
  const CMatrix matrixMult = coeff * eigenvectors;
  CMatrix eigenvalueMatrix = CMatrix::Zero();
  for (std::size_t i = 0; i < Tmaterial::NumQuantities; i++) {
    eigenvalueMatrix(i, i) = eigenvalues(i);
  }
  const CMatrix vectorMult = eigenvectors * eigenvalueMatrix;
  const CMatrix diff = matrixMult - vectorMult;
  const double norm = diff.norm() / coeff.norm();

  std::stringstream messageStream;
  messageStream << "Residual " << norm << " relative to the Jacobian is larger than "
                << zeroThreshold << ": Eigensolver is not accurate enough";
  assert(norm < zeroThreshold && messageStream.str().c_str());
#endif
  return eigenpair;
};

template <typename Tmaterial, typename T, typename Tmatrix>
void seissol::model::getTransposedBoundaryGodunovState(
    FaceType faceType, bool fluid, T& qGodLocal, T& qGodNeighbor, Tmatrix& matR) {
  // matR == eigenvector matrix

  const auto quantities = boundaryQuantities<Tmaterial>(faceType);
  qGodLocal.setZero();
  if (fluid) {
    // a fluid only has one traction (=pressure) and one velocity component relevant to the Riemann
    // problem, the pair across the face
    const auto held = quantities.held[0];
    const auto free = quantities.free[0];
    qGodLocal(held, free) = -matR(free, 0) / matR(held, 0); // mS
    qGodLocal(free, free) = 1.0;
  } else {
    constexpr auto Held = Tmaterial::FreeSurfaceTractions.size();
    constexpr auto Free = Tmaterial::FreeSurfaceVelocities.size();
    std::array<int, Held> columnIndices{};
    for (std::size_t i = 0; i < Held; ++i) {
      columnIndices[i] = static_cast<int>(i);
    }
    const Eigen::Matrix<double, Held, Held> matR11 = matR(quantities.held, columnIndices);
    const Eigen::Matrix<double, Free, Held> matR21 = matR(quantities.free, columnIndices);
    const Eigen::Matrix<double, Free, Held> matS = (-(matR21 * matR11.inverse())).eval();
    setBlocks(qGodLocal, matS, quantities.held, quantities.free);
  }
  setComplement(Tmaterial::NumElasticQuantities, qGodLocal, qGodNeighbor);
}

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_COMMON_H_
