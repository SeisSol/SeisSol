// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_MODEL_COMMON_H_
#define SEISSOL_SRC_MODEL_COMMON_H_

#include "Config.h"
#include "Equations/Datastructures.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/quantities.h"
#include "Geometry/MeshTools.h"
#include "Initializer/Typedefs.h"
#include "Kernels/SolverSelector.h"
#include "Model/CommonDatastructures.h"
#include "Model/Quantities.h"
#include "Numerical/Eigenvalues.h"
#include "Numerical/Transformation.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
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
// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_CHECK_GROUPS(Cfg)                                                                  \
  static_assert(detail::kindsMatch(MaterialOf<Cfg>::RotationGroups<kernels::SolverOf<Cfg>>,        \
                                   generated::Quantities<Cfg>::RotationGroupKinds),                \
                "the material's quantity groups disagree with the generated layout");              \
  static_assert(detail::kindsMatch(MaterialOf<Cfg>::InverseRotationGroups<kernels::SolverOf<Cfg>>, \
                                   generated::Quantities<Cfg>::InverseRotationGroupKinds),         \
                "the material's inverse quantity groups disagree with the generated layout");
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_CHECK_GROUPS)
#undef SEISSOL_CHECK_GROUPS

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
template <typename T, std::size_t Dim>
void replaceDegenerateEigenvectors(const std::array<T, Dim * Dim>& matrix,
                                   seissol::eigenvalues::Eigenpair<T, Dim>& eigenpair,
                                   double zeroThreshold) {
  constexpr auto Size = static_cast<Eigen::Index>(Dim);
  using RealT = T::value_type;
  using RMatrix = Eigen::Matrix<RealT, Size, Eigen::Dynamic>;
  using RSquare = Eigen::Matrix<RealT, Size, Size>;
  // the decompositions take their matrices with sizes known at run time only, as the eigensolver of
  // computeEigenvalues does, so that they are compiled once rather than once for each size
  using RDynamic = Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic>;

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

  const RSquare realMatrix = Eigen::Map<const Eigen::Matrix<T, Size, Size>>(matrix.data()).real();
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
      RealT lambda = 0;
      for (auto k = first; k < first + width; ++k) {
        lambda += eigenpair.values[k].real();
      }
      lambda /= static_cast<RealT>(width);
      RSquare shifted = realMatrix - lambda * RSquare::Identity();
      const auto scale = seissol::eigenvalues::balance(shifted);
      // the singular values come in decreasing order
      const Eigen::JacobiSVD<RDynamic> svd(RDynamic(shifted), Eigen::ComputeFullV);
      const RDynamic spanning = scale.asDiagonal() * svd.matrixV().rightCols(width);
      const Eigen::HouseholderQR<RDynamic> qr(spanning);
      const RMatrix basis = qr.householderQ() * RDynamic::Identity(Size, width);
      vectors.middleCols(first, width) = basis.template cast<T>();
    }
    begin = end + 1;
  }
}

/// The operators of a material as the solver of the configuration `Cfg` lays them out.
template <typename Cfg, typename Tmaterial, typename Tmatrix>
void getTransposedCoefficientMatrix(const Tmaterial& material, unsigned dim, Tmatrix& matM) {
  SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getTransposedCoefficientMatrix(
      material, dim, matM);
}

/// Lets the memory variables of a cell of the material `material` follow the correction `qCorr` of
/// its flux (QcorrLocal or QcorrNeighbor, in the coordinates of the face), as they follow the flux
/// of the Riemann state: a flux that changes the stresses alone could add energy.
template <typename Cfg, typename Tmaterial, typename Tmatrix>
void addAnelasticCorrections(const Tmaterial& material, Tmatrix& qCorr) {
  SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::addAnelasticCorrections(material, qCorr);
}

template <typename Cfg, typename Tmaterial, typename T>
void getTransposedSourceCoefficientTensor(const Tmaterial& material, T& mE) {
  SolverSetup<kernels::SolverOf<Cfg>, Tmaterial>::getTransposedSourceCoefficientTensor(material,
                                                                                       mE);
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

// TODO: move to materials (currently not possible due to the acoustic-in-elastic "hack")
// Tmaterial is the material the state is set up for; materialtype says how to treat it.
template <typename Tmaterial, typename T, typename Tmatrix>
void getTransposedFreeSurfaceGodunovState(MaterialType materialtype,
                                          T& qGodLocal,
                                          T& qGodNeighbor,
                                          Tmatrix& matR);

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

template <typename Cfg, typename T>
void initializeSpecificNeighborData(const T& material,
                                    typename kernels::SolverOf<Cfg>::NeighborData* neighborData) {
  SolverSetup<kernels::SolverOf<Cfg>, T>::initializeSpecificNeighborData(material, neighborData);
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
  detail::writeRotationBlocks<true>(
      MaterialT::template InverseRotationGroups<SolverT>, normal, tangent1, tangent2, matTinv);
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

  /// Materials without relaxation have no memory variables that would follow a correction.
  template <typename T>
  static void addAnelasticCorrections(const MaterialT& /*material*/, T& /*qCorr*/) {}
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
void setBlocks(T qGodLocal, Tmatrix mS, Tarray1 tractionIndices, Tarray2 velocityIndices) {
  // set lower left block
  int col = 0;
  for (const auto& t : tractionIndices) {
    int row = 0;
    for (const auto& v : velocityIndices) {
      qGodLocal(t, v) = mS(row, col);
      row++;
    }
    col++;
  }

  // set lower right block
  for (const auto& v : velocityIndices) {
    qGodLocal(v, v) = 1.0;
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
  constexpr int ExpectedEv = Tmaterial::Type == MaterialType::Poroelastic ? 4 : 3;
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
void seissol::model::getTransposedFreeSurfaceGodunovState(MaterialType materialtype,
                                                          T& qGodLocal,
                                                          T& qGodNeighbor,
                                                          Tmatrix& matR) {
  for (size_t i = 0; i < Tmaterial::NumElasticQuantities; i++) {
    for (size_t j = 0; j < Tmaterial::NumElasticQuantities; j++) {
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

#endif // SEISSOL_SRC_MODEL_COMMON_H_
