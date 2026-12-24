// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "DynamicRuptureMatrices.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Impedances.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Setup/FaultFlux.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/Impedance.h"      // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/**
 * What a fault face of the configuration `Cfg` carries at each of its points where it may be
 * curved: the frame there, the rotation of what a cell transports into the coordinates of the fault
 * (transposed, as DRGodunovData::dataTinvT; see writeFaultRotation),
 * the one back out of them (as kernels::FaultFluxLayout), the scale each side lifts with -- the
 * surface Jacobian, over the Jacobian determinant of the cell of that side at the point unless that
 * cell is weight-adjusted (its weight carries it, see CurvedCell::setWeightScale), with the sign of
 * the side -- and the doubled area of the face.
 */
template <typename Cfg>
struct FaultFaceAtPoints {
  // the frame of every point, which the impedances of a damaged side are formed in
  std::vector<seissol::geometry::FaultFrame> frames;
  std::vector<Real<Cfg>> rotationIntoFault;
  std::vector<Real<Cfg>> rotationOutOfFault;
  std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> scalePlus{};
  std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> scaleMinus{};
  std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> surfaceJacobians{};
  double doubledSurfaceArea{};
};

template <typename Cfg>
FaultFaceAtPoints<Cfg> faultFaceAtPoints(const seissol::geometry::MeshReader& meshReader,
                                         std::size_t meshFace,
                                         bool plusWeightAdjusted,
                                         bool minusWeightAdjusted) {
  using real = Real<Cfg>;
  constexpr auto NumBoundaryGaussPoints = seissol::dr::misc::NumBoundaryGaussPoints<Cfg>;
  const auto& fault = meshReader.getFault()[meshFace];
  const auto frames = seissol::dr::faultFramesAtPoints<Cfg>(meshFace, meshReader);

  FaultFaceAtPoints<Cfg> face;
  std::vector<std::array<real, tensor::T<Cfg>::size()>> rotations(frames.size());
  std::vector<std::array<real, tensor::Tinv<Cfg>::size()>> inverses(frames.size());
  for (std::size_t point = 0; point < frames.size(); ++point) {
    auto matT = init::T<Cfg>::view::create(rotations[point].data());
    auto matTinv = init::Tinv<Cfg>::view::create(inverses[point].data());
    seissol::model::getFaceRotationMatrix<Cfg>(
        frames[point].normal, frames[point].tangent1, frames[point].tangent2, matT, matTinv);
  }
  face.rotationIntoFault.resize(tensor::TinvTPoints<Cfg>::size());
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    // what the cell transports, group by group, in the frame of each point (as writeFaultRotation
    // does for the face)
    std::vector<std::array<real, tensor::transportTinv<Cfg>::size()>> transported(frames.size());
    const auto coordinates = [](const auto& vector) -> CoordinateT {
      return {vector(0), vector(1), vector(2)};
    };
    for (std::size_t point = 0; point < frames.size(); ++point) {
      transported[point].fill(0);
      auto view = init::transportTinv<Cfg>::view::create(transported[point].data());
      seissol::model::detail::writeRotationBlocks<true>(
          seissol::model::MaterialOf<Cfg>::TransportGroups,
          coordinates(frames[point].normal),
          coordinates(frames[point].tangent1),
          coordinates(frames[point].tangent2),
          view);
    }
    init::TinvTPoints<Cfg>::view::create(face.rotationIntoFault.data())
        .forall([&](const auto* entry, auto& value) {
          value = init::transportTinv<Cfg>::view::create(transported[entry[0]].data())(entry[2],
                                                                                       entry[1]);
        });
  } else {
    init::TinvTPoints<Cfg>::view::create(face.rotationIntoFault.data())
        .forall([&](const auto* entry, auto& value) {
          value = init::Tinv<Cfg>::view::create(inverses[entry[0]].data())(entry[2], entry[1]);
        });
  }
  face.rotationOutOfFault.resize(tensor::TPoints<Cfg>::size());
  init::TPoints<Cfg>::view::create(face.rotationOutOfFault.data())
      .forall([&](const auto* entry, auto& value) {
        value = init::T<Cfg>::view::create(rotations[entry[0]].data())(entry[1], entry[2]);
      });

  const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);
  for (std::size_t point = 0; point < NumBoundaryGaussPoints; ++point) {
    face.surfaceJacobians[point] = frames[point].surfaceJacobian;
    face.doubledSurfaceArea += 2.0 * weights(point) * frames[point].surfaceJacobian;
  }
  face.frames = frames;

  // a side that is not on this rank blows up the solution if its scale is used by mistake
  const auto scales = [&](const auto& element,
                          std::int8_t side,
                          seissol::geometry::FaceOrientation orientation,
                          double sign,
                          bool weightAdjusted,
                          std::array<double, NumBoundaryGaussPoints>& target) {
    if (!element.hasValue()) {
      target.fill(sign * 1.e99);
      return;
    }
    const auto cell = seissol::geometry::cellTransformOf(element.value(), meshReader);
    const auto ofSide =
        seissol::geometry::faceTransformOf(element.value(), side, meshReader, orientation);
    for (std::size_t point = 0; point < NumBoundaryGaussPoints; ++point) {
      const auto chiTau = seissol::dr::quadraturePoint<Cfg>(point);
      const auto jacobian = cell->refToSpaceJacobian(ofSide->refToCell(chiTau));
      target[point] = sign * ofSide->surfaceJacobian(chiTau) /
                      (weightAdjusted ? 1.0 : std::abs(jacobian.determinant()));
    }
  };
  scales(fault.element,
         fault.side,
         seissol::geometry::FaceOrientation::Local,
         -1.0,
         plusWeightAdjusted,
         face.scalePlus);
  const auto minusOrientation = fault.neighborElement.hasValue()
                                    ? static_cast<seissol::geometry::FaceOrientation>(
                                          meshReader.getElements()[fault.neighborElement.value()]
                                              .sideOrientations[fault.neighborSide])
                                    : seissol::geometry::FaceOrientation::Rotate0;
  scales(fault.neighborElement,
         fault.neighborSide,
         minusOrientation,
         1.0,
         minusWeightAdjusted,
         face.scaleMinus);
  return face;
}

void surfaceAreaAndVolume(const seissol::geometry::MeshReader& meshReader,
                          std::size_t meshId,
                          std::int8_t side,
                          double* surfaceArea,
                          double* volume) {
  const std::vector<Vertex>& vertices = meshReader.getVertices();
  const std::vector<Element>& elements = meshReader.getElements();

  CoordinateT normal{};
  CoordinateT tangent1{};
  CoordinateT tangent2{};
  MeshTools::normalAndTangents(elements[meshId], side, vertices, normal, tangent1, tangent2);

  *volume = MeshTools::volume(elements[meshId], vertices);
  *surfaceArea = MeshTools::surface(normal);
}

/**
 * Copies an eigen3 matrix to a 2D yateto tensor
 */
template <typename T, typename S, int Dim1, int Dim2>
void copyEigenToYateto(const Eigen::Matrix<T, Dim1, Dim2>& matrix,
                       yateto::DenseTensorView<2, S>& tensorView) {
  assert(tensorView.shape(0) == Dim1);
  assert(tensorView.shape(1) == Dim2);
  // (the dim praameters need to be int due to Eigen)

  tensorView.setZero();
  for (size_t row = 0; std::cmp_less(row, Dim1); ++row) {
    for (size_t col = 0; std::cmp_less(col, Dim2); ++col) {
      tensorView(row, col) = static_cast<S>(matrix(row, col));
    }
  }
}

/**
 * Copies an eigen3 matrix to a 2D yateto tensor; sparsely.
 */
template <typename T, typename S, int Dim1, int Dim2, size_t Dim1t>
void copyEigenToYateto(const Eigen::Matrix<T, Dim1, Dim2>& matrix,
                       yateto::CSCMatrixView<S, unsigned>& tensorView,
                       const std::array<size_t, Dim1t>& rowIdx) {
  // NOTE: shape(0) is the number of *logical* rows of the sparse matrix
  // (NumQuantities), not the number of stored ones. Only the row indices we
  // actually write have to be in range; they are ascending, so the last one
  // bounds them all.
  // (the dim parameters need to be int due to Eigen)
  static_assert(Dim1t == static_cast<size_t>(Dim1),
                "One target row index per row of the source matrix is required.");
  assert(rowIdx[Dim1t - 1] < tensorView.shape(0));
  // the target may be narrower than the source: the traction averaging matrices only carry the
  // components the frictional work is computed with, while the source also maps to the fluid
  // pressure. Writing past the pattern corrupts the neighboring entry.
  assert(tensorView.shape(1) <= static_cast<unsigned>(Dim2));

  tensorView.setZero();
  for (size_t row = 0; row < Dim1t; ++row) {
    for (size_t col = 0; col < tensorView.shape(1); ++col) {
      tensorView(rowIdx[row], col) = static_cast<S>(matrix(row, col));
    }
  }
}

/// The rotation of a material into the coordinates of the fault face `meshFace` at its quadrature
/// points.
template <typename Cfg>
FaultBondMatrices<Cfg> faultBondMatrices(const seissol::geometry::MeshReader& meshReader,
                                         std::size_t meshFace) {
  FaultBondMatrices<Cfg> bond;
  if constexpr (Curvilinear<Cfg>) {
    const auto coordinates = [](const auto& vector) {
      return CoordinateT{vector(0), vector(1), vector(2)};
    };
    const auto frames = seissol::dr::faultFramesAtPoints<Cfg>(meshFace, meshReader);
    for (std::size_t point = 0; point < frames.size(); ++point) {
      seissol::model::getBondMatrix(coordinates(frames[point].normal),
                                    coordinates(frames[point].tangent1),
                                    coordinates(frames[point].tangent2),
                                    bond.matrices[point]);
    }
  } else {
    // the normal/tangent vectors are already normalized
    const auto& fault = meshReader.getFault()[meshFace];
    seissol::model::getBondMatrix(fault.normal, fault.tangent1, fault.tangent2, bond.matrices[0]);
  }
  return bond;
}

/**
 * The "general" material case: impedance, eta and traction averaging matrices of a face whose
 * admittance is a full matrix, from the admittances of both sides, at the point `point` of the
 * face, where `bond` rotates a material into its coordinates.
 *
 * A template, so that the `if constexpr` below depends on MaterialT: every configuration
 * instantiates it with its own material, but the body is only compiled for the materials that take
 * this path.
 * Their code generator gives the traction averaging matrices the full pattern, and their Riemann
 * problem couples the traction components. Everything else, isotropic elastic and viscoelastic
 * included, uses the scalar impedances.
 */
template <typename Cfg, typename MaterialT>
void initializeFaultImpedance(const std::array<double, 36>& bond,
                              std::size_t meshFace,
                              std::size_t point,
                              const MaterialT& plusMaterial,
                              const MaterialT& minusMaterial,
                              seissol::dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                              seissol::dr::ImpedancesAndEta<Cfg>& impAndEta) {
  if constexpr (MaterialT::Type == seissol::model::MaterialType::Anisotropic ||
                MaterialT::Type == seissol::model::MaterialType::Poroelastic) {
    using ImpedanceCompute = seissol::model::ImpedanceCompute<MaterialT>;
    constexpr std::size_t N = ImpedanceCompute::Dim;
    // Zplus, Zminus and eta all share this dimension in the code generator
    static_assert(N == tensor::Zminus<Cfg>::Shape[0],
                  "The impedance tensors of the code generator do not match the material.");

    const auto plusLocal = seissol::model::getRotatedMaterialCoefficients(bond, plusMaterial);
    const auto minusLocal = seissol::model::getRotatedMaterialCoefficients(bond, minusMaterial);

    // Zplus/Zminus hold the *admittance* Y (traction -> velocity); eta is
    // (Y+ + Y-)^-1. For anisotropic materials Y is obtained in closed form
    // from the Christoffel matrix, which is exact also when qS1 and qS2 are
    // degenerate; for poroelasticity it comes from the Biot mass and stiffness
    // blocks in the same closed form.
    const auto faultImpedance =
        seissol::initializer::model::computeFaultImpedance(plusLocal, minusLocal);

    // The finite and consistency checks are a handful of flops per face and run in every
    // build: a material that is not positive definite produces NaN admittances right here,
    // and without the check the run only fails much later and somewhere else. Only the
    // self-adjointness and definiteness part costs an eigensolve, so that one stays behind
    // NDEBUG.
#ifdef NDEBUG
    constexpr bool CheckSelfAdjoint = false;
#else
    constexpr bool CheckSelfAdjoint = true;
#endif
    if (const auto violation =
            seissol::initializer::model::checkFaultImpedance(faultImpedance, CheckSelfAdjoint);
        violation.has_value()) {
      logError() << "Invalid dynamic rupture impedance at fault face" << meshFace << ":"
                 << *violation;
    }

    const auto& impedanceMatrix = faultImpedance.admittancePlus;
    const auto& impedanceNeigMatrix = faultImpedance.admittanceMinus;
    const auto& etaMatrix = faultImpedance.eta;
    // the kernel contracts Q["kq"] * tractionMatrix["qp"], i.e. it applies
    // the transpose -- and b = eta * Y is not symmetric for a bimaterial
    // anisotropic interface (a few percent for realistic contrasts).
    const Eigen::Matrix<double, N, N> bMatrix = faultImpedance.bPlus.transpose();
    const Eigen::Matrix<double, N, N> bNeigMatrix = faultImpedance.bMinus.transpose();

    auto impedanceView = init::Zplus<Cfg>::view::create(impedanceMatrices.impedance.at(point));
    auto impedanceNeigView =
        init::Zminus<Cfg>::view::create(impedanceMatrices.impedanceNeig.at(point));
    auto etaView = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(point));
    auto tractionPlusMatrix =
        init::tractionPlusMatrix<Cfg>::view::create(impedanceMatrices.tractionPlus.at(point));
    auto tractionMinusMatrix =
        init::tractionMinusMatrix<Cfg>::view::create(impedanceMatrices.tractionMinus.at(point));

    copyEigenToYateto(impedanceMatrix, impedanceView);
    copyEigenToYateto(impedanceNeigMatrix, impedanceNeigView);
    copyEigenToYateto(etaMatrix, etaView);
    // the rows of the traction averaging matrices; they have to match the sparsity pattern the
    // code generator builds for tractionPlusMatrix
    constexpr auto TractionRows = ImpedanceCompute::TractionIndices;
    copyEigenToYateto(bMatrix, tractionPlusMatrix, TractionRows);
    copyEigenToYateto(bNeigMatrix, tractionMinusMatrix, TractionRows);

    // reconstruction of the stress components outside of the Riemann problem; only needed by
    // the fault receiver output, which evaluates them on the plus side
    for (std::size_t col = 0; col < N; ++col) {
      for (std::size_t row = 0; row < 3; ++row) {
        impedanceMatrices.lateralStress.at(point)[col * 3 + row] =
            static_cast<Real<Cfg>>(faultImpedance.lateralStressPlus(row, col));
      }
    }

    if constexpr (MaterialT::Type == seissol::model::MaterialType::Poroelastic) {
      // The solid frame is isotropic, so the shear rows of the Biot admittance decouple from
      // the fault-normal/fluid block and carry the same entry twice. A scalar impedance is
      // therefore exact here, and taking it from the admittance is what keeps the paths that
      // read ImpedancesAndEta -- the friction update, the slip accumulation and the receiver
      // output -- on the same Z_s = sqrt(mu * rho1) as the Riemann solver. Note that rho1 is
      // the statically condensed density, not the density of the solid grains.
      const double invZs = faultImpedance.admittancePlus(1, 1);
      const double invZsNeig = faultImpedance.admittanceMinus(1, 1);
      const double etaS = faultImpedance.eta(1, 1);

      impAndEta.zs.set(point, 1.0 / invZs);
      impAndEta.zsNeig.set(point, 1.0 / invZsNeig);
      impAndEta.invZs.set(point, invZs);
      impAndEta.invZsNeig.set(point, invZsNeig);
      impAndEta.etaS.set(point, etaS);
      impAndEta.invEtaS.set(point, 1.0 / etaS);
    }
  }
}

/// The traction averaging matrices of the point `point` of a fault face whose impedances are
/// scalars: each side enters the traction of the interface with eta / Z of its own impedance. Their
/// rows are the quantities of what a cell transports that the traction is in, which are the first
/// of the state for a solver whose flux is linear (see dr::misc::TransportIndices); they have to
/// match the sparsity pattern the code generator builds for tractionPlusMatrix.
template <typename Cfg, typename MaterialT>
void setIsotropicTractionAveraging(seissol::dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                                   std::size_t point,
                                   const MaterialT& plusMaterial,
                                   const MaterialT& minusMaterial) {
  using QI = seissol::dr::misc::TransportIndices<Cfg>;
  auto tractionPlusMatrix =
      init::tractionPlusMatrix<Cfg>::view::create(impedanceMatrices.tractionPlus.at(point));
  auto tractionMinusMatrix =
      init::tractionMinusMatrix<Cfg>::view::create(impedanceMatrices.tractionMinus.at(point));
  const double cZpP = plusMaterial.getDensity() * plusMaterial.getPWaveSpeed();
  const double cZsP = plusMaterial.getDensity() * plusMaterial.getSWaveSpeed();
  const double cZpM = minusMaterial.getDensity() * minusMaterial.getPWaveSpeed();
  const double cZsM = minusMaterial.getDensity() * minusMaterial.getSWaveSpeed();
  const double etaP = cZpP * cZpM / (cZpP + cZpM);
  const double etaS = cZsP * cZsM / (cZsP + cZsM);

  tractionPlusMatrix.setZero();
  tractionPlusMatrix(QI::N, 0) = etaP / cZpP;
  tractionPlusMatrix(QI::T1, 1) = etaS / cZsP;
  tractionPlusMatrix(QI::T2, 2) = etaS / cZsP;

  tractionMinusMatrix.setZero();
  tractionMinusMatrix(QI::N, 0) = etaP / cZpM;
  tractionMinusMatrix(QI::T1, 1) = etaS / cZsM;
  tractionMinusMatrix(QI::T2, 2) = etaS / cZsM;
}

/// Writes TinvT, the transpose of matTinv. Through the view rather than through a kernel, because
/// TinvT is stored in whichever layout the projections read it from -- packed to its sparsity
/// pattern where the build can take a packed operand -- and a packed destination is not something
/// the generated copy can write. forall visits the entries the view actually stores, so the same
/// line fills a dense and a packed TinvT, and the entries a packed one leaves out are the ones the
/// rotation has no value for anyway.
///
/// A function of its own rather than part of the body of the loop over the faces: with the lambda
/// in an OpenMP loop, NVHPC 24.9 runs it wrongly with several threads.
template <typename Cfg, typename ViewT>
void transposeInverseRotation(const ViewT& matTinv, Real<Cfg>* dataTinvT) {
  auto tinvT = init::TinvT<Cfg>::view::create(dataTinvT);
  tinvT.forall([&matTinv](const auto* entry, auto& value) { value = matTinv(entry[1], entry[0]); });
}

/// Writes TinvT of a fault face of the configuration `Cfg`, which rotates what a cell transports
/// into the coordinates of the face: the state, whose inverse rotation the face has (matTinv),
/// where the flux of the solver is linear; the groups of what it transports, rotated one by one,
/// where it transports more than its state.
template <typename Cfg, typename ViewT>
void writeFaultRotation(const Fault& fault, const ViewT& matTinv, Real<Cfg>* dataTinvT) {
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    alignas(Alignment) Real<Cfg> transportTinvData[tensor::transportTinv<Cfg>::size()]{};
    auto transportTinv = init::transportTinv<Cfg>::view::create(transportTinvData);
    seissol::model::detail::writeRotationBlocks<true>(
        seissol::model::MaterialOf<Cfg>::TransportGroups,
        fault.normal,
        fault.tangent1,
        fault.tangent2,
        transportTinv);
    transposeInverseRotation<Cfg>(transportTinv, dataTinvT);
  } else {
    transposeInverseRotation<Cfg>(matTinv, dataTinvT);
  }
}

/**
 * The material on both sides of every fault face of the mesh at the points of the fault rule of the
 * configuration `Cfg` (see FaultSidesGenerator), per material file of the simulations, where the
 * material varies inside a cell.
 */
template <typename Cfg>
struct FaultSamples {
  using MaterialT = seissol::model::MaterialOf<Cfg>;
  std::vector<std::vector<MaterialT>> perFile;
  /// the material file of each copy of the cells
  std::vector<std::size_t> fileOfCopy;

  /// The material at the points of the side `side` (0 plus, 1 minus) of the fault face `meshFace`,
  /// for the copy `copy` of the cells.
  [[nodiscard]] const MaterialT*
      at(std::size_t copy, std::size_t meshFace, std::size_t side) const {
    return &perFile.at(fileOfCopy.at(copy))
                .at((2 * meshFace + side) * FaultSidesGenerator<Cfg>::PointsPerSide);
  }
};

/// The matrices of the faults faces of a layer of the configuration `Cfg`; where the material
/// varies inside a cell, from the material at the points of the faces, `faultSamples`.
template <typename Cfg>
void initializeDynamicRuptureMatricesOfLayer(DynamicRupture::Layer& layer,
                                             const seissol::geometry::MeshReader& meshReader,
                                             LTS::Storage& ltsStorage,
                                             const LTS::Backmap& backmap,
                                             const FaultSamples<Cfg>& faultSamples) {
  using real = Real<Cfg>;
  using MaterialT = seissol::model::MaterialOf<Cfg>;
  real matTData[tensor::T<Cfg>::size()]{};
  real matTinvData[tensor::Tinv<Cfg>::size()]{};

  const auto& fault = meshReader.getFault();

  const auto getDupOpt = [&](const auto& elem, std::size_t copy, std::size_t duplicate) {
    if (elem.hasValue()) {
      return backmap.getDup(elem.value(), copy, duplicate);
    }
    return std::optional<StoragePosition>();
  };

  const auto getDofs = [&](const StoragePosition& position) -> real* {
    const auto halo = ltsStorage.getColorMap().argument(position.color).halo;
    if (halo == HaloType::Ghost) {
      return ltsStorage.lookup<LTS::DofsHalo>(Cfg(), position);
    } else {
      return ltsStorage.lookup<LTS::Dofs>(Cfg(), position);
    }
  };

  auto* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>(Cfg());
  auto* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>(Cfg());
  auto* timeDerivativePlus = layer.var<DynamicRupture::TimeDerivativePlus>(Cfg());
  auto* timeDerivativeMinus = layer.var<DynamicRupture::TimeDerivativeMinus>(Cfg());
  auto* timeDerivativePlusDevice = layer.var<DynamicRupture::TimeDerivativePlusDevice>(Cfg());
  auto* timeDerivativeMinusDevice = layer.var<DynamicRupture::TimeDerivativeMinusDevice>(Cfg());
  auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  auto* imposedStatePlus =
      layer.var<DynamicRupture::ImposedStatePlus>(Cfg(), AllocationPlace::Host);
  auto* imposedStateMinus =
      layer.var<DynamicRupture::ImposedStateMinus>(Cfg(), AllocationPlace::Host);
  auto* fluxSolverPlus = layer.var<DynamicRupture::FluxSolverPlus>(Cfg(), AllocationPlace::Host);
  auto* fluxSolverMinus = layer.var<DynamicRupture::FluxSolverMinus>(Cfg(), AllocationPlace::Host);
  auto* imposedStatePlusDevice =
      layer.var<DynamicRupture::ImposedStatePlus>(Cfg(), AllocationPlace::Device);
  auto* imposedStateMinusDevice =
      layer.var<DynamicRupture::ImposedStateMinus>(Cfg(), AllocationPlace::Device);
  auto* fluxSolverPlusDevice =
      layer.var<DynamicRupture::FluxSolverPlus>(Cfg(), AllocationPlace::Device);
  auto* fluxSolverMinusDevice =
      layer.var<DynamicRupture::FluxSolverMinus>(Cfg(), AllocationPlace::Device);
  // the data of a face on the device, which a build for the host alone holds no copy of
  const auto onDevice = [](auto* data, std::size_t face) -> decltype(&data[face][0]) {
    return data == nullptr ? nullptr : &data[face][0];
  };
  auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>(Cfg());
  auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>(Cfg());
  auto* impAndEta = layer.var<DynamicRupture::ImpAndEta>(Cfg());
  auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  // only the configurations whose impedance belongs to the point, and whose cells transport more
  // than their state, write these
  // NOLINTBEGIN(misc-const-correctness)
  [[maybe_unused]] auto* nodalImpedanceParams =
      layer.var<DynamicRupture::NodalImpedanceParams>(Cfg());
  [[maybe_unused]] auto* sideLocalDataPlus = layer.var<DynamicRupture::SideLocalDataPlus>(Cfg());
  [[maybe_unused]] auto* sideLocalDataMinus = layer.var<DynamicRupture::SideLocalDataMinus>(Cfg());
  // NOLINTEND(misc-const-correctness)

  // The body of the loop holds no lambda: with one in it, NVHPC 24.9 runs the loop wrongly with
  // several threads (see transposeInverseRotation).
#pragma omp parallel for private(matTData, matTinvData) schedule(static)
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    const std::size_t meshFace = faceInformation[ltsFace].meshFace;
    assert(fault[meshFace].element.hasValue() || fault[meshFace].neighborElement.hasValue());

    const auto copy = faceInformation[ltsFace].copy;

    /// Face information
    // already set: faceInformation[ltsFace].meshFace = meshFace;
    faceInformation[ltsFace].plusSide = fault[meshFace].side;
    faceInformation[ltsFace].minusSide = fault[meshFace].neighborSide;
    // Face relation 1 addresses the minus side at a zero face orientation index, which the
    // canonical vertex numbering guarantees on every interior face. Both sides of an MPI
    // split fault face therefore agree on it without exchanging anything.
    faceInformation[ltsFace].faceRelation = 1;
    faceInformation[ltsFace].plusSideOnThisRank = fault[meshFace].element.hasValue();

    /// Look for time derivative mapping in all duplicates
    std::size_t derivativesMeshId = 0;
    std::int8_t derivativesSide = 0;
    if (fault[meshFace].element.hasValue()) {
      derivativesMeshId = fault[meshFace].element.value();
      derivativesSide = faceInformation[ltsFace].plusSide;
    } else {
      assert(fault[meshFace].neighborElement.hasValue());
      derivativesMeshId = fault[meshFace].neighborElement.value();
      derivativesSide = faceInformation[ltsFace].minusSide;
    }
    real* timeDofs1 = nullptr;
    real* timeDofs2 = nullptr;
    real* timeDerivative1 = nullptr;
    real* timeDerivative2 = nullptr;
    real* timeDerivative1Device = nullptr;
    real* timeDerivative2Device = nullptr;

    for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
      const auto positionOpt = backmap.getDup(derivativesMeshId, copy, duplicate);
      if (positionOpt.has_value()) {
        const auto position = *positionOpt;
        const auto& cellInformation = ltsStorage.lookup<LTS::CellInformation>(position);
        // the traces of the time derivatives the cell writes on the fault face, and those the cell
        // across it writes there
        if (timeDerivative1 == nullptr &&
            cellInformation.ltsSetup.faceBuffer(derivativesSide) == BufferType::Derivatives) {
          timeDerivative1 = ltsStorage.lookup<LTS::FaceBuffers>(Cfg(), position)[derivativesSide];
          timeDerivative1Device =
              ltsStorage.lookup<LTS::FaceBuffersDevice>(Cfg(), position)[derivativesSide];

          timeDofs1 = getDofs(position);
        }
        if (timeDerivative2 == nullptr &&
            cellInformation.ltsSetup.neighborBuffer(derivativesSide) == BufferType::Derivatives) {
          timeDerivative2 =
              static_cast<real*>(ltsStorage.lookup<LTS::FaceNeighbors>(position)[derivativesSide]);
          timeDerivative2Device = static_cast<real*>(
              ltsStorage.lookup<LTS::FaceNeighborsDevice>(position)[derivativesSide]);

          const auto& secondaryInformation = ltsStorage.lookup<LTS::SecondaryInformation>(position);
          timeDofs2 = getDofs(secondaryInformation.faceNeighbors[derivativesSide]);
        }
      }
    }

    assert(timeDerivative1 != nullptr && timeDerivative2 != nullptr);

    if (fault[meshFace].element.hasValue()) {
      timeDofsPlus[ltsFace] = timeDofs1;
      timeDofsMinus[ltsFace] = timeDofs2;
      timeDerivativePlus[ltsFace] = timeDerivative1;
      timeDerivativeMinus[ltsFace] = timeDerivative2;
      timeDerivativePlusDevice[ltsFace] = timeDerivative1Device;
      timeDerivativeMinusDevice[ltsFace] = timeDerivative2Device;
    } else {
      timeDofsPlus[ltsFace] = timeDofs2;
      timeDofsMinus[ltsFace] = timeDofs1;
      timeDerivativePlus[ltsFace] = timeDerivative2;
      timeDerivativeMinus[ltsFace] = timeDerivative1;
      timeDerivativePlusDevice[ltsFace] = timeDerivative2Device;
      timeDerivativeMinusDevice[ltsFace] = timeDerivative1Device;
    }

    assert(timeDerivativePlus[ltsFace] != nullptr && timeDerivativeMinus[ltsFace] != nullptr);

    /// DR mapping for elements
    for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
      const auto plusLtsId = getDupOpt(fault[meshFace].element, copy, duplicate);
      const auto minusLtsId = getDupOpt(fault[meshFace].neighborElement, copy, duplicate);

      assert(duplicate != 0 || plusLtsId.has_value() || minusLtsId.has_value());

      if (plusLtsId.has_value()) {

#pragma omp critical
        {
          auto& mapping = ltsStorage.lookup<LTS::DRMapping>(
              Cfg(), *plusLtsId)[faceInformation[ltsFace].plusSide];
          mapping.side = faceInformation[ltsFace].plusSide;
          mapping.faceRelation = 0;
          mapping.godunov = &imposedStatePlus[ltsFace][0];
          mapping.fluxSolver = &fluxSolverPlus[ltsFace][0];
          auto& mappingDevice = ltsStorage.lookup<LTS::DRMappingDevice>(
              Cfg(), *plusLtsId)[faceInformation[ltsFace].plusSide];
          mappingDevice.side = faceInformation[ltsFace].plusSide;
          mappingDevice.faceRelation = 0;
          mappingDevice.godunov = onDevice(imposedStatePlusDevice, ltsFace);
          mappingDevice.fluxSolver = onDevice(fluxSolverPlusDevice, ltsFace);
        }
      }
      if (minusLtsId.has_value()) {

#pragma omp critical
        {
          auto& mapping = ltsStorage.lookup<LTS::DRMapping>(
              Cfg(), *minusLtsId)[faceInformation[ltsFace].minusSide];
          mapping.side = faceInformation[ltsFace].minusSide;
          mapping.faceRelation = faceInformation[ltsFace].faceRelation;
          mapping.godunov = &imposedStateMinus[ltsFace][0];
          mapping.fluxSolver = &fluxSolverMinus[ltsFace][0];
          auto& mappingDevice = ltsStorage.lookup<LTS::DRMappingDevice>(
              Cfg(), *minusLtsId)[faceInformation[ltsFace].minusSide];
          mappingDevice.side = faceInformation[ltsFace].minusSide;
          mappingDevice.faceRelation = faceInformation[ltsFace].faceRelation;
          mappingDevice.godunov = onDevice(imposedStateMinusDevice, ltsFace);
          mappingDevice.fluxSolver = onDevice(fluxSolverMinusDevice, ltsFace);
        }
      }
    }

    /// Transformation matrix
    auto matT = init::T<Cfg>::view::create(matTData);
    auto matTinv = init::Tinv<Cfg>::view::create(matTinvData);
    seissol::model::getFaceRotationMatrix<Cfg>(
        fault[meshFace].normal, fault[meshFace].tangent1, fault[meshFace].tangent2, matT, matTinv);

    /// Materials
    const seissol::model::MaterialOf<Cfg>* plusMaterial = nullptr;
    const seissol::model::MaterialOf<Cfg>* minusMaterial = nullptr;
    const auto plusLtsId = getDupOpt(fault[meshFace].element, copy, 0);
    const auto minusLtsId = getDupOpt(fault[meshFace].neighborElement, copy, 0);

    assert(plusLtsId.has_value() || minusLtsId.has_value());

    if (plusLtsId.has_value()) {
      const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(*plusLtsId);
      plusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(cellMaterialData.local);
      minusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(
          cellMaterialData.neighbor[faceInformation[ltsFace].plusSide]);
    } else {
      if (!minusLtsId.has_value()) {
        logError() << "The fault face" << meshFace << "has no adjacent cell on this rank.";
      }
      const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(*minusLtsId);
      plusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(
          cellMaterialData.neighbor[faceInformation[ltsFace].minusSide]);
      minusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(cellMaterialData.local);
    }

    if (plusMaterial == nullptr || minusMaterial == nullptr) {
      logError() << "Materials on both sides of a fault face do not match.";
    }

    // The cell of a side, where it is on this rank; a side on another rank is set up there. A side
    // whose cell is weight-adjusted lifts without material, as its other faces do.
    const auto* plusCell =
        plusLtsId.has_value() ? &ltsStorage.lookup<LTS::CellInformation>(*plusLtsId) : nullptr;
    const auto* minusCell =
        minusLtsId.has_value() ? &ltsStorage.lookup<LTS::CellInformation>(*minusLtsId) : nullptr;
    const bool plusWeightAdjusted = plusCell != nullptr && plusCell->weightAdjusted;
    const bool minusWeightAdjusted = minusCell != nullptr && minusCell->weightAdjusted;

    // The material at the points of the fault. Where it does not vary inside a cell every point
    // sees the cell's own material, so the two arrays hold one entry and the loops below collapse.
    std::array<MaterialT, seissol::dr::ImpedancePoints<Cfg>> plusAtPoints{};
    std::array<MaterialT, seissol::dr::ImpedancePoints<Cfg>> minusAtPoints{};
    if constexpr (NodalMaterial<Cfg>) {
      // Both sides were asked for the material at the points of the fault, each inside its own
      // cell; the points carry one Riemann problem per fused simulation, all of them with the same
      // material.
      const auto* plusSamples = faultSamples.at(copy, meshFace, 0);
      const auto* minusSamples = faultSamples.at(copy, meshFace, 1);
      for (std::size_t point = 0; point < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          plusAtPoints[sim + Cfg::NumSimulations * point] = plusSamples[point];
          minusAtPoints[sim + Cfg::NumSimulations * point] = minusSamples[point];
        }
      }

      // The points are padded to the vector width. Nothing reads the padding, but the impedances
      // of every point are formed, so the padding takes the material of the cell.
      constexpr std::size_t FaultPoints =
          seissol::dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
      for (std::size_t point = FaultPoints; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        plusAtPoints[point] = *plusMaterial;
        minusAtPoints[point] = *minusMaterial;
      }
    } else {
      plusAtPoints[0] = *plusMaterial;
      minusAtPoints[0] = *minusMaterial;
    }

    // keep the wave speeds, and calculate the impedances Z and eta from them
    for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
      dr::setWaveSpeeds<Cfg>(waveSpeedsPlus[ltsFace], point, plusAtPoints[point]);
      dr::setWaveSpeeds<Cfg>(waveSpeedsMinus[ltsFace], point, minusAtPoints[point]);
      dr::setIsotropicImpedance<Cfg>(
          impAndEta[ltsFace], point, waveSpeedsPlus[ltsFace], waveSpeedsMinus[ltsFace]);
    }

    // The material in the coordinates of the fault, which the impedances and the lift are formed
    // from; rotating an isotropic material changes nothing. A curved face has coordinates of its
    // own at every point.
    const auto bond = faultBondMatrices<Cfg>(meshReader, meshFace);

    switch (plusMaterial->getMaterialType()) {
    case seissol::model::MaterialType::Anisotropic:
      [[fallthrough]];
    case seissol::model::MaterialType::Poroelastic: {
      for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        // the padding takes the coordinates of the first point
        initializeFaultImpedance<Cfg>(bond.at(dr::quadraturePointOf<Cfg>(point).value_or(0)),
                                      meshFace,
                                      point,
                                      plusAtPoints[point],
                                      minusAtPoints[point],
                                      impedanceMatrices[ltsFace],
                                      impAndEta[ltsFace]);
      }
      break;
    }
    default: {
      if constexpr (!seissol::model::MaterialOf<Cfg>::SupportsDR) {
        logError() << "The Dynamic Rupture mechanism does not work with the given material yet. "
                      "(built with:"
                   << seissol::model::MaterialOf<Cfg>::Text << ")";
      }

      // the "fast" case, for isotropic elastic/viscoelastic: the scalar impedances above are the
      // whole Riemann problem, so of the impedance matrices it needs only the traction averaging
      // weights; the admittances, eta and the lateral stress map stay unset.
      for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        setIsotropicTractionAveraging<Cfg>(
            impedanceMatrices[ltsFace], point, plusAtPoints[point], minusAtPoints[point]);
      }
      break;
    }
    }

    // a face that may be curved has its rotation, and with it its scales, at each of its points; a
    // damaged cell that may be curved is weighed with its Jacobian determinant after its faces have
    // lifted (CurvedParameters), as a weight-adjusted one is
    [[maybe_unused]] const auto atPoints =
        MayBeCurved<Cfg> ? faultFaceAtPoints<Cfg>(meshReader,
                                                  meshFace,
                                                  CurvedParameters<Cfg> || plusWeightAdjusted,
                                                  CurvedParameters<Cfg> || minusWeightAdjusted)
                         : FaultFaceAtPoints<Cfg>{};
    if constexpr (MayBeCurved<Cfg>) {
      std::copy(atPoints.rotationIntoFault.begin(),
                atPoints.rotationIntoFault.end(),
                godunovData[ltsFace].dataTinvT);
    } else {
      writeFaultRotation<Cfg>(fault[meshFace], matTinv, godunovData[ltsFace].dataTinvT);
    }

    double plusSurfaceArea = 0;
    double plusVolume = 0;
    double minusSurfaceArea = 0;
    double minusVolume = 0;
    double surfaceArea = 0;
    if (fault[meshFace].element.hasValue()) {
      surfaceAreaAndVolume(meshReader,
                           fault[meshFace].element.value(),
                           fault[meshFace].side,
                           &plusSurfaceArea,
                           &plusVolume);
      surfaceArea = plusSurfaceArea;
    } else {
      /// Blow up solution on purpose if used by mistake
      plusSurfaceArea = 1.e99;
      plusVolume = 1.0;
    }
    if (fault[meshFace].neighborElement.hasValue()) {
      surfaceAreaAndVolume(meshReader,
                           fault[meshFace].neighborElement.value(),
                           fault[meshFace].neighborSide,
                           &minusSurfaceArea,
                           &minusVolume);
      surfaceArea = minusSurfaceArea;
    } else {
      /// Blow up solution on purpose if used by mistake
      minusSurfaceArea = 1.e99;
      minusVolume = 1.0;
    }
    // a face that may be curved has the mean of its surface Jacobian, and the one of every point
    godunovData[ltsFace].doubledSurfaceArea =
        MayBeCurved<Cfg> ? atPoints.doubledSurfaceArea : 2.0 * surfaceArea;
    if constexpr (MayBeCurved<Cfg>) {
      std::copy(atPoints.surfaceJacobians.begin(),
                atPoints.surfaceJacobians.end(),
                godunovData[ltsFace].surfaceJacobians);
    }

    // A damaged cell that may be curved weighs with its Jacobian determinant J at the points of its
    // step (CurvedParameters), and lifts every face without 1 / J: a straight-sided one has a J of
    // six times its volume. (Its fault faces lift per point, see below, with the scales of
    // faultFaceAtPoints; the matrix per side stays for a straight build.)
    const double plusWeight = CurvedParameters<Cfg> ? 6.0 * plusVolume : 1.0;
    const double minusWeight = CurvedParameters<Cfg> ? 6.0 * minusVolume : 1.0;
    const double fluxScalePlus = -2.0 * plusSurfaceArea / (6.0 * plusVolume) * plusWeight;
    const double fluxScaleMinus = 2.0 * minusSurfaceArea / (6.0 * minusVolume) * minusWeight;

    // The flux through the face is the Jacobian along its normal. The imposed state is given in the
    // coordinates of the face, which T rotates back, so it is the x Jacobian of the material in
    // those coordinates, as for every other face (cf. CellLocalMatrices.cpp); that of the material
    // as given only coincides with it for a material that is the same in every direction. Either
    // form of the lift takes the material rotated so, with `bond`.
    if constexpr (kernels::TransportsMoreThanState<Cfg>) {
      // what the solver of either side keeps of its material, with which the elementwise output
      // forms what the cell transports from its state
      seissol::model::initializeSpecificLocalData<Cfg>(
          *plusMaterial, 0.0, &sideLocalDataPlus[ltsFace]);
      seissol::model::initializeSpecificLocalData<Cfg>(
          *minusMaterial, 0.0, &sideLocalDataMinus[ltsFace]);
      if constexpr (NodalParameters<Cfg>) {
        // and where the material varies inside a cell, the material of each side at the points its
        // step evaluates the response at, as its cell has it; the cell of a side on another rank
        // is the ghost cell across the face from the side on this one
        const bool plusHere = plusLtsId.has_value();
        const auto here = plusHere ? *plusLtsId : *minusLtsId;
        const auto across = ltsStorage.lookup<LTS::SecondaryInformation>(here)
                                .faceNeighbors[plusHere ? faceInformation[ltsFace].plusSide
                                                        : faceInformation[ltsFace].minusSide];
        const auto plusPosition = plusHere ? here : across;
        const auto minusPosition = minusLtsId.has_value() ? *minusLtsId : across;
        using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, MaterialT>;
        Setup::initializeNodalParameters(
            ltsStorage.lookup<LTS::NodalMaterialData>(Cfg(), plusPosition),
            &sideLocalDataPlus[ltsFace]);
        Setup::initializeNodalParameters(
            ltsStorage.lookup<LTS::NodalMaterialData>(Cfg(), minusPosition),
            &sideLocalDataMinus[ltsFace]);
      }
    }
    if constexpr (seissol::dr::NodalImpedance<Cfg>) {
      // what the impedance of a point needs besides the state there, from the material of the two
      // sides at the point, as the impedances above; the strain a side carries before the first
      // timestep is given in the frame of the mesh, and the state a point reads in the frame of the
      // face (the one of the fault, in which its initial stress is given), so it is turned once,
      // here
      auto& parameters = nodalImpedanceParams[ltsFace];
      static_assert(std::remove_reference_t<decltype(parameters)>::Count ==
                        seissol::dr::ImpedancePoints<Cfg>,
                    "the parameters of the impedance are read where the impedances are");
      // Where the face may be curved, each point has its own frame, in which the friction solves
      // and the initial stress is given (BaseDRInitializer), and so in which the background is
      // held; the points the padding adds take the first.
      for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        const auto& normal = fault[meshFace].normal;
        const auto& tangent1 = fault[meshFace].tangent1;
        const auto& tangent2 = fault[meshFace].tangent2;
        if constexpr (MayBeCurved<Cfg>) {
          const auto& frame =
              atPoints.frames[seissol::dr::quadraturePointOf<Cfg>(point).value_or(0)];
          seissol::model::damage::setNodalImpedanceParameters(plusAtPoints[point],
                                                              minusAtPoints[point],
                                                              frame.normal,
                                                              frame.tangent1,
                                                              frame.tangent2,
                                                              parameters.values[point]);
        } else {
          seissol::model::damage::setNodalImpedanceParameters(plusAtPoints[point],
                                                              minusAtPoints[point],
                                                              normal,
                                                              tangent1,
                                                              tangent2,
                                                              parameters.values[point]);
        }
      }
    }
    if constexpr (NodalFaultFlux<Cfg>) {
      // the lift of every point from the material there, as the impedances are, with the rotation
      // and the scale of the point where the face may be curved
      std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> scalesPlus{};
      std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> scalesMinus{};
      scalesPlus.fill(fluxScalePlus);
      scalesMinus.fill(fluxScaleMinus);
      const Real<Cfg>* rotation = matTData;
      if constexpr (Curvilinear<Cfg>) {
        scalesPlus = atPoints.scalePlus;
        scalesMinus = atPoints.scaleMinus;
        rotation = atPoints.rotationOutOfFault.data();
      }
      setPointwiseFaultFlux<Cfg>(fluxSolverPlus[ltsFace],
                                 rotation,
                                 scalesPlus,
                                 plusAtPoints,
                                 *plusMaterial,
                                 bond,
                                 plusWeightAdjusted);
      setPointwiseFaultFlux<Cfg>(fluxSolverMinus[ltsFace],
                                 rotation,
                                 scalesMinus,
                                 minusAtPoints,
                                 *minusMaterial,
                                 bond,
                                 minusWeightAdjusted);
    } else if constexpr (PointwiseFaultFlux<Cfg>) {
      // a damaged cell that may be curved: the two scales of each point, with its rotation
      setScaledPointwiseFaultFlux<Cfg>(fluxSolverPlus[ltsFace],
                                       atPoints.rotationOutOfFault.data(),
                                       atPoints.scalePlus,
                                       plusAtPoints);
      setScaledPointwiseFaultFlux<Cfg>(fluxSolverMinus[ltsFace],
                                       atPoints.rotationOutOfFault.data(),
                                       atPoints.scaleMinus,
                                       minusAtPoints);
    } else {
      setMatrixFaultFlux<Cfg>(fluxSolverPlus[ltsFace],
                              matTData,
                              fluxScalePlus,
                              *plusMaterial,
                              bond.at(0),
                              plusWeightAdjusted);
      setMatrixFaultFlux<Cfg>(fluxSolverMinus[ltsFace],
                              matTData,
                              fluxScaleMinus,
                              *minusMaterial,
                              bond.at(0),
                              minusWeightAdjusted);
    }
  }
}

/// The material where the faces of the faults of the configuration `Cfg` need it, asked for there
/// rather than taken from the samples inside the cells: the two sides of a fault face each see the
/// material of their own cell at the points of the fault rule. Only where the material varies
/// inside a cell; none else.
template <typename Cfg>
FaultSamples<Cfg> faultSamplesOf(const seissol::geometry::MeshReader& meshReader,
                                 const MaterialSource& materialSource,
                                 const data::ModelLoader& loader) {
  if constexpr (!NodalMaterial<Cfg>) {
    return {};
  } else {
    using MaterialT = seissol::model::MaterialOf<Cfg>;
    FaultSamples<Cfg> faultSamples;
    const parameters::SimulationFiles materialFiles(materialSource.files);
    const auto generator = std::make_shared<FaultSidesGenerator<Cfg>>(meshReader);
    for (const auto& file : materialFiles.files) {
      auto& samples = faultSamples.perFile.emplace_back();
      MaterialParameterDB<MaterialT> parameterDB;
      parameterDB.setMaterialVector(&samples);
      parameterDB.evaluate(*loader(file, {"x", "y", "z"}), *generator);
#pragma omp parallel for schedule(static)
      for (std::size_t i = 0; i < samples.size(); ++i) {
        samples[i].initialize(materialSource.wavePropagation);
      }
    }
    // the copy c of the cells holds the simulations from c times the fused ones on
    for (std::size_t first = 0; first < materialFiles.fileOfSimulation.size();
         first += Cfg::NumSimulations) {
      faultSamples.fileOfCopy.push_back(materialFiles.fileOfSimulation[first]);
    }
    return faultSamples;
  }
}

} // namespace

void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage,
                                      const MaterialSource& materialSource,
                                      const data::ModelLoader& loader) {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    bool hasFaces = false;
    for (const auto& layer : drStorage.leaves(Ghost)) {
      hasFaces =
          hasFaces || (layer.getIdentifier().config == configIdOf<Cfg>() && layer.size() > 0);
    }
    if (!hasFaces) {
      return;
    }

    if constexpr (!seissol::model::MaterialOf<Cfg>::SupportsDR) {
      logError() << "The Dynamic Rupture mechanism does not work with the given material yet. "
                    "(built with:"
                 << seissol::model::MaterialOf<Cfg>::Text << ")";
    } else {
      const auto faultSamples = faultSamplesOf<Cfg>(meshReader, materialSource, loader);

      for (auto& layer : drStorage.leaves(Ghost)) {
        if (layer.getIdentifier().config == configIdOf<Cfg>()) {
          initializeDynamicRuptureMatricesOfLayer<Cfg>(
              layer, meshReader, ltsStorage, backmap, faultSamples);
        }
      }
    }
  });
}

} // namespace seissol::initializer
