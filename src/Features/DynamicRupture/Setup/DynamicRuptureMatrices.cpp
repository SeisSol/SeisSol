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
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Impedances.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Setup/FaultFlux.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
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
#include "WavePropagation/Physics/damage/FaultImpedance.h"
#include "WavePropagation/Setup/BackgroundTrace.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <any>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <mpi.h>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/**
 * A fault face of the configuration `Cfg` as its two sides lift from it, at each of its points
 * where it may be curved, and once for the face otherwise: the axes of the coordinates of the
 * fault, the rotation of a material into these coordinates, that of what a cell transports into
 * them (transposed, as DRGodunovData::dataTinvT) and the one back out of them (as
 * kernels::FaultFluxLayout), the scale each side lifts with -- the surface Jacobian, over the
 * Jacobian determinant of the cell of that side at the point unless that cell is weighed with it
 * after its faces have lifted (a weight-adjusted one, see CurvedCell::setWeightScale, and a damaged
 * one that may be curved, CurvedParameters), with the sign of the side -- and the doubled area of
 * the face.
 */
template <typename Cfg>
struct FaultFace {
  std::vector<seissol::geometry::FaultFrame> frames;
  FaultBondMatrices<Cfg> bond;
  std::vector<Real<Cfg>> rotationIntoFault;
  std::vector<Real<Cfg>> rotationOutOfFault;
  /// of the plus and of the minus side; the same at every point of a plane face
  std::array<std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>>, 2> scales{};
  /// only where the face may be curved
  std::array<double, seissol::dr::misc::NumBoundaryGaussPoints<Cfg>> surfaceJacobians{};
  double doubledSurfaceArea{};

  /// The axes at the point `paddedPoint` of the arrays of the face; the padding takes those of the
  /// first point.
  [[nodiscard]] const seissol::geometry::FaultFrame& frameAt(std::size_t paddedPoint) const {
    const auto point = seissol::dr::quadraturePointOf<Cfg>(paddedPoint).value_or(0);
    return frames[MayBeCurved<Cfg> ? point : 0];
  }
};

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

/// Writes TinvT, the transpose of `matTinv`. Through the view rather than through a kernel, because
/// TinvT is stored in whichever layout the projections read it from -- packed to its sparsity
/// pattern where the build can take a packed operand -- and a packed destination is not something
/// the generated copy can write. forall visits the entries the view actually stores, so the same
/// line fills a dense and a packed TinvT, and the entries a packed one leaves out are the ones the
/// rotation has no value for anyway.
template <typename Cfg, typename ViewT>
void transposeInverseRotation(const ViewT& matTinv, Real<Cfg>* dataTinvT) {
  init::TinvT<Cfg>::view::create(dataTinvT).forall(
      [&matTinv](const auto* entry, auto& value) { value = matTinv(entry[1], entry[0]); });
}

/// Writes TinvT of the plane fault face `fault` of the configuration `Cfg`, which rotates what a
/// cell transports into the coordinates of the fault: the state, whose inverse rotation the face
/// has (`matTinv`), where the flux of the solver is linear; the groups of what it transports,
/// rotated one by one, where it transports more than its state.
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

/// Sets the rotations, the scales and the areas of the fault face `meshFace`, which may be curved.
template <typename Cfg>
void setCurvedFace(FaultFace<Cfg>& face,
                   const seissol::geometry::MeshReader& meshReader,
                   std::size_t meshFace,
                   const std::array<bool, 2>& weightAdjusted) {
  using real = Real<Cfg>;
  constexpr auto NumBoundaryGaussPoints = seissol::dr::misc::NumBoundaryGaussPoints<Cfg>;
  const auto& fault = meshReader.getFault()[meshFace];
  face.frames = seissol::dr::faultFramesAtPoints<Cfg>(meshFace, meshReader);
  const auto& frames = face.frames;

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

  // a side that is not on this rank blows up the solution if its scale is used by mistake
  const auto scales = [&](const auto& element,
                          std::int8_t side,
                          seissol::geometry::FaceOrientation orientation,
                          double sign,
                          bool withoutMaterial,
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
                      (withoutMaterial ? 1.0 : std::abs(jacobian.determinant()));
    }
  };
  scales(fault.element,
         fault.side,
         seissol::geometry::FaceOrientation::Local,
         -1.0,
         CurvedParameters<Cfg> || weightAdjusted[0],
         face.scales[0]);
  const auto minusOrientation = fault.neighborElement.hasValue()
                                    ? static_cast<seissol::geometry::FaceOrientation>(
                                          meshReader.getElements()[fault.neighborElement.value()]
                                              .sideOrientations[fault.neighborSide])
                                    : seissol::geometry::FaceOrientation::Rotate0;
  scales(fault.neighborElement,
         fault.neighborSide,
         minusOrientation,
         1.0,
         CurvedParameters<Cfg> || weightAdjusted[1],
         face.scales[1]);
}

/// The area of the side `side` of the cell `element`, and the volume of the cell; for a cell that
/// is not on this rank, values that blow up the solution if they are used by mistake.
std::pair<double, double> surfaceAreaAndVolume(const seissol::geometry::MeshReader& meshReader,
                                               const OptionalSize& element,
                                               std::int8_t side) {
  if (!element.hasValue()) {
    return {1.e99, 1.0};
  }
  const std::vector<Vertex>& vertices = meshReader.getVertices();
  const Element& cell = meshReader.getElements()[element.value()];

  CoordinateT normal{};
  CoordinateT tangent1{};
  CoordinateT tangent2{};
  MeshTools::normalAndTangents(cell, side, vertices, normal, tangent1, tangent2);
  return {MeshTools::surface(normal), MeshTools::volume(cell, vertices)};
}

/// Sets the rotations, the scales and the area of the plane fault face `meshFace`.
template <typename Cfg>
void setPlaneFace(FaultFace<Cfg>& face,
                  const seissol::geometry::MeshReader& meshReader,
                  std::size_t meshFace) {
  const auto& fault = meshReader.getFault()[meshFace];
  const auto toEigen = [](const CoordinateT& vector) {
    return Eigen::Vector3d(vector[0], vector[1], vector[2]);
  };
  face.frames.push_back(seissol::geometry::FaultFrame{.normal = toEigen(fault.normal),
                                                      .tangent1 = toEigen(fault.tangent1),
                                                      .tangent2 = toEigen(fault.tangent2)});

  std::vector<Real<Cfg>> inverse(tensor::Tinv<Cfg>::size());
  face.rotationOutOfFault.resize(tensor::T<Cfg>::size());
  auto matT = init::T<Cfg>::view::create(face.rotationOutOfFault.data());
  auto matTinv = init::Tinv<Cfg>::view::create(inverse.data());
  seissol::model::getFaceRotationMatrix<Cfg>(
      fault.normal, fault.tangent1, fault.tangent2, matT, matTinv);

  face.rotationIntoFault.resize(tensor::TinvT<Cfg>::size());
  writeFaultRotation<Cfg>(fault, matTinv, face.rotationIntoFault.data());

  const auto [plusArea, plusVolume] = surfaceAreaAndVolume(meshReader, fault.element, fault.side);
  const auto [minusArea, minusVolume] =
      surfaceAreaAndVolume(meshReader, fault.neighborElement, fault.neighborSide);
  face.scales[0].fill(-2.0 * plusArea / (6.0 * plusVolume));
  face.scales[1].fill(2.0 * minusArea / (6.0 * minusVolume));
  face.doubledSurfaceArea = 2.0 * (fault.neighborElement.hasValue() ? minusArea : plusArea);
}

/// The fault face `meshFace` for the sides to lift from; `weightAdjusted` says which of the cells
/// of the two sides are weight-adjusted.
template <typename Cfg>
FaultFace<Cfg> faultFaceOf(const seissol::geometry::MeshReader& meshReader,
                           std::size_t meshFace,
                           const std::array<bool, 2>& weightAdjusted) {
  FaultFace<Cfg> face;
  face.bond = faultBondMatrices<Cfg>(meshReader, meshFace);
  if constexpr (MayBeCurved<Cfg>) {
    setCurvedFace<Cfg>(face, meshReader, meshFace, weightAdjusted);
  } else {
    setPlaneFace<Cfg>(face, meshReader, meshFace);
  }
  return face;
}

/// Hands the rotation of a trace into the coordinates of the fault and the areas of the face `face`
/// to the evaluations of the traces there.
template <typename Cfg>
void setGodunovData(DRGodunovData<Cfg>& godunovData, const FaultFace<Cfg>& face) {
  std::copy(face.rotationIntoFault.begin(), face.rotationIntoFault.end(), godunovData.dataTinvT);
  godunovData.doubledSurfaceArea = face.doubledSurfaceArea;
  if constexpr (MayBeCurved<Cfg>) {
    std::copy(
        face.surfaceJacobians.begin(), face.surfaceJacobians.end(), godunovData.surfaceJacobians);
  }
}

/**
 * The medium on one side of a fault face of the configuration `Cfg` at a point, as the Riemann
 * problem of the face takes it: the density and the wave speeds; and where the face takes the
 * impedances as matrices, the admittance of the medium in the coordinates of the fault and what the
 * traction does there to the stress components outside of the Riemann problem (see
 * model::ImpedanceCompute).
 */
template <typename Cfg, bool Full = seissol::dr::FullFaultImpedance<Cfg>>
struct FaultMedium {
  seissol::model::IsotropicWaveSpeeds speeds{};
};

template <typename Cfg>
struct FaultMedium<Cfg, true> {
  using Impedance = seissol::model::ImpedanceCompute<seissol::model::MaterialOf<Cfg>>;
  seissol::model::IsotropicWaveSpeeds speeds{};
  Impedance::Matrix admittance;
  Impedance::LateralMatrix lateralStress;
};

/**
 * The material `material` as the medium on one side of a fault face of the configuration `Cfg` at a
 * point of it, where `bond` rotates a material into the coordinates of the fault.
 *
 * It may be the material of another configuration, whose Riemann problem has less to it. A solid
 * without a fluid then seals the face to that of the other side: no pressure drives a flux through
 * it, i.e. the row and the column of the fluid of its admittance are zero. A damaged solid is the
 * one of its undamaged moduli.
 */
template <typename Cfg, typename MaterialT>
FaultMedium<Cfg> faultMedium(const MaterialT& material, const std::array<double, 36>& bond) {
  if constexpr (std::is_same_v<MaterialT, seissol::model::DamageMaterial>) {
    return faultMedium<Cfg>(material.undamagedSolid(), bond);
  } else {
    FaultMedium<Cfg> medium;
    medium.speeds = seissol::model::IsotropicWaveSpeeds{.density = material.getDensity(),
                                                        .pWaveVelocity = material.getPWaveSpeed(),
                                                        .sWaveVelocity = material.getSWaveSpeed()};
    if constexpr (seissol::dr::FullFaultImpedance<Cfg>) {
      using Impedance = seissol::model::ImpedanceCompute<MaterialT>;
      static_assert(Impedance::Dim <= FaultMedium<Cfg>::Impedance::Dim);
      typename Impedance::LateralMatrix lateralStress = Impedance::LateralMatrix::Zero();
      const auto admittance = seissol::model::computeAdmittance(
          seissol::model::getRotatedMaterialCoefficients(bond, material), &lateralStress);
      medium.admittance.setZero();
      medium.admittance.template topLeftCorner<Impedance::Dim, Impedance::Dim>() = admittance;
      medium.lateralStress.setZero();
      medium.lateralStress.template leftCols<Impedance::Dim>() = lateralStress;
    }
    return medium;
  }
}

/**
 * The "general" material case: impedance, eta and traction averaging matrices of a face whose
 * admittance is a full matrix (dr::FullFaultImpedance, see model::FaultImpedance), from the media
 * of both sides at the point `point` of the face. The code generator gives the traction averaging
 * matrices of these configurations the full pattern.
 */
template <typename Cfg>
void setFullImpedance(std::size_t meshFace,
                      std::size_t point,
                      const FaultMedium<Cfg>& plus,
                      const FaultMedium<Cfg>& minus,
                      seissol::dr::ImpedanceMatrices<Cfg>& impedanceMatrices) {
  using MaterialT = seissol::model::MaterialOf<Cfg>;
  using ImpedanceCompute = seissol::model::ImpedanceCompute<MaterialT>;
  constexpr std::size_t N = ImpedanceCompute::Dim;
  // Zplus, Zminus and eta all share this dimension in the code generator
  static_assert(N == tensor::Zminus<Cfg>::Shape[0],
                "The impedance tensors of the code generator do not match the material.");

  // Zplus/Zminus hold the *admittance* Y (traction -> velocity); eta is
  // (Y+ + Y-)^-1. For anisotropic materials Y is obtained in closed form
  // from the Christoffel matrix, which is exact also when qS1 and qS2 are
  // degenerate; for poroelasticity it comes from the Biot mass and stiffness
  // blocks in the same closed form.
  auto faultImpedance = seissol::initializer::model::assembleFaultImpedance<MaterialT>(
      plus.admittance, minus.admittance);
  faultImpedance.lateralStressPlus = plus.lateralStress;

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
}

/// The traction averaging matrices of the point `point` of a fault face whose impedances are
/// scalars: each side enters the traction of the interface with eta / Z of its own impedance. Their
/// rows are the quantities of what a cell transports that the traction is in, which are the first
/// of the state for a solver whose flux is linear (see dr::misc::TransportIndices); they have to
/// match the sparsity pattern the code generator builds for tractionPlusMatrix.
template <typename Cfg>
void setIsotropicTractionAveraging(seissol::dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                                   std::size_t point,
                                   const seissol::model::IsotropicWaveSpeeds& plus,
                                   const seissol::model::IsotropicWaveSpeeds& minus) {
  using QI = seissol::dr::misc::TransportIndices<Cfg>;
  auto tractionPlusMatrix =
      init::tractionPlusMatrix<Cfg>::view::create(impedanceMatrices.tractionPlus.at(point));
  auto tractionMinusMatrix =
      init::tractionMinusMatrix<Cfg>::view::create(impedanceMatrices.tractionMinus.at(point));
  const double cZpP = plus.density * plus.pWaveVelocity;
  const double cZsP = plus.density * plus.sWaveVelocity;
  const double cZpM = minus.density * minus.pWaveVelocity;
  const double cZsM = minus.density * minus.sWaveVelocity;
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

/**
 * The material on the sides of the fault faces of the mesh at the points of the fault rule of the
 * configuration `Cfg`, whose faces see it there: of the cells inside which it varies. Asked for at
 * these points rather than taken from the samples inside the cells, for each of the two sides
 * inside its own cell (see FaultSidesGenerator); per material file of the simulations, and in the
 * class of the configuration of the cell.
 */
template <typename Cfg>
class FaultSamples {
  public:
  /// Whether the faces take the material of the cells of the configuration `SideCfg` at their
  /// points.
  template <typename SideCfg>
  static constexpr bool Contains = seissol::dr::PointwiseImpedances<Cfg> && NodalMaterial<SideCfg>;

  /// The samples of the sides `sides`, given by the configurations of their cells, from the files
  /// of `materialSource`, which `loader` reads.
  FaultSamples(const seissol::geometry::MeshReader& meshReader,
               const std::vector<std::vector<FaultSide>>& sides,
               const MaterialSource& materialSource,
               const data::ModelLoader& loader)
      : positions_(2 * meshReader.getFault().size()) {
    if constexpr (seissol::dr::PointwiseImpedances<Cfg>) {
      const parameters::SimulationFiles materialFiles(materialSource.files);
      // the copy c of the cells holds the simulations from c times the fused ones on
      for (std::size_t first = 0; first < materialFiles.fileOfSimulation.size();
           first += Cfg::NumSimulations) {
        fileOfCopy_.push_back(materialFiles.fileOfSimulation[first]);
      }

      std::vector<seissol::geometry::FaceTransform::FaceVectorT> points;
      points.reserve(PointsPerSide);
      for (std::size_t point = 0; point < PointsPerSide; ++point) {
        points.push_back(seissol::dr::quadraturePoint<Cfg>(point));
      }

      forEachConfig([&](auto sideCfg) {
        using SideCfg = decltype(sideCfg);
        if constexpr (Contains<SideCfg>) {
          const auto& ofConfig = sides.at(configIdOf<SideCfg>());
          // a rank without such sides asks for no point, but it opens the models as the others do:
          // ASAGI opens a file on all ranks together where it shares the data among them
          if (!Mpi::mpi.allreduce(!ofConfig.empty(), MPI_LOR)) {
            return;
          }
          for (std::size_t i = 0; i < ofConfig.size(); ++i) {
            positions_.at(2 * ofConfig[i].meshFace + ofConfig[i].side) = i;
          }

          using MaterialT = seissol::model::MaterialOf<SideCfg>;
          const FaultSidesGenerator generator(meshReader, ofConfig, points);
          PerFile<SideCfg> perFile;
          for (const auto& file : materialFiles.files) {
            auto& samples = perFile.emplace_back();
            MaterialParameterDB<MaterialT> parameterDB;
            parameterDB.setMaterialVector(&samples);
            parameterDB.evaluate(*loader(file, {"x", "y", "z"}), generator);
#pragma omp parallel for schedule(static)
            for (std::size_t i = 0; i < samples.size(); ++i) {
              samples[i].initialize(materialSource.wavePropagation);
            }
          }
          ofConfig_[configIdOf<SideCfg>()] = std::move(perFile);
        }
      });
    }
  }

  /// The material at the points of the side `side` (0 plus, 1 minus) of the fault face `meshFace`,
  /// a cell of the configuration `SideCfg`, for the copy `copy` of the cells.
  template <typename SideCfg>
  [[nodiscard]] const seissol::model::MaterialOf<SideCfg>*
      at(std::size_t copy, std::size_t meshFace, std::size_t side) const {
    // (asked for by address, which throws nothing: the loops over the faces run in threads)
    const auto* perFile = std::any_cast<PerFile<SideCfg>>(&ofConfig_.at(configIdOf<SideCfg>()));
    assert(perFile != nullptr);
    return &perFile->at(fileOfCopy_.at(copy))
                .at(positions_.at(2 * meshFace + side) * PointsPerSide);
  }

  private:
  template <typename SideCfg>
  using PerFile = std::vector<std::vector<seissol::model::MaterialOf<SideCfg>>>;

  static constexpr std::size_t PointsPerSide = seissol::dr::misc::NumBoundaryGaussPoints<Cfg>;

  //! the PerFile of the configurations of the cells
  std::map<ConfigId, std::any> ofConfig_;
  //! where the sides are among those of the configuration of their cells
  std::vector<std::size_t> positions_;
  //! the material file of each copy of the cells
  std::vector<std::size_t> fileOfCopy_;
};

/// The sides of the fault faces whose material the configuration `config` takes at its points: both
/// sides of its own faces, and those of its cells on this rank at the faces of another
/// configuration (see FaultSides); by the configurations of the cells, each side once whatever the
/// copies of the cells.
std::vector<std::vector<FaultSide>> sidesReadBy(ConfigId config,
                                                DynamicRupture::Storage& drStorage,
                                                FaultSides::Storage& faultSides) {
  std::vector<std::vector<FaultSide>> sides(builtConfigCount());
  for (auto& layer : drStorage.leaves(Ghost)) {
    if (layer.getIdentifier().config != config) {
      continue;
    }
    const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
    for (std::size_t face = 0; face < layer.size(); ++face) {
      const auto& information = faceInformation[face];
      for (std::size_t side = 0; side < information.sideConfigs.size(); ++side) {
        if (information.copy == 0) {
          sides.at(information.sideConfigs[side])
              .push_back(FaultSide{.meshFace = information.meshFace,
                                   .side = static_cast<std::uint8_t>(side)});
        }
      }
    }
  }
  for (auto& layer : faultSides.leaves(Ghost)) {
    if (layer.getIdentifier().config != config) {
      continue;
    }
    const auto* sideInformation = layer.var<FaultSides::SideInformation>();
    for (std::size_t side = 0; side < layer.size(); ++side) {
      if (sideInformation[side].copy == 0 && sideInformation[side].onThisRank) {
        sides.at(config).push_back(FaultSide{.meshFace = sideInformation[side].meshFace,
                                             .side = sideInformation[side].side});
      }
    }
  }
  return sides;
}

/// What the cell on one side of a fault face holds for the face, in the reals and the layout of its
/// own configuration: its degrees of freedom, and the traces of its time derivatives there.
struct CellAtFault {
  void* dofs{nullptr};
  void* timeDerivatives{nullptr};
  void* timeDerivativesOnDevice{nullptr};
};

/// The degrees of freedom of the cell at `position`.
void* dofsOf(LTS::Storage& ltsStorage, const StoragePosition& position) {
  const auto layer = ltsStorage.getColorMap().argument(position.color);
  return dispatchConfig(layer.config, [&](auto cfg) -> void* {
    if (layer.halo == HaloType::Ghost) {
      return ltsStorage.lookup<LTS::DofsHalo>(cfg, position);
    }
    return ltsStorage.lookup<LTS::Dofs>(cfg, position);
  });
}

/// The cells of the plus and of the minus side of the fault face `face`, in the copy `copy` of the
/// cells. One of them may be on another rank.
std::array<CellAtFault, 2> cellsAtFault(LTS::Storage& ltsStorage,
                                        const LTS::Backmap& backmap,
                                        const Fault& face,
                                        std::size_t copy) {
  const bool fromPlus = face.element.hasValue();
  assert(fromPlus || face.neighborElement.hasValue());
  const auto element = fromPlus ? face.element.value() : face.neighborElement.value();
  const auto side = fromPlus ? face.side : face.neighborSide;

  // the traces of the time derivatives the cell writes on the fault face, and those the cell
  // across it writes there: from whichever duplicate of the cell has them
  CellAtFault own;
  CellAtFault across;
  for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
    const auto position = backmap.getDup(element, copy, duplicate);
    if (!position.has_value()) {
      continue;
    }
    const auto& ltsSetup = ltsStorage.lookup<LTS::CellInformation>(*position).ltsSetup;
    if (own.timeDerivatives == nullptr && ltsSetup.faceBuffer(side) == BufferType::Derivatives) {
      dispatchConfig(ltsStorage.getColorMap().argument(position->color).config, [&](auto cfg) {
        own.timeDerivatives = ltsStorage.lookup<LTS::FaceBuffers>(cfg, *position)[side];
        own.timeDerivativesOnDevice =
            ltsStorage.lookup<LTS::FaceBuffersDevice>(cfg, *position)[side];
      });
      own.dofs = dofsOf(ltsStorage, *position);
    }
    if (across.timeDerivatives == nullptr &&
        ltsSetup.neighborBuffer(side) == BufferType::Derivatives) {
      across.timeDerivatives = ltsStorage.lookup<LTS::FaceNeighbors>(*position)[side];
      across.timeDerivativesOnDevice = ltsStorage.lookup<LTS::FaceNeighborsDevice>(*position)[side];
      const auto& secondaryInformation = ltsStorage.lookup<LTS::SecondaryInformation>(*position);
      across.dofs = dofsOf(ltsStorage, secondaryInformation.faceNeighbors[side]);
    }
  }
  assert(own.timeDerivatives != nullptr && across.timeDerivatives != nullptr);
  return fromPlus ? std::array{own, across} : std::array{across, own};
}

/// Where the cells of the plus and of the minus side of the fault face `face` are, in the copy
/// `copy` of the cells. One of them may be a ghost cell.
std::array<StoragePosition, 2> positionsAtFault(LTS::Storage& ltsStorage,
                                                const LTS::Backmap& backmap,
                                                const Fault& face,
                                                std::size_t copy) {
  const auto across = [&](const StoragePosition& cell, std::int8_t side) {
    return ltsStorage.lookup<LTS::SecondaryInformation>(cell).faceNeighbors[side];
  };
  if (face.element.hasValue()) {
    const auto plus = backmap.get(face.element.value(), copy);
    return {plus, across(plus, face.side)};
  }
  const auto minus = backmap.get(face.neighborElement.value(), copy);
  return {across(minus, face.neighborSide), minus};
}

/// The materials of the cells of the plus and of the minus side of the fault face `face`, in the
/// copy `copy` of the cells: each in the class of its own configuration (see materialAs()).
std::array<const seissol::model::Material*, 2> materialsAtFault(LTS::Storage& ltsStorage,
                                                                const LTS::Backmap& backmap,
                                                                const Fault& face,
                                                                std::size_t copy) {
  if (face.element.hasValue()) {
    const auto& material =
        ltsStorage.lookup<LTS::Material>(backmap.get(face.element.value(), copy));
    return {material.local, material.neighbor[face.side]};
  }
  const auto& material =
      ltsStorage.lookup<LTS::Material>(backmap.get(face.neighborElement.value(), copy));
  return {material.neighbor[face.neighborSide], material.local};
}

/// The material `material` of a cell of the configuration `Cfg` in the class of that configuration.
template <typename Cfg>
const seissol::model::MaterialOf<Cfg>& materialAs(const seissol::model::Material* material) {
  const auto* ofConfig = dynamic_cast<const seissol::model::MaterialOf<Cfg>*>(material);
  if (ofConfig == nullptr) {
    logError() << "The material of a cell at a fault is not of the kind of its configuration"
               << configName(configValue(configIdOf<Cfg>())) << ".";
  }
  return *ofConfig;
}

/// Whether the cells of the plus and of the minus side of the fault face `face` are
/// weight-adjusted, in the copy `copy` of the cells; false for a cell on another rank, which sets
/// itself up there.
std::array<bool, 2> weightAdjustedAtFault(LTS::Storage& ltsStorage,
                                          const LTS::Backmap& backmap,
                                          const Fault& face,
                                          std::size_t copy) {
  const auto weightAdjusted = [&](const OptionalSize& element) {
    return element.hasValue() &&
           ltsStorage.lookup<LTS::CellInformation>(backmap.get(element.value(), copy))
               .weightAdjusted;
  };
  return {weightAdjusted(face.element), weightAdjusted(face.neighborElement)};
}

/// Lets the cell `element`, in the copy `copy` of the cells, apply what a fault imposes on a side
/// of it, `mapping`, in every place where this rank has the cell; nothing for a cell on another
/// rank.
template <typename Cfg>
void mapFaultSide(LTS::Storage& ltsStorage,
                  const LTS::Backmap& backmap,
                  const OptionalSize& element,
                  std::size_t copy,
                  const CellDRMapping<Cfg>& mapping,
                  const CellDRMapping<Cfg>& mappingOnDevice) {
  if (!element.hasValue()) {
    return;
  }
  for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
    const auto position = backmap.getDup(element.value(), copy, duplicate);
    if (position.has_value()) {
#pragma omp critical
      {
        ltsStorage.lookup<LTS::DRMapping>(Cfg(), *position)[mapping.side] = mapping;
        ltsStorage.lookup<LTS::DRMappingDevice>(Cfg(), *position)[mapping.side] = mappingOnDevice;
      }
    }
  }
}

/**
 * The material of a cell of the configuration `SideCfg` at every point of a fault face of the
 * configuration `Cfg` that carries an impedance of its own (dr::ImpedancePoints): on the side
 * `side` of the face `meshFace`, from `samples` where the face takes it at its points, and
 * otherwise that of the cell, `ofCell`, everywhere.
 */
template <typename Cfg, typename SideCfg>
std::array<seissol::model::MaterialOf<SideCfg>, seissol::dr::ImpedancePoints<Cfg>>
    materialAtPoints(const seissol::model::MaterialOf<SideCfg>& ofCell,
                     const FaultSamples<Cfg>& samples,
                     std::size_t copy,
                     std::size_t meshFace,
                     std::size_t side) {
  std::array<seissol::model::MaterialOf<SideCfg>, seissol::dr::ImpedancePoints<Cfg>> atPoints;
  // The points are padded to the vector width. Nothing reads the padding, but the impedances of
  // every point are formed, so the padding takes the material of the cell.
  atPoints.fill(ofCell);
  if constexpr (FaultSamples<Cfg>::template Contains<SideCfg>) {
    // the points carry one Riemann problem per fused simulation, all of them with the same material
    const auto* ofSide = samples.template at<SideCfg>(copy, meshFace, side);
    for (std::size_t point = 0; point < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        atPoints[sim + Cfg::NumSimulations * point] = ofSide[point];
      }
    }
  }
  return atPoints;
}

/// Whether the Riemann problem of a fault face of the configuration `Cfg` takes in the medium of a
/// side in the configuration `SideCfg`: a side with pores makes the face one of its configuration
/// (see dr::faultConfig()), and never lies at a face without the pore pressure.
template <typename Cfg, typename SideCfg>
constexpr bool takesMediumOf() {
  if constexpr (std::is_same_v<Cfg, SideCfg> || dr::FaultConvertible<Cfg, SideCfg>) {
    return dr::TractionCount<SideCfg> <= dr::TractionCount<Cfg>;
  } else {
    return false;
  }
}

/// The medium on the side `side` of the fault face `meshFace` of the configuration `Cfg` at every
/// point of it that carries an impedance of its own: that of the cell with the material `ofCell`,
/// which computes in the configuration `config`.
template <typename Cfg>
std::vector<FaultMedium<Cfg>> mediumOfSide(ConfigId config,
                                           const seissol::model::Material* ofCell,
                                           const FaultSamples<Cfg>& samples,
                                           std::size_t copy,
                                           std::size_t meshFace,
                                           std::size_t side,
                                           const FaultBondMatrices<Cfg>& bond) {
  std::vector<FaultMedium<Cfg>> medium;
  medium.reserve(seissol::dr::ImpedancePoints<Cfg>);
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (takesMediumOf<Cfg, SideCfg>()) {
      const auto atPoints = materialAtPoints<Cfg, SideCfg>(
          materialAs<SideCfg>(ofCell), samples, copy, meshFace, side);
      for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        // the padding takes the coordinates of the first point
        medium.push_back(faultMedium<Cfg>(atPoints[point],
                                          bond.at(dr::quadraturePointOf<Cfg>(point).value_or(0))));
      }
    } else {
      // checkConfigBoundaries refuses a run with such a face
      logError() << "No fault can lie between cells of the configurations"
                 << configName(configValue(configIdOf<Cfg>())) << "and"
                 << configName(configValue(config)) << ".";
    }
  });
  return medium;
}

/// What the solver of the cell at `position`, of the configuration `Cfg` and with the material
/// `ofCell`, keeps of its material, into `localData`: where the cell transports more than its
/// state, with it the outputs of the fault form what it transports. The cell may be a ghost cell.
template <typename Cfg>
void setSideLocalData(LTS::Storage& ltsStorage,
                      const StoragePosition& position,
                      const seissol::model::MaterialOf<Cfg>& ofCell,
                      DynamicRupture::SideLocalData<Cfg>& localData) {
  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    seissol::model::initializeSpecificLocalData<Cfg>(ofCell, 0.0, &localData);
    if constexpr (NodalParameters<Cfg>) {
      // and where the material varies inside a cell, the material at the points its step evaluates
      // the response at, as its cell has it
      using Setup =
          seissol::model::SolverSetup<kernels::SolverOf<Cfg>, seissol::model::MaterialOf<Cfg>>;
      Setup::initializeNodalParameters(ltsStorage.lookup<LTS::NodalMaterialData>(Cfg(), position),
                                       &localData);
    }
  }
}

/// What the impedances of a fault face of the configuration `Cfg` need besides the state at its
/// points, where they belong to them (dr::NodalImpedance), into `parameters`: from the material
/// `plus` and `minus` of the two sides there. The strain a side carries before the first timestep
/// is given in the coordinates of the mesh, and the friction law solves in those of the fault, in
/// which the initial stress of the fault is given as well, so it is turned once, here.
template <typename Cfg, typename MaterialT>
void setNodalImpedance(seissol::dr::NodalImpedanceParameters<Cfg>& parameters,
                       const FaultFace<Cfg>& face,
                       const std::array<MaterialT, seissol::dr::ImpedancePoints<Cfg>>& plus,
                       const std::array<MaterialT, seissol::dr::ImpedancePoints<Cfg>>& minus) {
  static_assert(seissol::dr::NodalImpedanceParameters<Cfg>::Count ==
                    seissol::dr::ImpedancePoints<Cfg>,
                "the parameters of the impedance are read where the impedances are");
  for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
    const auto& frame = face.frameAt(point);
    seissol::model::damage::setNodalImpedanceParameters(plus[point],
                                                        minus[point],
                                                        frame.normal,
                                                        frame.tangent1,
                                                        frame.tangent2,
                                                        parameters.values[point]);
  }
}

/// The damaged solid on the side `side` of the fault face `meshFace` of the configuration `Cfg`,
/// between two of them, at every point of it that carries an impedance of its own; as
/// mediumOfSide().
template <typename Cfg>
std::array<seissol::model::MaterialOf<Cfg>, seissol::dr::ImpedancePoints<Cfg>>
    damagedSolidOfSide(ConfigId config,
                       const seissol::model::Material* ofCell,
                       const FaultSamples<Cfg>& samples,
                       std::size_t copy,
                       std::size_t meshFace,
                       std::size_t side) {
  std::array<seissol::model::MaterialOf<Cfg>, seissol::dr::ImpedancePoints<Cfg>> atPoints;
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    // (a face next to another medium computes in the configuration of that one, see faultConfig)
    if constexpr (std::is_same_v<seissol::model::MaterialOf<Cfg>,
                                 seissol::model::MaterialOf<SideCfg>>) {
      atPoints = materialAtPoints<Cfg, SideCfg>(
          materialAs<SideCfg>(ofCell), samples, copy, meshFace, side);
    }
  });
  return atPoints;
}

/// The background stress of the side `side` of the fault face `face` of the configuration `Cfg`,
/// the face `meshFace` of the mesh, into `background`, where the face takes it off what it reads of
/// that side (kernels::TakesBackgroundOff); as mediumOfSide().
template <typename Cfg>
void setSideBackground(seissol::dr::SideBackground<Cfg>& background,
                       const FaultFace<Cfg>& face,
                       ConfigId config,
                       const seissol::model::Material* ofCell,
                       const FaultSamples<Cfg>& samples,
                       std::size_t copy,
                       std::size_t meshFace,
                       std::size_t side) {
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (kernels::TakesBackgroundOff<Cfg, SideCfg>) {
      const auto atPoints = materialAtPoints<Cfg, SideCfg>(
          materialAs<SideCfg>(ofCell), samples, copy, meshFace, side);
      for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
        const auto& frame = face.frameAt(point);
        background.values[point] = seissol::model::damage::inFaceFrame(
            atPoints[point].backgroundStress(), frame.normal, frame.tangent1, frame.tangent2);
      }
    }
  });
}

/**
 * The lift of the side `side` of the fault face `face` in the configuration `Cfg` of its cell, from
 * the material `atPoints` at the points of the face and that of the cell, `ofCell`.
 *
 * The flux through the face is the Jacobian along its normal. The imposed state is given in the
 * coordinates of the face, which T rotates back, so it is the x Jacobian of the material in those
 * coordinates, as for every other face (cf. CellLocalMatrices.cpp); that of the material as given
 * only coincides with it for a material that is the same in every direction. Either form of the
 * lift takes the material rotated so, with FaultFace::bond.
 */
template <typename Cfg>
void setFaultLift(
    Real<Cfg>* target,
    const FaultFace<Cfg>& face,
    std::size_t side,
    const std::array<seissol::model::MaterialOf<Cfg>, seissol::dr::ImpedancePoints<Cfg>>& atPoints,
    const seissol::model::MaterialOf<Cfg>& ofCell,
    bool weightAdjusted) {
  if constexpr (NodalFaultFlux<Cfg>) {
    // the lift of every point from the material there, as the impedances are, with the rotation
    // and the scale of the point where the face may be curved
    setPointwiseFaultFlux<Cfg>(target,
                               face.rotationOutOfFault.data(),
                               face.scales[side],
                               atPoints,
                               ofCell,
                               face.bond,
                               weightAdjusted);
  } else if constexpr (PointwiseFaultFlux<Cfg>) {
    // a damaged cell that may be curved: the two scales of each point, with its rotation
    setScaledPointwiseFaultFlux<Cfg>(
        target, face.rotationOutOfFault.data(), face.scales[side], ofCell.getDensity());
  } else {
    static_assert(!MayBeCurved<Cfg>, "one matrix per side lifts from a plane face");
    setMatrixFaultFlux<Cfg>(target,
                            face.rotationOutOfFault.data(),
                            face.scales[side][0],
                            ofCell,
                            face.bond.at(0),
                            weightAdjusted);
  }
}

/// The solid whose waves the side of a fault face with the material `material` absorbs: a damaged
/// one as that of its undamaged moduli, as its impedance is.
template <typename MaterialT>
auto absorbingSolid(const MaterialT& material) {
  if constexpr (std::is_same_v<MaterialT, seissol::model::DamageMaterial>) {
    return material.undamagedSolid();
  } else {
    return material;
  }
}

/// The admittance and the impedance of a side of a fault face (see dr::FaultAbsorption) in the
/// material `atPoints` at its points, where `bond` rotates a material into the coordinates of the
/// fault. Not for a solid with a fluid: such a side has no higher order than its face (see
/// dr::faultConfig()), and nothing reads them.
template <typename Cfg>
void setFaultAbsorption(
    seissol::dr::FaultAbsorption<Cfg>& absorption,
    const std::array<seissol::model::MaterialOf<Cfg>, seissol::dr::ImpedancePoints<Cfg>>& atPoints,
    const FaultBondMatrices<Cfg>& bond) {
  using Impedance = seissol::model::ImpedanceCompute<decltype(absorbingSolid(atPoints[0]))>;
  constexpr auto Dim = seissol::dr::FaultAbsorption<Cfg>::Dim;
  if constexpr (Impedance::Dim == Dim) {
    typename Impedance::Matrix admittance = Impedance::Matrix::Zero();
    for (std::size_t point = 0; point < atPoints.size(); ++point) {
      admittance +=
          seissol::model::computeAdmittance(seissol::model::getRotatedMaterialCoefficients(
              bond.at(dr::quadraturePointOf<Cfg>(point).value_or(0)),
              absorbingSolid(atPoints[point])));
    }
    admittance /= static_cast<double>(atPoints.size());
    const typename Impedance::Matrix impedance = admittance.inverse();
    for (std::size_t col = 0; col < Dim; ++col) {
      for (std::size_t row = 0; row < Dim; ++row) {
        absorption.admittance[col * Dim + row] = static_cast<Real<Cfg>>(admittance(row, col));
        absorption.impedance[col * Dim + row] = static_cast<Real<Cfg>>(impedance(row, col));
      }
    }
  }
}

/// What the face or the side `index` of a layer has in `data` on the device; null in a build for
/// the host alone, which holds no copy there.
template <typename DataT>
auto onDevice(DataT* data, std::size_t index) -> decltype(&data[index][0]) {
  return data == nullptr ? nullptr : &data[index][0];
}

/// The matrices of the fault faces of a layer of the configuration `Cfg`; where the material varies
/// inside a cell, from the material at the points of the faces, `samples`.
template <typename Cfg>
void initializeFacesOfLayer(DynamicRupture::Layer& layer,
                            const seissol::geometry::MeshReader& meshReader,
                            LTS::Storage& ltsStorage,
                            const LTS::Backmap& backmap,
                            const FaultSamples<Cfg>& samples) {
  const auto& fault = meshReader.getFault();

  auto* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>();
  auto* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>();
  auto* timeDerivativePlus = layer.var<DynamicRupture::TimeDerivativePlus>();
  auto* timeDerivativeMinus = layer.var<DynamicRupture::TimeDerivativeMinus>();
  auto* timeDerivativePlusDevice = layer.var<DynamicRupture::TimeDerivativePlusDevice>();
  auto* timeDerivativeMinusDevice = layer.var<DynamicRupture::TimeDerivativeMinusDevice>();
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
  auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>(Cfg());
  auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>(Cfg());
  auto* impAndEta = layer.var<DynamicRupture::ImpAndEta>(Cfg());
  auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  auto* sideLocalDataPlus = layer.var<DynamicRupture::SideLocalDataPlus>(Cfg());
  auto* sideLocalDataMinus = layer.var<DynamicRupture::SideLocalDataMinus>(Cfg());
  // only the configurations of damaged solids, or next to those of one, write these
  // NOLINTBEGIN(misc-const-correctness)
  [[maybe_unused]] auto* nodalImpedanceParams =
      layer.var<DynamicRupture::NodalImpedanceParams>(Cfg());
  [[maybe_unused]] auto* sideBackground = layer.var<DynamicRupture::SideBackground>(Cfg());
  // NOLINTEND(misc-const-correctness)

  // The body of the loop holds no lambda: with one in it, NVHPC 24.9 runs the loop wrongly with
  // several threads.
#pragma omp parallel for schedule(static)
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    // the mesh face, the copy of the cells and their layers and configurations are set already,
    // with the layout
    auto& information = faceInformation[ltsFace];
    const auto meshFace = information.meshFace;
    const auto copy = information.copy;
    const auto& face = fault[meshFace];
    const bool plusInConfig = information.sideConfigs[0] == configIdOf<Cfg>();
    const bool minusInConfig = information.sideConfigs[1] == configIdOf<Cfg>();

    /// Face information
    information.plusSide = face.side;
    information.minusSide = face.neighborSide;
    // Face relation 1 addresses the minus side at a zero face orientation index, which the
    // canonical vertex numbering guarantees on every interior face. Both sides of an MPI
    // split fault face therefore agree on it without exchanging anything.
    information.faceRelation = 1;
    information.plusSideOnThisRank = face.element.hasValue();

    /// What the cells hold for the face
    const auto cells = cellsAtFault(ltsStorage, backmap, face, copy);
    timeDofsPlus[ltsFace] = cells[0].dofs;
    timeDofsMinus[ltsFace] = cells[1].dofs;
    timeDerivativePlus[ltsFace] = cells[0].timeDerivatives;
    timeDerivativeMinus[ltsFace] = cells[1].timeDerivatives;
    timeDerivativePlusDevice[ltsFace] = cells[0].timeDerivativesOnDevice;
    timeDerivativeMinusDevice[ltsFace] = cells[1].timeDerivativesOnDevice;

    /// What the cells apply of the face; a cell in another configuration has its own (see
    /// initializeSidesOfLayer)
    if (plusInConfig) {
      mapFaultSide<Cfg>(ltsStorage,
                        backmap,
                        face.element,
                        copy,
                        CellDRMapping<Cfg>{.side = face.side,
                                           .faceRelation = 0,
                                           .godunov = imposedStatePlus[ltsFace],
                                           .fluxSolver = fluxSolverPlus[ltsFace]},
                        CellDRMapping<Cfg>{.side = face.side,
                                           .faceRelation = 0,
                                           .godunov = onDevice(imposedStatePlusDevice, ltsFace),
                                           .fluxSolver = onDevice(fluxSolverPlusDevice, ltsFace)});
    }
    if (minusInConfig) {
      const auto faceRelation = static_cast<std::int8_t>(information.faceRelation);
      mapFaultSide<Cfg>(ltsStorage,
                        backmap,
                        face.neighborElement,
                        copy,
                        CellDRMapping<Cfg>{.side = face.neighborSide,
                                           .faceRelation = faceRelation,
                                           .godunov = imposedStateMinus[ltsFace],
                                           .fluxSolver = fluxSolverMinus[ltsFace]},
                        CellDRMapping<Cfg>{.side = face.neighborSide,
                                           .faceRelation = faceRelation,
                                           .godunov = onDevice(imposedStateMinusDevice, ltsFace),
                                           .fluxSolver = onDevice(fluxSolverMinusDevice, ltsFace)});
    }

    /// Transformation matrices. A side whose cell is weight-adjusted lifts without material, as its
    /// other faces do.
    const auto weightAdjusted = weightAdjustedAtFault(ltsStorage, backmap, face, copy);
    const auto faultFace = faultFaceOf<Cfg>(meshReader, meshFace, weightAdjusted);
    setGodunovData<Cfg>(godunovData[ltsFace], faultFace);

    /// Materials: keep the wave speeds, and calculate the impedances Z and eta from them; where the
    /// material does not vary inside a cell, for the face as a whole
    const auto materials = materialsAtFault(ltsStorage, backmap, face, copy);
    const auto plusMedium = mediumOfSide<Cfg>(
        information.sideConfigs[0], materials[0], samples, copy, meshFace, 0, faultFace.bond);
    const auto minusMedium = mediumOfSide<Cfg>(
        information.sideConfigs[1], materials[1], samples, copy, meshFace, 1, faultFace.bond);
    for (std::size_t point = 0; point < seissol::dr::ImpedancePoints<Cfg>; ++point) {
      dr::setWaveSpeeds<Cfg>(waveSpeedsPlus[ltsFace], point, plusMedium[point].speeds);
      dr::setWaveSpeeds<Cfg>(waveSpeedsMinus[ltsFace], point, minusMedium[point].speeds);
      dr::setIsotropicImpedance<Cfg>(
          impAndEta[ltsFace], point, waveSpeedsPlus[ltsFace], waveSpeedsMinus[ltsFace]);
      if constexpr (seissol::dr::FullFaultImpedance<Cfg>) {
        setFullImpedance<Cfg>(
            meshFace, point, plusMedium[point], minusMedium[point], impedanceMatrices[ltsFace]);
      } else {
        // the "fast" case, for isotropic elastic/viscoelastic: the scalar impedances above are the
        // whole Riemann problem, so of the impedance matrices it needs only the traction averaging
        // weights; the admittances, eta and the lateral stress map stay unset.
        setIsotropicTractionAveraging<Cfg>(
            impedanceMatrices[ltsFace], point, plusMedium[point].speeds, minusMedium[point].speeds);
      }
    }
    if constexpr (seissol::dr::NodalImpedance<Cfg>) {
      setNodalImpedance<Cfg>(
          nodalImpedanceParams[ltsFace],
          faultFace,
          damagedSolidOfSide<Cfg>(
              information.sideConfigs[0], materials[0], samples, copy, meshFace, 0),
          damagedSolidOfSide<Cfg>(
              information.sideConfigs[1], materials[1], samples, copy, meshFace, 1));
    }
    if constexpr (seissol::dr::MayMeetDamagedSide<Cfg>) {
      sideBackground[ltsFace] = {};
      for (std::size_t side = 0; side < materials.size(); ++side) {
        setSideBackground<Cfg>(sideBackground[ltsFace],
                               faultFace,
                               information.sideConfigs[side],
                               materials[side],
                               samples,
                               copy,
                               meshFace,
                               side);
      }
    }

    /// The lift of the cells, and what the outputs need of their material
    const auto positions = positionsAtFault(ltsStorage, backmap, face, copy);
    if (plusInConfig) {
      const auto& ofCell = materialAs<Cfg>(materials[0]);
      setSideLocalData<Cfg>(ltsStorage, positions[0], ofCell, sideLocalDataPlus[ltsFace]);
      setFaultLift<Cfg>(fluxSolverPlus[ltsFace],
                        faultFace,
                        0,
                        materialAtPoints<Cfg, Cfg>(ofCell, samples, copy, meshFace, 0),
                        ofCell,
                        weightAdjusted[0]);
    }
    if (minusInConfig) {
      const auto& ofCell = materialAs<Cfg>(materials[1]);
      setSideLocalData<Cfg>(ltsStorage, positions[1], ofCell, sideLocalDataMinus[ltsFace]);
      setFaultLift<Cfg>(fluxSolverMinus[ltsFace],
                        faultFace,
                        1,
                        materialAtPoints<Cfg, Cfg>(ofCell, samples, copy, meshFace, 1),
                        ofCell,
                        weightAdjusted[1]);
    }
  }
}

/// What the cells of a layer of the configuration `Cfg` apply of the fault faces that compute in
/// another configuration (see FaultSides): as at the faces of their own configuration, from the
/// coordinates of the fault and the material at the points of their own configuration; and what the
/// faces need of the material of these cells.
template <typename Cfg>
void initializeSidesOfLayer(FaultSides::Layer& layer,
                            const seissol::geometry::MeshReader& meshReader,
                            LTS::Storage& ltsStorage,
                            const LTS::Backmap& backmap,
                            const FaultSamples<Cfg>& samples) {
  if constexpr (seissol::model::MaterialOf<Cfg>::SupportsDR) {
    const auto& fault = meshReader.getFault();
    const auto* sideInformation = layer.var<FaultSides::SideInformation>();
    auto* imposedState = layer.var<FaultSides::ImposedState>(Cfg(), AllocationPlace::Host);
    auto* fluxSolver = layer.var<FaultSides::FluxSolver>(Cfg(), AllocationPlace::Host);
    auto* imposedStateDevice = layer.var<FaultSides::ImposedState>(Cfg(), AllocationPlace::Device);
    auto* fluxSolverDevice = layer.var<FaultSides::FluxSolver>(Cfg(), AllocationPlace::Device);
    auto* godunovData = layer.var<FaultSides::GodunovData>(Cfg());
    auto* absorption = layer.var<FaultSides::Absorption>(Cfg());
    auto* localData = layer.var<FaultSides::LocalData>(Cfg());
    // NOLINTNEXTLINE(misc-const-correctness)
    [[maybe_unused]] auto* restTrace = layer.var<FaultSides::RestTrace>(Cfg());
    const auto* cellPosition = layer.var<Faces::CellPosition>();

    // (no lambda in the body of the loop, see initializeFacesOfLayer)
#pragma omp parallel for schedule(static)
    for (std::size_t ltsSide = 0; ltsSide < layer.size(); ++ltsSide) {
      const auto& information = sideInformation[ltsSide];
      const auto meshFace = information.meshFace;
      const auto copy = information.copy;
      const auto side = information.side;
      const auto& face = fault[meshFace];
      const auto sideOfCell = side == 0 ? face.side : face.neighborSide;

      const auto materials = materialsAtFault(ltsStorage, backmap, face, copy);
      const auto& ofCell = materialAs<Cfg>(materials[side]);
      setSideLocalData<Cfg>(ltsStorage, cellPosition[ltsSide], ofCell, localData[ltsSide]);
      if constexpr (kernels::TransportsMoreThanState<Cfg>) {
        backgroundTraceOf<Cfg>(ltsStorage, cellPosition[ltsSide], sideOfCell, restTrace[ltsSide]);
      }
      if (!information.onThisRank) {
        continue;
      }

      const auto faceRelation = static_cast<std::int8_t>(side);
      mapFaultSide<Cfg>(ltsStorage,
                        backmap,
                        side == 0 ? face.element : face.neighborElement,
                        copy,
                        CellDRMapping<Cfg>{.side = sideOfCell,
                                           .faceRelation = faceRelation,
                                           .godunov = imposedState[ltsSide],
                                           .fluxSolver = fluxSolver[ltsSide]},
                        CellDRMapping<Cfg>{.side = sideOfCell,
                                           .faceRelation = faceRelation,
                                           .godunov = onDevice(imposedStateDevice, ltsSide),
                                           .fluxSolver = onDevice(fluxSolverDevice, ltsSide)});

      const auto weightAdjusted = weightAdjustedAtFault(ltsStorage, backmap, face, copy);
      const auto faultFace = faultFaceOf<Cfg>(meshReader, meshFace, weightAdjusted);
      setGodunovData<Cfg>(godunovData[ltsSide], faultFace);

      const auto atPoints = materialAtPoints<Cfg, Cfg>(ofCell, samples, copy, meshFace, side);
      setFaultLift<Cfg>(
          fluxSolver[ltsSide], faultFace, side, atPoints, ofCell, weightAdjusted[side]);
      setFaultAbsorption<Cfg>(absorption[ltsSide], atPoints, faultFace.bond);
    }
  }
}

} // namespace

void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage,
                                      FaultSides::Storage& faultSides,
                                      const MaterialSource& materialSource,
                                      const data::ModelLoader& loader) {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    const auto holdsFaces = [](const auto& storage) {
      std::size_t count = 0;
      for (const auto& layer : storage.leaves(Ghost)) {
        count += layer.getIdentifier().config == configIdOf<Cfg>() ? layer.size() : 0;
      }
      return count > 0;
    };
    // on all ranks if on any, since they open the models together (see FaultSamples)
    if (!Mpi::mpi.allreduce(holdsFaces(drStorage) || holdsFaces(faultSides), MPI_LOR)) {
      return;
    }

    if constexpr (!seissol::model::MaterialOf<Cfg>::SupportsDR) {
      logError() << "The Dynamic Rupture mechanism does not work with the given material yet. "
                    "(built with:"
                 << seissol::model::MaterialOf<Cfg>::Text << ")";
    } else {
      const FaultSamples<Cfg> samples(meshReader,
                                      sidesReadBy(configIdOf<Cfg>(), drStorage, faultSides),
                                      materialSource,
                                      loader);

      for (auto& layer : drStorage.leaves(Ghost)) {
        if (layer.getIdentifier().config == configIdOf<Cfg>()) {
          initializeFacesOfLayer<Cfg>(layer, meshReader, ltsStorage, backmap, samples);
        }
      }
      for (auto& layer : faultSides.leaves(Ghost)) {
        if (layer.getIdentifier().config == configIdOf<Cfg>()) {
          initializeSidesOfLayer<Cfg>(layer, meshReader, ltsStorage, backmap, samples);
        }
      }
    }
  });
}

} // namespace seissol::initializer
