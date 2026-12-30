// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "DynamicRuptureMatrices.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Physics/Impedances.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/Impedance.h" // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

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

/**
 * The "general" material case: impedance, eta and traction averaging matrices of a face whose
 * admittance is a full matrix, from the admittances of both sides.
 *
 * A template, so that the `if constexpr` below depends on MaterialT: every configuration
 * instantiates it with its own material, but the body is only compiled for the materials that take
 * this path.
 * Their code generator gives the traction averaging matrices the full pattern, and their Riemann
 * problem couples the traction components. Everything else, isotropic elastic and viscoelastic
 * included, uses the scalar impedances.
 *
 * In porous media, the face also gets the skins that the materials have at the boundary of their
 * regions of the mesh, if it is a part of it (`regionBoundary`); the fault files may add one (see
 * initializer::addSkins).
 */
template <typename Cfg, typename MaterialT>
void initializeFaultImpedance(const Fault& fault,
                              std::size_t meshFace,
                              const MaterialT& plusMaterial,
                              const MaterialT& minusMaterial,
                              bool regionBoundary,
                              seissol::dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                              DRGodunovData<Cfg>& godunovData,
                              seissol::dr::ImpedancesAndEta<Cfg>& impAndEta,
                              seissol::dr::FaultSkin<Cfg>& skin) {
  if constexpr (MaterialT::Type == seissol::model::MaterialType::Anisotropic ||
                MaterialT::Type == seissol::model::MaterialType::Poroelastic) {
    using ImpedanceCompute = seissol::model::ImpedanceCompute<MaterialT>;
    constexpr std::size_t N = ImpedanceCompute::Dim;
    // Zplus, Zminus and eta all share this dimension in the code generator
    static_assert(N == tensor::Zminus<Cfg>::Shape[0],
                  "The impedance tensors of the code generator do not match the material.");

    // the normal/tangent vectors are already normalized
    std::array<double, 36> bond{};
    seissol::model::getBondMatrix(fault.normal, fault.tangent1, fault.tangent2, bond);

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

    auto impedanceView = init::Zplus<Cfg>::view::create(impedanceMatrices.impedance);
    auto impedanceNeigView = init::Zminus<Cfg>::view::create(impedanceMatrices.impedanceNeig);
    auto etaView = init::eta<Cfg>::view::create(impedanceMatrices.eta);
    auto tractionPlusMatrix =
        init::tractionPlusMatrix<Cfg>::view::create(godunovData.tractionPlusMatrix);
    auto tractionMinusMatrix =
        init::tractionMinusMatrix<Cfg>::view::create(godunovData.tractionMinusMatrix);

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
        impedanceMatrices.lateralStress[col * 3 + row] =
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

      impAndEta.zs = 1.0 / invZs;
      impAndEta.zsNeig = 1.0 / invZsNeig;
      impAndEta.invZs = invZs;
      impAndEta.invZsNeig = invZsNeig;
      impAndEta.etaS = etaS;
      impAndEta.invEtaS = 1.0 / etaS;

      skin = seissol::initializer::model::faultSkin<Cfg>(
          faultImpedance,
          seissol::model::seriesConductance(
              seissol::model::sideConductance(plusMaterial, regionBoundary),
              seissol::model::sideConductance(minusMaterial, regionBoundary)));
    }
  }
}

/// Whether the face `side` of the cell at `position` is at the boundary of the region of the mesh
/// that the cell is in.
bool boundsRegion(LTS::Storage& ltsStorage, const StoragePosition& position, std::int8_t side) {
  const auto& cell = ltsStorage.lookup<LTS::SecondaryInformation>(position);
  return ltsStorage.lookup<LTS::SecondaryInformation>(cell.faceNeighbors[side]).group != cell.group;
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
template <typename Cfg>
void transposeInverseRotation(const typename init::Tinv<Cfg>::view::type& matTinv,
                              Real<Cfg>* dataTinvT) {
  auto tinvT = init::TinvT<Cfg>::view::create(dataTinvT);
  tinvT.forall([&matTinv](const auto* entry, auto& value) { value = matTinv(entry[1], entry[0]); });
}

/// The matrices of the faults faces of a layer of the configuration `Cfg`.
template <typename Cfg>
void initializeDynamicRuptureMatricesOfLayer(DynamicRupture::Layer& layer,
                                             const seissol::geometry::MeshReader& meshReader,
                                             LTS::Storage& ltsStorage,
                                             const LTS::Backmap& backmap) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  real matTData[tensor::T<Cfg>::size()]{};
  real matTinvData[tensor::Tinv<Cfg>::size()]{};
  real matAPlusData[tensor::star<Cfg>::size(0)]{};
  real matAMinusData[tensor::star<Cfg>::size(0)]{};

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
  auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
  auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
  auto* impAndEta = layer.var<DynamicRupture::ImpAndEta>(Cfg());
  auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  auto* skins = layer.var<DynamicRupture::Skin>(Cfg());

  // The body of the loop holds no lambda: with one in it, NVHPC 24.9 runs the loop wrongly with
  // several threads (see transposeInverseRotation).
#pragma omp parallel for private(matTData, matTinvData, matAPlusData, matAMinusData)               \
    schedule(static)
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
        if (timeDerivative1 == nullptr &&
            cellInformation.ltsSetup.hasBuffer(BufferType::Derivatives)) {
          timeDerivative1 = ltsStorage.lookup<LTS::Derivatives>(Cfg(), position);
          timeDerivative1Device = ltsStorage.lookup<LTS::DerivativesDevice>(Cfg(), position);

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

    // whether the regions of the mesh on both sides differ
    bool regionBoundary = false;
    if (plusLtsId.has_value()) {
      const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(*plusLtsId);
      plusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(cellMaterialData.local);
      minusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(
          cellMaterialData.neighbor[faceInformation[ltsFace].plusSide]);
      regionBoundary = boundsRegion(ltsStorage, *plusLtsId, faceInformation[ltsFace].plusSide);
    } else {
      if (!minusLtsId.has_value()) {
        logError() << "The fault face" << meshFace << "has no adjacent cell on this rank.";
      }
      const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(*minusLtsId);
      plusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(
          cellMaterialData.neighbor[faceInformation[ltsFace].minusSide]);
      minusMaterial = dynamic_cast<seissol::model::MaterialOf<Cfg>*>(cellMaterialData.local);
      regionBoundary = boundsRegion(ltsStorage, *minusLtsId, faceInformation[ltsFace].minusSide);
    }

    if (plusMaterial == nullptr || minusMaterial == nullptr) {
      logError() << "Materials on both sides of a fault face do not match.";
    }

    /// Wave speeds and Coefficient Matrices
    auto matAPlus = init::star<Cfg>::template view<0>::create(matAPlusData);
    auto matAMinus = init::star<Cfg>::template view<0>::create(matAMinusData);

    waveSpeedsPlus[ltsFace].density = plusMaterial->getDensity();
    waveSpeedsMinus[ltsFace].density = minusMaterial->getDensity();
    waveSpeedsPlus[ltsFace].pWaveVelocity = plusMaterial->getPWaveSpeed();
    waveSpeedsPlus[ltsFace].sWaveVelocity = plusMaterial->getSWaveSpeed();
    waveSpeedsMinus[ltsFace].pWaveVelocity = minusMaterial->getPWaveSpeed();
    waveSpeedsMinus[ltsFace].sWaveVelocity = minusMaterial->getSWaveSpeed();

    // calculate Impedances Z and eta
    impAndEta[ltsFace] =
        dr::impedancesAndEta<Cfg>(waveSpeedsPlus[ltsFace], waveSpeedsMinus[ltsFace]);

    // The flux through the face is the Jacobian along its normal. The imposed state is given in the
    // coordinates of the face, which T rotates back, so it is the x Jacobian of the material in
    // those coordinates, as for every other face (cf. CellLocalMatrices.cpp); that of the material
    // as given only coincides with it for a material that is the same in every direction.
    std::array<double, 36> faceBond{};
    seissol::model::getBondMatrix(
        fault[meshFace].normal, fault[meshFace].tangent1, fault[meshFace].tangent2, faceBond);
    seissol::model::getTransposedCoefficientMatrix<Cfg>(
        seissol::model::getRotatedMaterialCoefficients(faceBond, *plusMaterial), 0, matAPlus);
    seissol::model::getTransposedCoefficientMatrix<Cfg>(
        seissol::model::getRotatedMaterialCoefficients(faceBond, *minusMaterial), 0, matAMinus);

    switch (plusMaterial->getMaterialType()) {
    case seissol::model::MaterialType::Anisotropic:
      [[fallthrough]];
    case seissol::model::MaterialType::Poroelastic: {
      initializeFaultImpedance<Cfg>(fault[meshFace],
                                    meshFace,
                                    *plusMaterial,
                                    *minusMaterial,
                                    regionBoundary,
                                    impedanceMatrices[ltsFace],
                                    godunovData[ltsFace],
                                    impAndEta[ltsFace],
                                    skins[ltsFace]);
      break;
    }
    default: {
      if constexpr (!seissol::model::MaterialOf<Cfg>::SupportsDR) {
        logError() << "The Dynamic Rupture mechanism does not work with the given material yet. "
                      "(built with:"
                   << seissol::model::MaterialOf<Cfg>::Text << ")";
      }

      // the "fast" case, for isotropic elastic/viscoelastic. Does not need the extra impedance
      // matrices.

      /// Traction matrices for "average" traction

      auto tractionPlusMatrix =
          init::tractionPlusMatrix<Cfg>::view::create(godunovData[ltsFace].tractionPlusMatrix);
      auto tractionMinusMatrix =
          init::tractionMinusMatrix<Cfg>::view::create(godunovData[ltsFace].tractionMinusMatrix);
      const double cZpP = plusMaterial->getDensity() * waveSpeedsPlus[ltsFace].pWaveVelocity;
      const double cZsP = plusMaterial->getDensity() * waveSpeedsPlus[ltsFace].sWaveVelocity;
      const double cZpM = minusMaterial->getDensity() * waveSpeedsMinus[ltsFace].pWaveVelocity;
      const double cZsM = minusMaterial->getDensity() * waveSpeedsMinus[ltsFace].sWaveVelocity;
      const double etaP = cZpP * cZpM / (cZpP + cZpM);
      const double etaS = cZsP * cZsM / (cZsP + cZsM);

      tractionPlusMatrix.setZero();
      tractionPlusMatrix(0, 0) = etaP / cZpP;
      tractionPlusMatrix(3, 1) = etaS / cZsP;
      tractionPlusMatrix(5, 2) = etaS / cZsP;

      tractionMinusMatrix.setZero();
      tractionMinusMatrix(0, 0) = etaP / cZpM;
      tractionMinusMatrix(3, 1) = etaS / cZsM;
      tractionMinusMatrix(5, 2) = etaS / cZsM;
      break;
    }
    }

    /// Transpose matTinv.
    transposeInverseRotation<Cfg>(matTinv, godunovData[ltsFace].dataTinvT);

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
    godunovData[ltsFace].doubledSurfaceArea = 2.0 * surfaceArea;

    runtime::dynamicRupture::kernel::rotateFluxMatrix krnl;
    krnl.T = runtime::init::T::view(Variant, matTData);

    krnl.fluxSolver = runtime::init::fluxSolver::view(Variant, fluxSolverPlus[ltsFace]);
    krnl.fluxScaleDR = -2.0 * plusSurfaceArea / (6.0 * plusVolume);
    krnl.star(0) = runtime::init::star::view(Variant, 0, matAPlusData);
    krnl.execute(Variant);

    krnl.fluxSolver = runtime::init::fluxSolver::view(Variant, fluxSolverMinus[ltsFace]);
    krnl.fluxScaleDR = 2.0 * minusSurfaceArea / (6.0 * minusVolume);
    krnl.star(0) = runtime::init::star::view(Variant, 0, matAMinusData);
    krnl.execute(Variant);
  }
}

} // namespace

void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      initializeDynamicRuptureMatricesOfLayer<decltype(cfg)>(
          layer, meshReader, ltsStorage, backmap);
    });
  }
}

} // namespace seissol::initializer
