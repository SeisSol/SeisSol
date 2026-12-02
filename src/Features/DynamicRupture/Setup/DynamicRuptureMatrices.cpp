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
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/Impedance.h"      // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"
#include "WavePropagation/Solver/Setup.h" // IWYU pragma: keep

#include <Eigen/Core>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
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
  for (size_t row = 0; row < Dim1; ++row) {
    for (size_t col = 0; col < Dim2; ++col) {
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
 * Quantity indices the traction components live at, i.e. the rows of the traction averaging
 * matrices of a material whose Riemann problem decouples into scalar impedances. They have to
 * match the sparsity pattern the code generator builds for tractionPlusMatrix.
 *
 * The rows are those of what a cell transports, which is where the stress is only at the front
 * of the layout for a material that keeps it in its state. One that derives it carries it
 * further along, and then so does the map from the interpolated state onto the traction of a
 * face.
 */
constexpr auto tractionRowIndices() {
  constexpr auto Offset = generated::TransportTractionOffset;
  std::array<std::size_t, 3> rows{};
  for (std::size_t i = 0; i < rows.size(); ++i) {
    rows[i] = Offset + ::seissol::model::SymTensor2Traction[i];
  }
  return rows;
}

/**
 * The "general" material case: impedance, eta and traction averaging matrices of a face whose
 * admittance is a full matrix, from the admittances of both sides.
 *
 * A template, so that the `if constexpr` below depends on MaterialT: every build instantiates it
 * with its own material, but the body is only compiled for the materials that take this path.
 * Their code generator gives the traction averaging matrices the full pattern, and their Riemann
 * problem couples the traction components. Everything else, isotropic elastic and viscoelastic
 * included, uses the scalar impedances.
 */
template <typename MaterialT>
void initializeFaultImpedance(const Fault& fault,
                              std::size_t meshFace,
                              const MaterialT& plusMaterial,
                              const MaterialT& minusMaterial,
                              seissol::dr::ImpedanceMatrices& impedanceMatrices,
                              DRGodunovData& godunovData,
                              seissol::dr::ImpedancesAndEta& impAndEta) {
  if constexpr (MaterialT::Type == seissol::model::MaterialType::Anisotropic ||
                MaterialT::Type == seissol::model::MaterialType::Poroelastic) {
    using ImpedanceCompute = seissol::model::ImpedanceCompute<MaterialT>;
    constexpr std::size_t N = ImpedanceCompute::Dim;
    // Zplus, Zminus and eta all share this dimension in the code generator
    static_assert(N == tensor::Zminus::Shape[0],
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
                 << violation.value();
    }

    const auto& impedanceMatrix = faultImpedance.admittancePlus;
    const auto& impedanceNeigMatrix = faultImpedance.admittanceMinus;
    const auto& etaMatrix = faultImpedance.eta;
    // the kernel contracts Q["kq"] * tractionMatrix["qp"], i.e. it applies
    // the transpose -- and b = eta * Y is not symmetric for a bimaterial
    // anisotropic interface (a few percent for realistic contrasts).
    const Eigen::Matrix<double, N, N> bMatrix = faultImpedance.bPlus.transpose();
    const Eigen::Matrix<double, N, N> bNeigMatrix = faultImpedance.bMinus.transpose();

    auto impedanceView = init::Zplus::view::create(impedanceMatrices.impedance);
    auto impedanceNeigView = init::Zminus::view::create(impedanceMatrices.impedanceNeig);
    auto etaView = init::eta::view::create(impedanceMatrices.eta);
    auto tractionPlusMatrix =
        init::tractionPlusMatrix::view::create(godunovData.tractionPlusMatrix);
    auto tractionMinusMatrix =
        init::tractionMinusMatrix::view::create(godunovData.tractionMinusMatrix);

    copyEigenToYateto(impedanceMatrix, impedanceView);
    copyEigenToYateto(impedanceNeigMatrix, impedanceNeigView);
    copyEigenToYateto(etaMatrix, etaView);
    // the rows of the traction averaging matrices; they have to match the sparsity pattern the
    // code generator builds for tractionPlusMatrix. A material on this path keeps its stress in
    // its state, so the rows of the state are the rows of what the cell transports as well, and
    // no transport offset enters here.
    constexpr auto TractionRows = ImpedanceCompute::TractionIndices;
    copyEigenToYateto(bMatrix, tractionPlusMatrix, TractionRows);
    copyEigenToYateto(bNeigMatrix, tractionMinusMatrix, TractionRows);

    // reconstruction of the stress components outside of the Riemann problem; only needed by
    // the fault receiver output, which evaluates them on the plus side
    for (std::size_t col = 0; col < N; ++col) {
      for (std::size_t row = 0; row < 3; ++row) {
        impedanceMatrices.lateralStress[col * 3 + row] =
            static_cast<real>(faultImpedance.lateralStressPlus(row, col));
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
    }
  }
}

} // namespace

void initializeDynamicRuptureMatrices(const seissol::geometry::MeshReader& meshReader,
                                      LTS::Storage& ltsStorage,
                                      const LTS::Backmap& backmap,
                                      DynamicRupture::Storage& drStorage) {
  real matTData[tensor::T::size()]{};
  real matTinvData[tensor::Tinv::size()]{};
  // A flux Jacobian of the face normal, one per side.
  using Setup = seissol::model::MaterialSetup<seissol::model::MaterialT>;
  real matAPlusData[Setup::CoefficientSize]{};
  real matAMinusData[Setup::CoefficientSize]{};

  const auto& fault = meshReader.getFault();

  const auto getDupOpt = [&](const auto& elem, std::size_t duplicate) {
    if (elem.hasValue()) {
      return backmap.getDup(elem.value(), duplicate);
    }
    return std::optional<StoragePosition>();
  };

  for (auto& layer : drStorage.leaves(Ghost)) {
    auto* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>();
    auto* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>();
    auto* solverLocalDataPlus = layer.var<DynamicRupture::SolverLocalDataPlus>();
    auto* solverLocalDataMinus = layer.var<DynamicRupture::SolverLocalDataMinus>();
    auto* timeDerivativePlus = layer.var<DynamicRupture::TimeDerivativePlus>();
    auto* timeDerivativeMinus = layer.var<DynamicRupture::TimeDerivativeMinus>();
    auto* timeDerivativePlusDevice = layer.var<DynamicRupture::TimeDerivativePlusDevice>();
    auto* timeDerivativeMinusDevice = layer.var<DynamicRupture::TimeDerivativeMinusDevice>();
    auto* godunovData = layer.var<DynamicRupture::GodunovData>();
    auto* imposedStatePlus = layer.var<DynamicRupture::ImposedStatePlus>(AllocationPlace::Host);
    auto* imposedStateMinus = layer.var<DynamicRupture::ImposedStateMinus>(AllocationPlace::Host);
    auto* fluxSolverPlus = layer.var<DynamicRupture::FluxSolverPlus>(AllocationPlace::Host);
    auto* fluxSolverMinus = layer.var<DynamicRupture::FluxSolverMinus>(AllocationPlace::Host);
    auto* imposedStatePlusDevice =
        layer.var<DynamicRupture::ImposedStatePlus>(AllocationPlace::Device);
    auto* imposedStateMinusDevice =
        layer.var<DynamicRupture::ImposedStateMinus>(AllocationPlace::Device);
    auto* fluxSolverPlusDevice = layer.var<DynamicRupture::FluxSolverPlus>(AllocationPlace::Device);
    auto* fluxSolverMinusDevice =
        layer.var<DynamicRupture::FluxSolverMinus>(AllocationPlace::Device);
    auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
    auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
    auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
    auto* impAndEta = layer.var<DynamicRupture::ImpAndEta>();
    seissol::dr::NodalImpedanceParameters* nodalImpedanceParams = nullptr;
    if constexpr (seissol::dr::NodalImpedance) {
      nodalImpedanceParams = layer.var<DynamicRupture::NodalImpedanceParams>();
    }
    auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>();

#pragma omp parallel for private(matTData, matTinvData, matAPlusData, matAMinusData)               \
    schedule(static)
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      const std::size_t meshFace = faceInformation[ltsFace].meshFace;
      assert(fault[meshFace].element.hasValue() || fault[meshFace].neighborElement.hasValue());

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
      const typename ::seissol::model::MaterialT::Solver::LocalData* localData1 = nullptr;
      const typename ::seissol::model::MaterialT::Solver::LocalData* localData2 = nullptr;
      real* timeDerivative1 = nullptr;
      real* timeDerivative2 = nullptr;
      real* timeDerivative1Device = nullptr;
      real* timeDerivative2Device = nullptr;

      const auto getDofs = [&](const StoragePosition& position) -> real* {
        const auto halo = ltsStorage.getColorMap().argument(position.color).halo;
        if (halo == HaloType::Ghost) {
          return ltsStorage.lookup<LTS::DofsHalo>(position);
        } else {
          return ltsStorage.lookup<LTS::Dofs>(position);
        }
      };

      for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
        const auto positionOpt = backmap.getDup(derivativesMeshId, duplicate);
        if (positionOpt.has_value()) {
          const auto position = positionOpt.value();
          const auto& cellInformation = ltsStorage.lookup<LTS::CellInformation>(position);
          if (timeDerivative1 == nullptr &&
              cellInformation.ltsSetup.hasBuffer(BufferType::Derivatives)) {
            timeDerivative1 = ltsStorage.lookup<LTS::Derivatives>(position);
            timeDerivative1Device = ltsStorage.lookup<LTS::DerivativesDevice>(position);

            timeDofs1 = getDofs(position);
            localData1 = &ltsStorage.lookup<LTS::SolverLocalData>(position);
          }
          if (timeDerivative2 == nullptr &&
              cellInformation.ltsSetup.neighborBuffer(derivativesSide) == BufferType::Derivatives) {
            timeDerivative2 = ltsStorage.lookup<LTS::FaceNeighbors>(position)[derivativesSide];
            timeDerivative2Device =
                ltsStorage.lookup<LTS::FaceNeighborsDevice>(position)[derivativesSide];

            const auto& secondaryInformation =
                ltsStorage.lookup<LTS::SecondaryInformation>(position);
            timeDofs2 = getDofs(secondaryInformation.faceNeighbors[derivativesSide]);
            localData2 = &ltsStorage.lookup<LTS::SolverLocalData>(
                secondaryInformation.faceNeighbors[derivativesSide]);
          }
        }
      }

      assert(timeDerivative1 != nullptr && timeDerivative2 != nullptr);

      if (fault[meshFace].element.hasValue()) {
        timeDofsPlus[ltsFace] = timeDofs1;
        timeDofsMinus[ltsFace] = timeDofs2;
        solverLocalDataPlus[ltsFace] = localData1;
        solverLocalDataMinus[ltsFace] = localData2;
        timeDerivativePlus[ltsFace] = timeDerivative1;
        timeDerivativeMinus[ltsFace] = timeDerivative2;
        timeDerivativePlusDevice[ltsFace] = timeDerivative1Device;
        timeDerivativeMinusDevice[ltsFace] = timeDerivative2Device;
      } else {
        timeDofsPlus[ltsFace] = timeDofs2;
        timeDofsMinus[ltsFace] = timeDofs1;
        solverLocalDataPlus[ltsFace] = localData2;
        solverLocalDataMinus[ltsFace] = localData1;
        timeDerivativePlus[ltsFace] = timeDerivative2;
        timeDerivativeMinus[ltsFace] = timeDerivative1;
        timeDerivativePlusDevice[ltsFace] = timeDerivative2Device;
        timeDerivativeMinusDevice[ltsFace] = timeDerivative1Device;
      }

      assert(timeDerivativePlus[ltsFace] != nullptr && timeDerivativeMinus[ltsFace] != nullptr);

      /// DR mapping for elements
      for (std::size_t duplicate = 0; duplicate < LTS::Backmap::MaxDuplicates; ++duplicate) {
        const auto plusLtsId = getDupOpt(fault[meshFace].element, duplicate);
        const auto minusLtsId = getDupOpt(fault[meshFace].neighborElement, duplicate);

        assert(duplicate != 0 || plusLtsId.has_value() || minusLtsId.has_value());

        if (plusLtsId.has_value()) {

#pragma omp critical
          {
            CellDRMapping& mapping = ltsStorage.lookup<LTS::DRMapping>(
                plusLtsId.value())[faceInformation[ltsFace].plusSide];
            mapping.side = faceInformation[ltsFace].plusSide;
            mapping.faceRelation = 0;
            mapping.godunov = &imposedStatePlus[ltsFace][0];
            mapping.fluxSolver = &fluxSolverPlus[ltsFace][0];
            CellDRMapping& mappingDevice = ltsStorage.lookup<LTS::DRMappingDevice>(
                plusLtsId.value())[faceInformation[ltsFace].plusSide];
            mappingDevice.side = faceInformation[ltsFace].plusSide;
            mappingDevice.faceRelation = 0;
            mappingDevice.godunov = &imposedStatePlusDevice[ltsFace][0];
            mappingDevice.fluxSolver = &fluxSolverPlusDevice[ltsFace][0];
          }
        }
        if (minusLtsId.has_value()) {

#pragma omp critical
          {
            CellDRMapping& mapping = ltsStorage.lookup<LTS::DRMapping>(
                minusLtsId.value())[faceInformation[ltsFace].minusSide];
            mapping.side = faceInformation[ltsFace].minusSide;
            mapping.faceRelation = faceInformation[ltsFace].faceRelation;
            mapping.godunov = &imposedStateMinus[ltsFace][0];
            mapping.fluxSolver = &fluxSolverMinus[ltsFace][0];
            CellDRMapping& mappingDevice = ltsStorage.lookup<LTS::DRMappingDevice>(
                minusLtsId.value())[faceInformation[ltsFace].minusSide];
            mappingDevice.side = faceInformation[ltsFace].minusSide;
            mappingDevice.faceRelation = faceInformation[ltsFace].faceRelation;
            mappingDevice.godunov = &imposedStateMinusDevice[ltsFace][0];
            mappingDevice.fluxSolver = &fluxSolverMinusDevice[ltsFace][0];
          }
        }
      }

      /// Transformation matrix
      auto matT = init::T::view::create(matTData);
      auto matTinv = init::Tinv::view::create(matTinvData);
      seissol::model::getFaceRotationMatrix(fault[meshFace].normal,
                                            fault[meshFace].tangent1,
                                            fault[meshFace].tangent2,
                                            matT,
                                            matTinv);

      /// Materials
      const seissol::model::MaterialT* plusMaterial = nullptr;
      const seissol::model::MaterialT* minusMaterial = nullptr;
      const auto plusLtsId = getDupOpt(fault[meshFace].element, 0);
      const auto minusLtsId = getDupOpt(fault[meshFace].neighborElement, 0);

      assert(plusLtsId.has_value() || minusLtsId.has_value());

      if (plusLtsId.has_value()) {
        const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(plusLtsId.value());
        plusMaterial = dynamic_cast<seissol::model::MaterialT*>(cellMaterialData.local);
        minusMaterial = dynamic_cast<seissol::model::MaterialT*>(
            cellMaterialData.neighbor[faceInformation[ltsFace].plusSide]);
      } else {
        assert(minusLtsId.has_value());
        const auto& cellMaterialData = ltsStorage.lookup<LTS::Material>(minusLtsId.value());
        plusMaterial = dynamic_cast<seissol::model::MaterialT*>(
            cellMaterialData.neighbor[faceInformation[ltsFace].minusSide]);
        minusMaterial = dynamic_cast<seissol::model::MaterialT*>(cellMaterialData.local);
      }

      if (plusMaterial == nullptr || minusMaterial == nullptr) {
        logError() << "Materials on both sides of a fault face do not match.";
      }

      /// Wave speeds and Coefficient Matrices
      auto matAPlus = Setup::CoefficientView::create(matAPlusData);
      auto matAMinus = Setup::CoefficientView::create(matAMinusData);

      waveSpeedsPlus[ltsFace].density = plusMaterial->getDensity();
      waveSpeedsMinus[ltsFace].density = minusMaterial->getDensity();
      waveSpeedsPlus[ltsFace].pWaveVelocity = plusMaterial->getPWaveSpeed();
      waveSpeedsPlus[ltsFace].sWaveVelocity = plusMaterial->getSWaveSpeed();
      waveSpeedsMinus[ltsFace].pWaveVelocity = minusMaterial->getPWaveSpeed();
      waveSpeedsMinus[ltsFace].sWaveVelocity = minusMaterial->getSWaveSpeed();

      // calculate Impedances Z and eta
      impAndEta[ltsFace].zp =
          (waveSpeedsPlus[ltsFace].density * waveSpeedsPlus[ltsFace].pWaveVelocity);
      impAndEta[ltsFace].zpNeig =
          (waveSpeedsMinus[ltsFace].density * waveSpeedsMinus[ltsFace].pWaveVelocity);
      impAndEta[ltsFace].zs =
          (waveSpeedsPlus[ltsFace].density * waveSpeedsPlus[ltsFace].sWaveVelocity);
      impAndEta[ltsFace].zsNeig =
          (waveSpeedsMinus[ltsFace].density * waveSpeedsMinus[ltsFace].sWaveVelocity);

      impAndEta[ltsFace].invZp = 1 / impAndEta[ltsFace].zp;
      impAndEta[ltsFace].invZpNeig = 1 / impAndEta[ltsFace].zpNeig;
      impAndEta[ltsFace].invZs = 1 / impAndEta[ltsFace].zs;
      impAndEta[ltsFace].invZsNeig = 1 / impAndEta[ltsFace].zsNeig;

      impAndEta[ltsFace].etaP =
          1.0 / (1.0 / impAndEta[ltsFace].zp + 1.0 / impAndEta[ltsFace].zpNeig);
      impAndEta[ltsFace].invEtaS = 1.0 / impAndEta[ltsFace].zs + 1.0 / impAndEta[ltsFace].zsNeig;
      impAndEta[ltsFace].etaS =
          1.0 / (1.0 / impAndEta[ltsFace].zs + 1.0 / impAndEta[ltsFace].zsNeig);

      // What is left of the constitutive law once a node hands over its
      // state: the density and the undamaged moduli are in the wave speeds of
      // this face already.
      if constexpr (seissol::dr::NodalImpedance) {
        // The strain a side carries before the first timestep belongs to the
        // frame it was given in, and what a node reads is rotated into the
        // frame of the face; so it is rotated here, once.
        std::array<double, 36> nodalBond{};
        seissol::model::getBondMatrix(
            fault[meshFace].normal, fault[meshFace].tangent1, fault[meshFace].tangent2, nodalBond);
        seissol::dr::setNodalImpedanceParameters(
            *plusMaterial, *minusMaterial, nodalBond, nodalImpedanceParams[ltsFace]);
      }

      seissol::model::getTransposedCoefficientMatrix(*plusMaterial, 0, matAPlus);
      seissol::model::getTransposedCoefficientMatrix(*minusMaterial, 0, matAMinus);

      switch (plusMaterial->getMaterialType()) {
      case seissol::model::MaterialType::Anisotropic:
        [[fallthrough]];
      case seissol::model::MaterialType::Poroelastic: {
        initializeFaultImpedance(fault[meshFace],
                                 meshFace,
                                 *plusMaterial,
                                 *minusMaterial,
                                 impedanceMatrices[ltsFace],
                                 godunovData[ltsFace],
                                 impAndEta[ltsFace]);
        break;
      }
      default: {

        // NOTE: could be made `if constexpr`. However, that breaks ICC with a segfault.
        // So we don't do that, yet (until we drop ICC support at least).

        if (!::seissol::model::MaterialT::SupportsDR) {
          logError() << "The Dynamic Rupture mechanism does not work with the given material yet. "
                        "(built with:"
                     << ::seissol::model::MaterialT::Text << ")";
        }

        // the "fast" case, for isotropic elastic/viscoelastic. Does not need the extra impedance
        // matrices.

        /// Traction matrices for "average" traction

        auto tractionPlusMatrix =
            init::tractionPlusMatrix::view::create(godunovData[ltsFace].tractionPlusMatrix);
        auto tractionMinusMatrix =
            init::tractionMinusMatrix::view::create(godunovData[ltsFace].tractionMinusMatrix);
        const double cZpP = plusMaterial->getDensity() * waveSpeedsPlus[ltsFace].pWaveVelocity;
        const double cZsP = plusMaterial->getDensity() * waveSpeedsPlus[ltsFace].sWaveVelocity;
        const double cZpM = minusMaterial->getDensity() * waveSpeedsMinus[ltsFace].pWaveVelocity;
        const double cZsM = minusMaterial->getDensity() * waveSpeedsMinus[ltsFace].sWaveVelocity;
        const double etaP = cZpP * cZpM / (cZpP + cZpM);
        const double etaS = cZsP * cZsM / (cZsP + cZsM);

        // Where the traction sits in what a cell transports.
        constexpr auto TractionRows = tractionRowIndices();

        tractionPlusMatrix.setZero();
        tractionPlusMatrix(TractionRows[0], 0) = etaP / cZpP;
        tractionPlusMatrix(TractionRows[1], 1) = etaS / cZsP;
        tractionPlusMatrix(TractionRows[2], 2) = etaS / cZsP;

        tractionMinusMatrix.setZero();
        tractionMinusMatrix(TractionRows[0], 0) = etaP / cZpM;
        tractionMinusMatrix(TractionRows[1], 1) = etaS / cZsM;
        tractionMinusMatrix(TractionRows[2], 2) = etaS / cZsM;
        break;
      }
      }

      /// Transposed inverse rotation
      // A face rotates what crosses it, which is the transported tensor --
      // the state wherever the flux is linear, and wider where it is not.
      real transportTinvData[tensor::transportTinv::size()]{};
      auto transportTinv = init::transportTinv::view::create(transportTinvData);
      transportTinv.setZero();
      seissol::model::detail::writeRotationBlocks<true>(seissol::model::MaterialT::TransportGroups,
                                                        fault[meshFace].normal,
                                                        fault[meshFace].tangent1,
                                                        fault[meshFace].tangent2,
                                                        transportTinv);
      // Transposed through the view rather than through a kernel, because TinvT
      // is stored in whichever layout the projections read it from -- packed to
      // its sparsity pattern where the build can take a packed operand -- and a
      // packed destination is not something the generated copy can write.
      // forall visits the entries the view actually stores, so the same line
      // fills a dense and a packed TinvT, and the entries a packed one leaves
      // out are the ones the rotation has no value for anyway.
      auto tinvT = init::TinvT::view::create(godunovData[ltsFace].dataTinvT);
      tinvT.forall([&transportTinv](const auto* entry, auto& value) {
        value = transportTinv(entry[1], entry[0]);
      });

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

      dynamicRupture::kernel::rotateFluxMatrix krnl;
      // A flux solver built from the flux of the face normal reads constants of
      // the layout -- which quantity feeds which equation, and the normal of a
      // face frame. One built from a star matrix reads none, which is why this
      // did not have to be here before a material derived its traction.
      krnl.bindGlobals(Pool::host());
      krnl.T = matTData;

      seissol::model::bindFaultFluxSolver(krnl, *plusMaterial, matAPlusData);
      krnl.fluxSolver = fluxSolverPlus[ltsFace];
      krnl.fluxScaleDR = -2.0 * plusSurfaceArea / (6.0 * plusVolume);
      krnl.execute();

      seissol::model::bindFaultFluxSolver(krnl, *minusMaterial, matAMinusData);
      krnl.fluxSolver = fluxSolverMinus[ltsFace];
      krnl.fluxScaleDR = 2.0 * minusSurfaceArea / (6.0 * minusVolume);
      krnl.execute();
    }
  }
}

} // namespace seissol::initializer
