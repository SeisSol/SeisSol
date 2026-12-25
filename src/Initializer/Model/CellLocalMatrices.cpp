// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "CellLocalMatrices.h"

#include "Common/ConfigDispatch.h"
#include "Common/Constants.h"
#include "Common/Real.h"
#include "Equations/Datastructures.h" // IWYU pragma: keep
#include "Equations/Setup.h"          // IWYU pragma: keep
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "Geometry/CellTransform.h"
#include "Geometry/MeshDefinition.h"
#include "Geometry/MeshReader.h"
#include "Geometry/MeshTools.h"
#include "Initializer/BasicTypedefs.h"
#include "Initializer/BoundaryHelper.h"
#include "Initializer/BoundarySetup.h"
#include "Initializer/Parameters/ModelParameters.h"
#include "Initializer/TimeStepping/ClusterLayout.h"
#include "Initializer/Typedefs.h"
#include "Kernels/ConfigBoundary.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Backmap.h"
#include "Memory/Tree/Layer.h"
#include "Model/Common.h"
#include "Model/CommonDatastructures.h"
#include "Model/FaceCoupling.h"
#include "Model/RiemannDamping.h"
#include "Model/RusanovDamping.h"
#include "Parallel/MPI.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <optional>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

template <typename Cfg>
void setStarMatrix(const Real<Cfg>* matAT,
                   const Real<Cfg>* matBT,
                   const Real<Cfg>* matCT,
                   const std::array<double, Cell::Dim>& grad,
                   Real<Cfg>* starMatrix) {
  for (std::size_t idx = 0; idx < seissol::tensor::star<Cfg>::size(0); ++idx) {
    starMatrix[idx] = grad[0] * matAT[idx];
  }

  for (std::size_t idx = 0; idx < seissol::tensor::star<Cfg>::size(1); ++idx) {
    starMatrix[idx] += grad[1] * matBT[idx];
  }

  for (std::size_t idx = 0; idx < seissol::tensor::star<Cfg>::size(2); ++idx) {
    starMatrix[idx] += grad[2] * matCT[idx];
  }
}

/// The view of the coupling matrix `data` of a face of a cell of the configuration `Cfg` towards a
/// neighbor of the configuration `NeighborCfg`. It names init::coupling<Cfg> only when it is called
/// for such a pair: a build whose configurations couple no families has no coupling matrices, and
/// init::coupling<Cfg> is void there. Named within the dispatch over the neighbors instead, Clang
/// would reject it already when it substitutes `Cfg` into the lambda, before discarding the branch.
template <typename Cfg, typename NeighborCfg, typename T>
auto couplingViewOf(T* data) {
  return init::coupling<Cfg>::template view<kernels::FamilyOf<NeighborCfg>>::create(data);
}

/// Writes the matrix `matrix` transposed into the view `view`, as the Godunov states are stored;
/// the rest of the view is zero.
template <typename View>
void setTransposed(View& view, const Eigen::MatrixXd& matrix) {
  view.setZero();
  for (Eigen::Index i = 0; i < matrix.rows(); ++i) {
    for (Eigen::Index j = 0; j < matrix.cols(); ++j) {
      if (view.isInRange(j, i)) {
        view(j, i) = matrix(i, j);
      }
    }
  }
}

/// Where the faces that take the flux of a rule of the face map (of the parameter file without one)
/// are counted, those near the fault and the others apart.
std::size_t faceCountSlot(const std::optional<std::size_t>& rule, bool nearFault) {
  const std::size_t source = rule.has_value() ? *rule + 1 : 0;
  return 2 * source + (nearFault ? 1 : 0);
}

/// The star matrices and flux solvers of the cells of a layer of the configuration `Cfg`. Counts
/// the regular faces by their flux in `faceCounts` (see faceCountSlot(); the last entry is for
/// those that keep the Godunov flux at an interface).
template <typename Cfg>
void initializeCellLocalMatricesOfLayer(LTS::Layer& layer,
                                        const seissol::geometry::MeshReader& meshReader,
                                        LTS::Storage& ltsStorage,
                                        const ClusterLayout& clusterLayout,
                                        const parameters::ModelParameters& modelParameters,
                                        std::vector<std::size_t>& faceCounts) {
  using real = Real<Cfg>;
  const std::vector<Element>& elements = meshReader.getElements();
  const std::vector<Vertex>& vertices = meshReader.getVertices();
  constexpr auto Variant = configIdOf<Cfg>();

  static_assert(seissol::tensor::AplusT<Cfg>::Shape[0] == seissol::tensor::AminusT<Cfg>::Shape[0],
                "Shape mismatch for flux matrices");
  static_assert(seissol::tensor::AplusT<Cfg>::Shape[1] == seissol::tensor::AminusT<Cfg>::Shape[1],
                "Shape mismatch for flux matrices");

  const auto* material = layer.var<LTS::Material>();
  const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
  auto* localIntegration = layer.var<LTS::LocalIntegration>(Cfg());
  auto* neighboringIntegration = layer.var<LTS::NeighboringIntegration>(Cfg());
  auto* coupling = layer.var<LTS::Coupling>(Cfg());
  auto* cellInformation = layer.var<LTS::CellInformation>();
  auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
  auto* boundaryMapping = layer.var<LTS::BoundaryMapping>(Cfg());

#pragma omp parallel
  {
    real matATData[tensor::star<Cfg>::size(0)]{};
    real matATtildeData[tensor::star<Cfg>::size(0)]{};
    real matBTData[tensor::star<Cfg>::size(1)]{};
    real matCTData[tensor::star<Cfg>::size(2)]{};
    auto matAT = init::star<Cfg>::template view<0>::create(matATData);
    // matAT with elastic parameters in local coordinate system, used for flux kernel
    auto matATtilde = init::star<Cfg>::template view<0>::create(matATtildeData);
    auto matBT = init::star<Cfg>::template view<0>::create(matBTData);
    auto matCT = init::star<Cfg>::template view<0>::create(matCTData);

    real matTData[seissol::tensor::T<Cfg>::size()]{};
    real matTinvData[seissol::tensor::Tinv<Cfg>::size()]{};
    auto matT = init::T<Cfg>::view::create(matTData);
    auto matTinv = init::Tinv<Cfg>::view::create(matTinvData);

    real qGodLocalData[tensor::QgodLocal<Cfg>::size()]{};
    real qGodNeighborData[tensor::QgodNeighbor<Cfg>::size()]{};
    auto qGodLocal = init::QgodLocal<Cfg>::view::create(qGodLocalData);
    auto qGodNeighbor = init::QgodNeighbor<Cfg>::view::create(qGodNeighborData);

    real rusanovPlusNull[tensor::QcorrLocal<Cfg>::size()]{};
    real rusanovMinusNull[tensor::QcorrNeighbor<Cfg>::size()]{};

#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto clusterId = secondaryInformation[cell].clusterId;
      const auto timeStepWidth = clusterLayout.timestepRate(clusterId);
      const auto meshId = secondaryInformation[cell].meshId;

      // the layer holds materials of exactly this type
      // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
      auto& materialLocal = materialData[cell];

      std::array<double, Cell::Dim> gradXi{};
      std::array<double, Cell::Dim> gradEta{};
      std::array<double, Cell::Dim> gradZeta{};

      const auto transform = seissol::geometry::AffineTransform::fromMeshCell(meshId, meshReader);

      // IMPORTANT NOTE: we rely on the linearity of the cell transform in this place.
      // hence, you may use an AffineTransform with an arbitrary point here; but nothing more.
      const auto grad = transform.refToSpaceJacobianInverse(
          seissol::geometry::CellTransform::VectorEigenT(Cell::ReferenceBarycenter.data()));

      for (std::size_t i = 0; i < Cell::Dim; ++i) {
        gradXi[i] = grad(0, i);
        gradEta[i] = grad(1, i);
        gradZeta[i] = grad(2, i);
      }

      seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 0, matAT);
      seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 1, matBT);
      seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 2, matCT);

      setStarMatrix<Cfg>(
          matATData, matBTData, matCTData, gradXi, localIntegration[cell].starMatrices[0]);
      setStarMatrix<Cfg>(
          matATData, matBTData, matCTData, gradEta, localIntegration[cell].starMatrices[1]);
      setStarMatrix<Cfg>(
          matATData, matBTData, matCTData, gradZeta, localIntegration[cell].starMatrices[2]);

      const double volume = MeshTools::volume(elements[meshId], vertices);

      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        CoordinateT normal{};
        CoordinateT tangent1{};
        CoordinateT tangent2{};
        MeshTools::normalAndTangents(elements[meshId], side, vertices, normal, tangent1, tangent2);
        const double surface = MeshTools::surface(normal);
        MeshTools::normalize(normal, normal);
        MeshTools::normalize(tangent1, tangent1);
        MeshTools::normalize(tangent2, tangent2);

        // Defines a rotation matrix for computing material properties in face-local coordinates
        // for anisotropy. It has no effect for isotropic materials.
        std::array<double, 36> nLocalData{};
        seissol::model::getBondMatrix(normal, tangent1, tangent2, nLocalData);

        // the Riemann problem with the neighbor at their face; it may compute in another
        // configuration (checkConfigBoundaries admits the pairs that can)
        const auto faceType = cellInformation[cell].faceTypes[side];
        const auto neighborConfig = isInternalFaceType(faceType)
                                        ? cellInformation[cell].neighborConfigIds[side]
                                        : configIdOf<Cfg>();
        // whether the face is at the boundary of the region of the mesh that the cell is in
        const bool regionBoundary = faceType == FaceType::Regular &&
                                    ltsStorage
                                            .lookup<LTS::SecondaryInformation>(
                                                secondaryInformation[cell].faceNeighbors[side])
                                            .group != secondaryInformation[cell].group;
        // whether the Godunov state of the face is the one of the interface variables (see
        // model::coupledGodunov)
        bool interfaceState = false;
        dispatchConfig(neighborConfig, [&](auto neighborCfg) {
          using NeighborCfg = decltype(neighborCfg);
          using MaterialT = model::MaterialOf<Cfg>;
          using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
          const auto& neighborMaterial =
              dynamic_cast<const NeighborMaterialT&>(*material[cell].neighbor[side]);
          const auto conductance = seissol::model::seriesConductance(
              model::sideConductance(materialLocal, regionBoundary),
              model::sideConductance(neighborMaterial, regionBoundary));
          if constexpr (!model::SameFamily<MaterialT, NeighborMaterialT>) {
            if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg>) {
              if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
                // the Godunov state of the cell goes into AplusT, and the contribution of the
                // neighbor into the coupling matrix of the face, with which the time integral of
                // the neighbor is converted: AminusT is the flux of the cell alone
                const auto godunov = seissol::model::coupledGodunov(
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, neighborMaterial),
                    conductance);
                setTransposed(qGodLocal, godunov.local);
                setTransposed(
                    qGodNeighbor,
                    Eigen::MatrixXd::Identity(godunov.local.rows(), godunov.local.cols()));

                const auto map = seissol::model::coupledNeighborMap<MaterialT, NeighborMaterialT>(
                    godunov, normal, tangent1, tangent2);
                assert(coupling[cell][side] != nullptr);
                auto couplingView = couplingViewOf<Cfg, NeighborCfg>(coupling[cell][side]);
                couplingView.setZero();
                for (Eigen::Index q = 0; q < map.rows(); ++q) {
                  for (Eigen::Index p = 0; p < map.cols(); ++p) {
                    couplingView(q, p) = static_cast<real>(map(q, p));
                  }
                }
                interfaceState = true;
                return;
              }
            }
            logError() << "The face between the materials" << MaterialT::Text << "and"
                       << NeighborMaterialT::Text
                       << "in different configurations is not a regular face.";
          } else {
            if constexpr (std::is_same_v<model::RiemannQuantitiesOf<MaterialT>,
                                         model::PoroElasticMaterial>) {
              if (faceType == FaceType::Regular && !std::isinf(conductance)) {
                // poroelastic cells with a skin between them
                const auto godunov = seissol::model::coupledGodunov(
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, neighborMaterial),
                    conductance);
                setTransposed(qGodLocal, godunov.local);
                setTransposed(qGodNeighbor, godunov.neighbor);
                interfaceState = true;
                return;
              }
            }
            seissol::model::getFaceGodunovState(
                nLocalData, materialLocal, neighborMaterial, faceType, qGodLocal, qGodNeighbor);
          }
        });
        seissol::model::getTransposedCoefficientMatrix<Cfg>(
            seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
            0,
            matATtilde);

        // Calculate transposed T and Tinv instead
        seissol::model::getFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, matT, matTinv);

        // Scale with |S_side|/|J| and multiply with -1 as the flux matrices
        // must be subtracted.
        const double fluxScale = -2.0 * surface / (6.0 * volume);

        const auto isSpecialBC = [&](std::int8_t side) {
          const auto hasDRFace = [](const CellLocalInformation& ci) {
            bool hasAtLeastOneDRFace = false;
            for (size_t i = 0; i < Cell::NumFaces; ++i) {
              if (ci.faceTypes[i] == FaceType::DynamicRupture) {
                hasAtLeastOneDRFace = true;
              }
            }
            return hasAtLeastOneDRFace;
          };
          const bool thisCellHasAtLeastOneDRFace = hasDRFace(cellInformation[cell]);
          const auto& neighborID = secondaryInformation[cell].faceNeighbors[side];
          const bool neighborBehindSideHasAtLeastOneDRFace =
              neighborID != StoragePosition::NullPosition &&
              hasDRFace(ltsStorage.lookup<LTS::CellInformation>(neighborID));
          const bool adjacentDRFaceExists =
              thisCellHasAtLeastOneDRFace || neighborBehindSideHasAtLeastOneDRFace;
          return (cellInformation[cell].faceTypes[side] == FaceType::Regular) &&
                 adjacentDRFaceExists;
        };

        const auto wavespeedLocal = materialLocal.getMaxWaveSpeed();
        const auto wavespeedNeighbor = material[cell].neighbor[side]->getMaxWaveSpeed();
        const auto wavespeed = std::max(wavespeedLocal, wavespeedNeighbor);

        // check if we're on a face that has an adjacent cell with DR face
        const bool nearFault = isSpecialBC(side);
        const bool regular = cellInformation[cell].faceTypes[side] == FaceType::Regular;

        const auto enforceGodunovBc =
            boundaryProperties(cellInformation[cell].faceTypes[side]).enforcesGodunovFlux;

        const auto enforceGodunovEa = isAtElasticAcousticInterface(material[cell], side);

        const auto enforceGodunov = enforceGodunovBc || enforceGodunovEa || interfaceState;

        // the flux of a regular face: the one of the first rule of the face map that selects it
        // by its tag and the mesh groups on both sides, else the one of the parameter file; both
        // cells of the face see the same tag and groups, and take the same flux
        std::optional<std::size_t> rule;
        if (regular) {
          const auto& neighborInformation = ltsStorage.lookup<LTS::SecondaryInformation>(
              secondaryInformation[cell].faceNeighbors[side]);
          rule = modelParameters.fluxRuleOf(
              static_cast<std::uint32_t>(elements[meshId].faultTags[side]),
              secondaryInformation[cell].group,
              neighborInformation.group,
              nearFault);
          // count each face once, at the cell with the smaller global id: not at the duplicates of
          // the cell in the copy layer, or at its copies which hold other simulations
          if (secondaryInformation[cell].globalId < neighborInformation.globalId &&
              secondaryInformation[cell].duplicate == 0 && secondaryInformation[cell].copyId == 0) {
            const auto slot =
                enforceGodunov ? faceCounts.size() - 1 : faceCountSlot(rule, nearFault);
#pragma omp atomic
            ++faceCounts[slot];
          }
        }
        const auto setting = modelParameters.fluxOfRule(rule, nearFault);

        const auto flux = enforceGodunov ? parameters::NumericalFlux::Godunov : setting.flux;

        // the share of the Godunov flux (the rest is the centered flux) and the factor of the
        // dissipation of the Rusanov flux on this face
        double godunovShare = 1.0;
        double rusanovFactor = 0.0;
        if (flux == parameters::NumericalFlux::Rusanov) {
          godunovShare = 0.0;
          rusanovFactor = 1.0;
        } else if (flux == parameters::NumericalFlux::Centered) {
          godunovShare = 0.0;
        } else if (flux == parameters::NumericalFlux::Mixed) {
          godunovShare = setting.gpart;
          rusanovFactor = setting.rpart;
        }

        // where the material changes, the Rusanov flux must not damp the jumps of all quantities
        // alike (cf. RusanovDamping.h)
        const bool rusanovJump =
            rusanovFactor != 0.0 &&
            !model::sameWaves(
                materialLocal, wavespeedLocal, *material[cell].neighbor[side], wavespeedNeighbor);
        const double uniformFactor = rusanovJump ? 0.0 : rusanovFactor;

        real centralFluxData[tensor::QgodLocal<Cfg>::size()]{};
        real rusanovPlusData[tensor::QcorrLocal<Cfg>::size()]{};
        real rusanovMinusData[tensor::QcorrNeighbor<Cfg>::size()]{};
        auto centralFluxView = init::QgodLocal<Cfg>::view::create(centralFluxData);
        auto rusanovPlusView = init::QcorrLocal<Cfg>::view::create(rusanovPlusData);
        auto rusanovMinusView = init::QcorrNeighbor<Cfg>::view::create(rusanovMinusData);
        // the diagonal ends where the stored block does: with the memory variables among the
        // unknowns, these matrices keep only the rows of the quantities of the Riemann problem
        for (size_t i = 0;
             i < std::min(tensor::QgodLocal<Cfg>::Shape[0], tensor::QgodLocal<Cfg>::Shape[1]);
             i++) {
          if (centralFluxView.isInRange(i, i)) {
            centralFluxView(i, i) = 0.5;
          }
          if (rusanovPlusView.isInRange(i, i)) {
            rusanovPlusView(i, i) = wavespeed * 0.5 * uniformFactor;
          }
          if (rusanovMinusView.isInRange(i, i)) {
            rusanovMinusView(i, i) = -wavespeed * 0.5 * uniformFactor;
          }
        }
        if (rusanovJump) {
          // (the neighbor is of the same family: otherwise, the face enforces the Godunov flux)
          using MaterialT = model::MaterialOf<Cfg>;
          const auto damping = model::rusanovDamping<model::RiemannQuantitiesOf<MaterialT>>(
              nLocalData,
              materialLocal,
              wavespeedLocal,
              *material[cell].neighbor[side],
              wavespeedNeighbor);
          model::addRusanovDamping<MaterialT>(damping,
                                              godunovShare,
                                              setting.damping,
                                              rusanovFactor,
                                              qGodLocal,
                                              qGodNeighbor,
                                              rusanovPlusView,
                                              rusanovMinusView);
        } else {
          // the shares of the upwind damping in the Godunov part of the flux (fluxdamping,
          // fluxdampingnearfault); the faces that enforce the Godunov flux keep it whole
          if (!enforceGodunov && godunovShare != 0.0 && !model::isUpwindDamping(setting.damping)) {
            model::scaleRiemannDamping<model::MaterialOf<Cfg>>(
                qGodLocal, qGodNeighbor, setting.damping);
          }

          // a share of the Godunov flux between 0 and 1: blend the Godunov states (computed anew
          // for every face) with the centered flux
          if (godunovShare != 0.0 && godunovShare != 1.0) {
            for (size_t i = 0; i < tensor::QgodLocal<Cfg>::Shape[0]; ++i) {
              for (size_t j = 0; j < tensor::QgodLocal<Cfg>::Shape[1]; ++j) {
                const real central = i == j ? 0.5 : 0.0;
                if (qGodLocal.isInRange(i, j)) {
                  qGodLocal(i, j) = godunovShare * qGodLocal(i, j) + (1 - godunovShare) * central;
                }
                if (qGodNeighbor.isInRange(i, j)) {
                  qGodNeighbor(i, j) =
                      godunovShare * qGodNeighbor(i, j) + (1 - godunovShare) * central;
                }
              }
            }
          }
        }
        if (rusanovFactor != 0.0) {
          seissol::model::addAnelasticCorrections<Cfg>(materialLocal, rusanovPlusView);
          seissol::model::addAnelasticCorrections<Cfg>(materialLocal, rusanovMinusView);
        }
        const bool centered = godunovShare == 0.0 && !rusanovJump;
        real* qGodLocalUsed = centered ? centralFluxData : qGodLocalData;
        real* qGodNeighborUsed = centered ? centralFluxData : qGodNeighborData;
        real* qCorrLocalUsed = rusanovFactor != 0.0 ? rusanovPlusData : rusanovPlusNull;
        real* qCorrNeighborUsed = rusanovFactor != 0.0 ? rusanovMinusData : rusanovMinusNull;

        runtime::kernel::computeFluxSolverLocal localKrnl;
        localKrnl.fluxScale = fluxScale;
        localKrnl.AplusT =
            runtime::init::AplusT::view(Variant, localIntegration[cell].nApNm1[side]);
        if (cellInformation[cell].faceTypes[side] == FaceType::DynamicRupture) {
          localKrnl.fluxScale = 0;
        }
        localKrnl.QgodLocal = runtime::init::QgodLocal::view(Variant, qGodLocalUsed);
        localKrnl.QcorrLocal = runtime::init::QcorrLocal::view(Variant, qCorrLocalUsed);
        localKrnl.T = runtime::init::T::view(Variant, matTData);
        localKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        localKrnl.star(0) = runtime::init::star::view(Variant, 0, matATtildeData);
        localKrnl.execute(Variant);

        runtime::kernel::computeFluxSolverNeighbor neighKrnl;
        neighKrnl.fluxScale = fluxScale;
        neighKrnl.AminusT =
            runtime::init::AminusT::view(Variant, neighboringIntegration[cell].nAmNm1[side]);
        neighKrnl.QgodNeighbor = runtime::init::QgodNeighbor::view(Variant, qGodNeighborUsed);
        neighKrnl.QcorrNeighbor = runtime::init::QcorrNeighbor::view(Variant, qCorrNeighborUsed);
        neighKrnl.T = runtime::init::T::view(Variant, matTData);
        neighKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        neighKrnl.star(0) = runtime::init::star::view(Variant, 0, matATtildeData);
        if (boundaryProperties(cellInformation[cell].faceTypes[side]).usesFaceAlignedGhostState) {
          // the identity, in the layout it has as a tensor of its own
          neighKrnl.Tinv = runtime::init::identityT::view(Variant, init::identityT<Cfg>::Values);
        }
        neighKrnl.execute(Variant);

        if (cellInformation[cell].faceTypes[side] == FaceType::Dirichlet) {
          // the Dirichlet map is constant over the face, so it becomes part of
          // the local flux solver; what is left of the boundary condition is
          // the constant offset
          runtime::kernel::foldDirichlet foldKrnl;
          foldKrnl.AplusT =
              runtime::init::AplusT::view(Variant, localIntegration[cell].nApNm1[side]);
          foldKrnl.AminusT =
              runtime::init::AminusT::view(Variant, neighboringIntegration[cell].nAmNm1[side]);
          foldKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
          foldKrnl.dirichletMap =
              runtime::init::dirichletMap::view(Variant, boundaryMapping[cell][side].dirichletMap);
          foldKrnl.execute(Variant);
        }

        if (cellInformation[cell].faceTypes[side] == FaceType::FreeSurfaceGravity) {
          // the free-surface-gravity map is constant over the face, so it becomes
          // part of the local flux solver; what is left of the boundary condition
          // is the displacement-driven offset
          runtime::kernel::foldFreeSurfaceGravity foldKrnl;
          foldKrnl.AplusT =
              runtime::init::AplusT::view(Variant, localIntegration[cell].nApNm1[side]);
          foldKrnl.AminusT =
              runtime::init::AminusT::view(Variant, neighboringIntegration[cell].nAmNm1[side]);
          foldKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
          foldKrnl.execute(Variant);
        }
      }

      seissol::model::initializeSpecificLocalData<Cfg>(
          materialLocal, timeStepWidth, &localIntegration[cell].specific);

      seissol::model::initializeSpecificNeighborData<Cfg>(materialLocal,
                                                          &neighboringIntegration[cell].specific);
    }
  }
}

/// The numbers of the regular faces of the run by their flux, in the log.
void logFluxes(const parameters::ModelParameters& modelParameters,
               std::vector<std::size_t>& faceCounts) {
  seissol::Mpi::mpi.allreduceContainer(faceCounts, MPI_SUM);
  logInfo() << "The regular faces by their flux:";
  for (std::size_t slot = 0; slot + 1 < faceCounts.size(); ++slot) {
    if (faceCounts[slot] == 0) {
      continue;
    }
    // as in faceCountSlot
    const bool nearFault = slot % 2 == 1;
    std::optional<std::size_t> rule;
    if (slot >= 2) {
      rule = slot / 2 - 1;
    }
    const auto setting = modelParameters.fluxOfRule(rule, nearFault);
    const auto source = rule.has_value() ? modelParameters.fluxRules[rule.value()].name
                                         : std::string("the parameter file");
    const auto line = std::to_string(faceCounts[slot]) +
                      (nearFault ? " near the fault: " : " away from the fault: ") +
                      setting.describe() + " (" + source + ")";
    logInfo() << line.c_str();
  }
  if (faceCounts.back() != 0) {
    const auto line = std::to_string(faceCounts.back()) +
                      " at interfaces keep the Godunov flux (between materials of different "
                      "families, at hydraulic skins)";
    logInfo() << line.c_str();
  }
}

} // namespace

void initializeCellLocalMatrices(const seissol::geometry::MeshReader& meshReader,
                                 LTS::Storage& ltsStorage,
                                 const ClusterLayout& clusterLayout,
                                 const parameters::ModelParameters& modelParameters) {
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::Material>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::LocalIntegration>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::NeighboringIntegration>().mask);

  // the regular faces by their flux: by the parameter file (away from the fault, near it), by each
  // rule of the face map (alike), and those that keep the Godunov flux at an interface
  std::vector<std::size_t> faceCounts(2 * (modelParameters.fluxRules.size() + 1) + 1, 0);
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      initializeCellLocalMatricesOfLayer<decltype(cfg)>(
          layer, meshReader, ltsStorage, clusterLayout, modelParameters, faceCounts);
    });
  }
  logFluxes(modelParameters, faceCounts);
}

} // namespace seissol::initializer
