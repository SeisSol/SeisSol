// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "CellLocalMatrices.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/operatorlayout.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// Whether the solver of the configuration `Cfg` builds the flux solvers of a face from a table of
/// its own rather than from a Godunov state (see SolverSetup::assembleTabulatedFaceFlux).
/// Whether the material of the configuration `Cfg` keeps the geometry of a cell in place of its
/// star matrices, from which its solver assembles the operator per step (see
/// MaterialSetup::fillStarMatrices).
template <typename Cfg>
constexpr bool starFromGeometry() {
  using MaterialT = model::MaterialOf<Cfg>;
  return requires(const MaterialT& material,
                  const std::array<double, Cell::Dim>& gradient,
                  LocalIntegrationData<Cfg>& data) {
    seissol::model::MaterialSetup<MaterialT>::fillStarMatrices(
        material, gradient, gradient, gradient, data.starMatrices);
  };
}

template <typename Cfg>
constexpr bool fluxSolverFromTable() {
  if constexpr (requires { kernels::SolverOf<Cfg>::FluxSolverFromTable; }) {
    return kernels::SolverOf<Cfg>::FluxSolverFromTable;
  } else {
    return false;
  }
}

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

/// The material of both sides of a face, at the points of that face its flux is integrated at.
///
/// Each side was asked for the material at those points inside its own cell, in the numbering its
/// own parametrisation of the face gives them. The neighbor sees the face with the other
/// parametrisation, so its values are renumbered into this cell's ordering; then both give the same
/// physical point at the same index, which is what the flux of a point is built from.
template <typename Cfg, typename MaterialT>
void faceMaterials(const MaterialT* ownSamples,
                   const MaterialT* neighborSamples,
                   std::uint8_t faceRelation,
                   std::array<MaterialT, FluxFaceNodes<Cfg>>& own,
                   std::array<MaterialT, FluxFaceNodes<Cfg>>& neighbor) {
  const auto& renumbering =
      generated::OperatorTables<Cfg>::FaceOrientationPermutations[faceRelation];
  for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
    own[node] = ownSamples[node];
    neighbor[node] = neighborSamples[renumbering[node]];
  }
}

/// The star matrices and flux solvers of the cells of a layer of the configuration `Cfg`; where the
/// faces carry their flux at their points (NodalFlux), from the material there, `faceSamples`.
template <typename Cfg>
void initializeCellLocalMatricesOfLayer(LTS::Layer& layer,
                                        const seissol::geometry::MeshReader& meshReader,
                                        LTS::Storage& ltsStorage,
                                        Boundary::Storages* boundaryStorages,
                                        const ClusterLayout& clusterLayout,
                                        const parameters::WavePropagationParameters& parameters,
                                        const FaceSamples& faceSamples) {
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
  // the maps of the Dirichlet faces, which the flux solvers absorb
  const auto* boundarySlots = layer.var<LTS::BoundarySlots>();
  const DirichletFace<Cfg>* dirichletFaces =
      boundaryStorages != nullptr
          ? Boundary::facesOfLayer<Cfg>(*boundaryStorages, layer.id(), AllocationPlace::Host)
                .dirichlet
          : nullptr;

#pragma omp parallel
  {
    // matAT with elastic parameters in local coordinate system, used for flux kernel
    real matATtildeData[tensor::star<Cfg>::size(0)]{};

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
      // such a cell lifts its fluxes without material (WeightAdjustable)
      const bool weightAdjusted = WeightAdjustable<Cfg> && cellInformation[cell].weightAdjusted;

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

      // the cell as the mesh gives it, where it may be curved
      const auto curvedTransform =
          Curvilinear<Cfg> ? seissol::geometry::cellTransformOf(meshId, meshReader) : nullptr;

      if constexpr (FactoredStar<Cfg>) {
        // the rows of the inverse Jacobian and the coefficients of the material, which the
        // kernels scale the fixed structures of the operator by (see kernels::bindStarOperands)
        if constexpr (Curvilinear<Cfg>) {
          // a curved cell has its metric at every point the operator is formed at, and its
          // weight and its volume term take the Jacobian determinant there
          CurvedCell<Cfg>::setGradients(*curvedTransform,
                                        localIntegration[cell].referenceGradients);
          CurvedCell<Cfg>::setWeightScale(*curvedTransform, localIntegration[cell].weightScale);
          CurvedCell<Cfg>::setSplitCoefficients(
              *curvedTransform,
              layer.var<LTS::NodalMaterialData>(Cfg())[cell].data(),
              localIntegration[cell].splitCoefficients);
        } else {
          CurvedCell<Cfg>::setConstantGradients(grad, localIntegration[cell].referenceGradients);
        }
        if constexpr (NodalMaterial<Cfg>) {
          // one operator per sample point, so one coefficient per point
          const auto& sampled = layer.var<LTS::NodalMaterialData>(Cfg())[cell];
          for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
            const auto coefficients = seissol::model::getStarCoefficients<Cfg>(sampled[point]);
            for (std::size_t i = 0; i < coefficients.size(); ++i) {
              localIntegration[cell].materialCoefficients[i][point] = coefficients[i];
            }
            if constexpr (NodalSource<Cfg>) {
              // the source term varies with the material just as the flux does
              const auto source = seissol::model::getSourceCoefficients<Cfg>(sampled[point]);
              for (std::size_t i = 0; i < source.size(); ++i) {
                localIntegration[cell].sourceCoefficients[i][point] = source[i];
              }
              if constexpr (NodalSourceDeviation<Cfg>) {
                // what this point asks for beyond the term the cell already carries, which is the
                // part a solve done once per cell misses
                const auto mean = seissol::model::getSourceCoefficients<Cfg>(materialLocal);
                for (std::size_t i = 0; i < source.size(); ++i) {
                  localIntegration[cell].sourceDeviation[i][point] = source[i] - mean[i];
                }
              }
            }
          }
        } else {
          const auto coefficients = seissol::model::getStarCoefficients<Cfg>(materialLocal);
          for (std::size_t i = 0; i < coefficients.size(); ++i) {
            localIntegration[cell].materialCoefficients[i][0] = coefficients[i];
          }
        }
      } else if constexpr (starFromGeometry<Cfg>()) {
        // the operator of a cell whose material follows its state is assembled per step, from the
        // rows of the Jacobian that the cell keeps in place of its star matrices
        seissol::model::MaterialSetup<model::MaterialOf<Cfg>>::fillStarMatrices(
            materialLocal, gradXi, gradEta, gradZeta, localIntegration[cell].starMatrices);
      } else {
        real matATData[tensor::star<Cfg>::size(0)]{};
        real matBTData[tensor::star<Cfg>::size(1)]{};
        real matCTData[tensor::star<Cfg>::size(2)]{};
        auto matAT = init::star<Cfg>::template view<0>::create(matATData);
        auto matBT = init::star<Cfg>::template view<0>::create(matBTData);
        auto matCT = init::star<Cfg>::template view<0>::create(matCTData);
        seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 0, matAT);
        seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 1, matBT);
        seissol::model::getTransposedCoefficientMatrix<Cfg>(materialLocal, 2, matCT);

        setStarMatrix<Cfg>(
            matATData, matBTData, matCTData, gradXi, localIntegration[cell].starMatrices[0]);
        setStarMatrix<Cfg>(
            matATData, matBTData, matCTData, gradEta, localIntegration[cell].starMatrices[1]);
        setStarMatrix<Cfg>(
            matATData, matBTData, matCTData, gradZeta, localIntegration[cell].starMatrices[2]);
      }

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

        // check if we're on a face that has an adjacent cell with DR face
        const auto fluxDefault = isSpecialBC(side) ? parameters.fluxNearFault : parameters.flux;

        // A solver whose cells transport more than their state builds the pair of matrices of a
        // face from the flux of the face normal, as there is no Godunov state of what it
        // transports (SolverSetup::assembleTabulatedFaceFlux): the constant half into the local
        // flux solver, the dissipation of the two wave families into the neighboring one and into
        // the data of the solver; an upwind flux where the run asks for Godunov's.
        if constexpr (fluxSolverFromTable<Cfg>()) {
          seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>::
              assembleTabulatedFaceFlux(cellInformation[cell].faceTypes[side],
                                        side,
                                        surface,
                                        volume,
                                        normal,
                                        tangent1,
                                        tangent2,
                                        materialLocal,
                                        localIntegration[cell].nApNm1[side],
                                        neighboringIntegration[cell].nAmNm1[side],
                                        neighboringIntegration[cell].specific.nAmNm1Shear[side],
                                        fluxDefault == parameters::NumericalFlux::Godunov);
          continue;
        }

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
        // (a solver with a table of its own for the flux solvers of a face does not get here, see
        // above; its star matrices are no coefficient matrix to lift)
        if constexpr (!fluxSolverFromTable<Cfg>()) {
          auto matATtilde = init::star<Cfg>::template view<0>::create(matATtildeData);
          liftedCoefficientMatrix<Cfg>(
              seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
              weightAdjusted,
              matATtilde);
        }

        // Calculate transposed T and Tinv instead
        seissol::model::getFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, matT, matTinv);

        // Scale with |S_side|/|J| and multiply with -1 as the flux matrices
        // must be subtracted.
        const double fluxScale = -2.0 * surface / (6.0 * volume);

        const auto wavespeedLocal = materialLocal.getMaxWaveSpeed();
        const auto wavespeedNeighbor = material[cell].neighbor[side]->getMaxWaveSpeed();
        const auto wavespeed = std::max(wavespeedLocal, wavespeedNeighbor);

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
            rusanovPlusView(i, i) = wavespeed * 0.5;
          }
          if (rusanovMinusView.isInRange(i, i)) {
            rusanovMinusView(i, i) = -wavespeed * 0.5;
          }
        }

        const auto enforceGodunovBc =
            boundaryProperties(cellInformation[cell].faceTypes[side]).enforcesGodunovFlux;

        const auto enforceGodunovEa = isAtElasticAcousticInterface(material[cell], side);

        // a weight-adjusted cell weighs no penalty with the material at its faces, see
        // fluxScalarsOfNode
        const auto enforceGodunov =
            enforceGodunovBc || enforceGodunovEa || interfaceState || weightAdjusted;

        const auto flux = enforceGodunov ? parameters::NumericalFlux::Godunov : fluxDefault;

        if constexpr (NodalFlux<Cfg>) {
          // the operator at the points of the face, from the material of both cells there; the
          // rotation is the face's own and the same for both sides, so it is kept once -- once per
          // point, where the face may be curved, and so is the scale
          std::array<double, FluxFaceNodes<Cfg>> nodeScale{};
          if constexpr (Curvilinear<Cfg>) {
            CurvedCell<Cfg>::setFace(*curvedTransform,
                                     *seissol::geometry::faceTransformOf(meshId, side, meshReader),
                                     weightAdjusted,
                                     localIntegration[cell].faceRotation[side],
                                     nodeScale);
          } else {
            CurvedCell<Cfg>::setConstantRotation(matTData,
                                                 localIntegration[cell].faceRotation[side]);
            nodeScale.fill(fluxScale);
          }

          using FaceMaterialT = FaceSamplesOf<Cfg>::MaterialT;
          const auto* ownSamples =
              faceSamples.atFace<Cfg>(StoragePosition(layer.id(), cell, 0), side);
          std::array<FaceMaterialT, FluxFaceNodes<Cfg>> ownAtFace{};
          std::array<FaceMaterialT, FluxFaceNodes<Cfg>> neighborAtFace{};
          if (isInternalFaceType(cellInformation[cell].faceTypes[side])) {
            const auto neighborPosition = secondaryInformation[cell].faceNeighbors[side];
            const auto neighborConfig = cellInformation[cell].neighborConfigIds[side];
            if (neighborConfig == configIdOf<Cfg>()) {
              faceMaterials<Cfg>(
                  ownSamples,
                  faceSamples.atFace<Cfg>(neighborPosition,
                                          cellInformation[cell].faceRelations[side][0]),
                  cellInformation[cell].faceRelations[side][1],
                  ownAtFace,
                  neighborAtFace);
            } else {
              // a neighbor in another variant of the configuration (see OperatorVariant): at the
              // points of the face, its samples where it has them, else its one material
              faceMaterials<Cfg>(ownSamples, ownSamples, 0, ownAtFace, neighborAtFace);
              dispatchConfig(neighborConfig, [&](auto neighborCfg) {
                using NeighborCfg = decltype(neighborCfg);
                if constexpr (!std::is_same_v<model::MaterialOf<NeighborCfg>, FaceMaterialT>) {
                  logError() << "A face between a cell of a companion configuration (whose "
                                "material varies inside it, or which is curved) and a cell of "
                                "another medium is not supported yet:"
                             << configName(configValue(configIdOf<Cfg>())).c_str() << "and"
                             << configName(configValue(neighborConfig)).c_str();
                } else if constexpr (NodalFlux<NeighborCfg>) {
                  std::array<FaceMaterialT, FluxFaceNodes<Cfg>> unused{};
                  faceMaterials<NeighborCfg>(
                      ownSamples,
                      faceSamples.atFace<NeighborCfg>(neighborPosition,
                                                      cellInformation[cell].faceRelations[side][0]),
                      cellInformation[cell].faceRelations[side][1],
                      unused,
                      neighborAtFace);
                } else {
                  neighborAtFace.fill(
                      ltsStorage.lookup<LTS::MaterialData>(NeighborCfg(), neighborPosition));
                }
              });
            }
          } else {
            // a boundary face has no neighbor; the matrix form takes the cell's own material for
            // both sides and so does this
            faceMaterials<Cfg>(ownSamples, ownSamples, 0, ownAtFace, neighborAtFace);
            neighborAtFace = ownAtFace;
          }

          for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
            std::array<double, FluxCoefficientCount<Cfg>> plus{};
            std::array<double, FluxCoefficientCount<Cfg>> minus{};
            fluxScalarsOfNode<Cfg>(ownAtFace[node],
                                   neighborAtFace[node],
                                   cellInformation[cell].faceTypes[side],
                                   flux,
                                   nodeScale[node],
                                   plus,
                                   minus,
                                   weightAdjusted);
            std::array<double, FluxCoefficientCount<Cfg>> scalars{};
            correctorScalars(cellInformation[cell].faceTypes[side], plus, minus, scalars);
            for (std::size_t c = 0; c < FluxCoefficientCount<Cfg>; ++c) {
              localIntegration[cell].fluxCoefficients[side][c][node] = scalars[c];
            }
            if constexpr (Curvilinear<Cfg>) {
              // what the momentum rows of a curved cell take back of the flux the corrector
              // subtracts at this point (see kernels::CurvedSplit)
              CurvedCell<Cfg>::setOwnTraction(ownAtFace[node],
                                              nodeScale[node],
                                              node,
                                              localIntegration[cell].ownTractionCoefficients[side]);
            }
          }
        }

        // The state the local flux applies: the Riemann problem's, or the central flux of the
        // Rusanov form, in the form the corrector takes (toCorrectorForm): the corrector applies
        // the flux of the face less the normal flux of the cell's own trace, as the volume term is
        // in the strong form. A fault face has no Riemann problem of its own here, since the fault
        // supplies its flux; what is left there is that subtraction alone.
        const bool dynamicRupture =
            cellInformation[cell].faceTypes[side] == FaceType::DynamicRupture;
        real localStateData[tensor::QgodLocal<Cfg>::size()]{};
        if (!dynamicRupture) {
          std::copy_n(flux == parameters::NumericalFlux::Rusanov ? centralFluxData : qGodLocalData,
                      tensor::QgodLocal<Cfg>::size(),
                      localStateData);
        }
        auto localState = init::QgodLocal<Cfg>::view::create(localStateData);
        toCorrectorForm<Cfg>(localState);

        runtime::kernel::computeFluxSolverLocal localKrnl;
        localKrnl.fluxScale = fluxScale;
        localKrnl.AplusT =
            runtime::init::AplusT::view(Variant, localIntegration[cell].nApNm1[side]);
        localKrnl.QgodLocal = runtime::init::QgodLocal::view(Variant, localStateData);
        localKrnl.QcorrLocal = runtime::init::QcorrLocal::view(
            Variant,
            flux == parameters::NumericalFlux::Rusanov && !dynamicRupture ? rusanovPlusData
                                                                          : rusanovPlusNull);
        localKrnl.T = runtime::init::T::view(Variant, matTData);
        localKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        localKrnl.star(0) = runtime::init::star::view(Variant, 0, matATtildeData);
        localKrnl.execute(Variant);

        runtime::kernel::computeFluxSolverNeighbor neighKrnl;
        neighKrnl.fluxScale = fluxScale;
        neighKrnl.AminusT =
            runtime::init::AminusT::view(Variant, neighboringIntegration[cell].nAmNm1[side]);
        if (flux == parameters::NumericalFlux::Rusanov) {
          neighKrnl.QgodNeighbor = runtime::init::QgodNeighbor::view(Variant, centralFluxData);
          neighKrnl.QcorrNeighbor = runtime::init::QcorrNeighbor::view(Variant, rusanovMinusData);
        } else {
          neighKrnl.QgodNeighbor = runtime::init::QgodNeighbor::view(Variant, qGodNeighborData);
          neighKrnl.QcorrNeighbor = runtime::init::QcorrNeighbor::view(Variant, rusanovMinusNull);
        }
        neighKrnl.T = runtime::init::T::view(Variant, matTData);
        neighKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        neighKrnl.star(0) = runtime::init::star::view(Variant, 0, matATtildeData);
        if (boundaryProperties(cellInformation[cell].faceTypes[side]).usesFaceAlignedGhostState) {
          // the identity, in the layout it has as a tensor of its own
          neighKrnl.Tinv = runtime::init::identityT::view(Variant, init::identityT<Cfg>::Values);
        }
        if (hasExteriorOperator(cellInformation[cell].faceTypes[side])) {
          neighKrnl.execute(Variant);
        } else {
          std::fill_n(
              neighboringIntegration[cell].nAmNm1[side], tensor::AminusT<Cfg>::size(), real{0});
        }

        // where the corrector reads the scalars of the face for the cell's own side, the local flux
        // solver of a face whose condition folds into it keeps what the fold adds alone, which the
        // local integral applies apart (appliesFoldApart)
        if (appliesFoldApart<Cfg>(cellInformation[cell].faceTypes[side])) {
          std::fill_n(localIntegration[cell].nApNm1[side], tensor::AplusT<Cfg>::size(), real{0});
        }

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
          if (dirichletFaces == nullptr) {
            logError() << "A Dirichlet face needs the data of its condition, which this setup of "
                          "the cells does not have.";
          }
          foldKrnl.dirichletMap = runtime::init::dirichletMap::view(
              Variant, dirichletFaces[boundarySlots[cell][side]].dirichletMap);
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

} // namespace

void initializeCellLocalMatrices(const seissol::geometry::MeshReader& meshReader,
                                 LTS::Storage& ltsStorage,
                                 Boundary::Storages* boundaryStorages,
                                 const ClusterLayout& clusterLayout,
                                 const parameters::WavePropagationParameters& parameters,
                                 const FaceSamples& faceSamples) {
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::Material>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::LocalIntegration>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::NeighboringIntegration>().mask);

  if (!AnyCurvilinear && meshReader.geometryOrder() > 1) {
    logError() << "The mesh has curved cells, but this build treats every cell as straight-sided. "
                  "A build with CURVILINEAR=ON takes them as they are.";
  }

  for (auto& layer : ltsStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (Curvilinear<Cfg>) {
        if (meshReader.geometryOrder() > 1) {
          // What a face of a cell that computes curved cells supports is what its flux carries at
          // its nodes, or a fault at its points. The boundary conditions that state a ghost cell
          // apply it with the one matrix per face, which is a straight face's.
          const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
          for (std::size_t cell = 0; cell < layer.size(); ++cell) {
            const auto& element = meshReader.getElements()[secondaryInformation[cell].meshId];
            for (const auto faceType : element.boundaries) {
              if (faceType != FaceType::Regular && faceType != FaceType::FreeSurface &&
                  faceType != FaceType::Outflow && faceType != FaceType::DynamicRupture) {
                logError() << "A curved cell supports regular, free-surface, outflow and fault "
                              "faces so far, but has a face of the type"
                           << std::string(faceTypeName(faceType)) << ".";
              }
            }
          }
        }
      }
      initializeCellLocalMatricesOfLayer<Cfg>(
          layer, meshReader, ltsStorage, boundaryStorages, clusterLayout, parameters, faceSamples);
    });
  }
}

} // namespace seissol::initializer
