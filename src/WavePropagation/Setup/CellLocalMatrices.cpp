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
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "GeneratedCode/init.h"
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
#include "WavePropagation/Setup/FluxNumbers.h"
#include "WavePropagation/Setup/FluxStates.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/WavePropagationParameters.h"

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

/// Whether the cells of the configuration `config` take their flux in the interface variables. (A
/// lambda for it within the loop over the cells ends NVHPC 24.9 with an internal error.)
bool hasInterfaceFlux(ConfigId config) {
  return dispatchConfig(config, [](auto cfg) { return InterfaceFlux<decltype(cfg)>; });
}

/// The material of the neighbor at `position`, a cell of the configuration `NeighborCfg`, at the
/// points of a face of a cell of the companion `Cfg`: its samples there, `faceSamples`, where its
/// material may vary inside it, else its one material. `relation` is the neighbor's side of the
/// face and how the two sides are turned against each other (CellLocalInformation::faceRelations).
template <typename Cfg, typename NeighborCfg>
auto neighborAtFace(const FaceSamples& faceSamples,
                    LTS::Storage& ltsStorage,
                    const StoragePosition& position,
                    const std::array<std::uint8_t, 2>& relation)
    -> std::array<model::MaterialOf<NeighborCfg>, FluxFaceNodes<Cfg>> {
  if constexpr (NodalMaterial<NeighborCfg>) {
    return faceSamples.ofNeighbor<Cfg, NeighborCfg>(position, relation);
  } else {
    std::array<model::MaterialOf<NeighborCfg>, FluxFaceNodes<Cfg>> materials{};
    materials.fill(ltsStorage.lookup<LTS::MaterialData>(NeighborCfg(), position));
    return materials;
  }
}

/// The scalars of the flux of the face `side` of a cell of a companion that takes them (NodalFlux)
/// at the points of the face, from the material of both cells there; into `local`.
template <typename Cfg>
void setFaceScalars(const std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>>& own,
                    const std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>>& neighbor,
                    FaceType faceType,
                    const parameters::FluxSetting& setting,
                    double fluxScale,
                    bool weightAdjusted,
                    std::size_t side,
                    LocalIntegrationData<Cfg>& local) {
  for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
    std::array<double, FluxCoefficientCount<Cfg>> plus{};
    std::array<double, FluxCoefficientCount<Cfg>> minus{};
    fluxScalarsOfNode<Cfg>(
        own[node], neighbor[node], faceType, setting, fluxScale, plus, minus, weightAdjusted);
    std::array<double, FluxCoefficientCount<Cfg>> scalars{};
    correctorScalars(faceType, plus, minus, scalars);
    for (std::size_t c = 0; c < FluxCoefficientCount<Cfg>; ++c) {
      local.fluxCoefficients[side][c][node] = scalars[c];
    }
  }
}

/// Where the faces that take the flux of a rule of the face map (of the parameter file without one)
/// are counted, those near the fault and the others apart.
std::size_t faceCountSlot(const std::optional<std::size_t>& rule, bool nearFault) {
  const std::size_t source = rule.has_value() ? *rule + 1 : 0;
  return 2 * source + (nearFault ? 1 : 0);
}

/// The star matrices and flux solvers of the cells of a layer of the configuration `Cfg`; where the
/// faces carry their flux at their points (NodalMaterial), from the material there, `faceSamples`.
/// Counts the regular faces by their flux in `faceCounts` (see faceCountSlot(); the last entry is
/// for those that keep the Godunov flux whatever the parameters ask for).
template <typename Cfg>
void initializeCellLocalMatricesOfLayer(LTS::Layer& layer,
                                        const seissol::geometry::MeshReader& meshReader,
                                        LTS::Storage& ltsStorage,
                                        Boundary::Storages* boundaryStorages,
                                        const ClusterLayout& clusterLayout,
                                        const parameters::WavePropagationParameters& parameters,
                                        const FaceSamples& faceSamples,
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
  // the maps of the Dirichlet faces, which the flux solvers absorb
  const auto* boundarySlots = layer.var<LTS::BoundarySlots>();
  const DirichletFace<Cfg>* dirichletFaces =
      boundaryStorages != nullptr
          ? Boundary::facesOfLayer<Cfg>(*boundaryStorages, layer.id(), AllocationPlace::Host)
                .dirichlet
          : nullptr;

#pragma omp parallel
  {
    real matATtildeData[tensor::star<Cfg>::size(0)]{};
    // matAT with elastic parameters in local coordinate system, used for flux kernel
    auto matATtilde = init::star<Cfg>::template view<0>::create(matATtildeData);

    real matTData[seissol::tensor::T<Cfg>::size()]{};
    real matTinvData[seissol::tensor::Tinv<Cfg>::size()]{};
    auto matT = init::T<Cfg>::view::create(matTData);
    auto matTinv = init::Tinv<Cfg>::view::create(matTinvData);

    real qGodLocalData[tensor::QgodLocal<Cfg>::size()]{};
    real qGodNeighborData[tensor::QgodNeighbor<Cfg>::size()]{};
    auto qGodLocal = init::QgodLocal<Cfg>::view::create(qGodLocalData);
    auto qGodNeighbor = init::QgodNeighbor<Cfg>::view::create(qGodNeighborData);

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
          CurvedCell<Cfg>::setJacobian(*curvedTransform, localIntegration[cell].jacobian);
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
      } else {
        // (a factored star has one star matrix, so these are formed where there are three)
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
      // the faces of the cell with a second matrix, for its own trace (splitGodunovStates)
      std::uint8_t ownTraceFluxes = 0;
      std::array<CoordinateT, Cell::NumFaces> faceNormals{};

      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        CoordinateT normal{};
        CoordinateT tangent1{};
        CoordinateT tangent2{};
        MeshTools::normalAndTangents(elements[meshId], side, vertices, normal, tangent1, tangent2);
        const double surface = MeshTools::surface(normal);
        MeshTools::normalize(normal, normal);
        MeshTools::normalize(tangent1, tangent1);
        MeshTools::normalize(tangent2, tangent2);
        faceNormals[side] = normal;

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
        // whether a skin lies between the two cells, both poroelastic
        // (and thus a constant for any other material)
        // NOLINTNEXTLINE(misc-const-correctness)
        bool skin = false;
        dispatchConfig(neighborConfig, [&](auto neighborCfg) {
          using NeighborCfg = decltype(neighborCfg);
          using MaterialT = model::MaterialOf<Cfg>;
          using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
          if constexpr (FaultHandsTraction<Cfg>) {
            if (faceType == FaceType::DynamicRupture) {
              // the side of a fault is a free surface under the traction that the fault hands it
              // as the trace of a neighbor, whatever the medium on the other side (and a free
              // surface leaves the state of a neighbor undefined)
              seissol::model::getFaceGodunovState(nLocalData,
                                                  materialLocal,
                                                  materialLocal,
                                                  FaceType::FreeSurface,
                                                  qGodLocal,
                                                  qGodNeighbor);
              qGodNeighbor.setZero();
              return;
            }
          }
          const auto& neighborMaterial =
              dynamic_cast<const NeighborMaterialT&>(*material[cell].neighbor[side]);
          const auto conductance = seissol::model::seriesConductance(
              model::sideConductance(materialLocal, regionBoundary),
              model::sideConductance(neighborMaterial, regionBoundary));
          if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg>) {
            if (faceType == FaceType::Regular) {
              // a face of a companion with a corrector of its own, set up below; none of the
              // matrices here
              qGodLocal.setZero();
              qGodNeighbor.setZero();
              interfaceState = true;
              return;
            }
          }
          if constexpr (!model::SameFamily<MaterialT, NeighborMaterialT>) {
            if (faceType == FaceType::DynamicRupture) {
              // the fault supplies the flux, whatever the medium on its other side
              qGodLocal.setZero();
              qGodNeighbor.setZero();
              return;
            }
            if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg> &&
                          !kernels::CoupledCorrectors<Cfg>) {
              if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
                // the coupling matrix of the face, with which the trace of the neighbor is
                // converted, makes it one of the family of the cell: the Godunov states of both
                // sides add up to the identity as at a face within the family
                const auto rotatedLocal =
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal);
                const auto godunov = seissol::model::coupledGodunov(
                    rotatedLocal,
                    seissol::model::getRotatedMaterialCoefficients(nLocalData, neighborMaterial),
                    conductance);
                const Eigen::MatrixXd ofNeighbor =
                    Eigen::MatrixXd::Identity(godunov.local.rows(), godunov.local.cols()) -
                    godunov.local;
                setTransposed(qGodLocal, godunov.local);
                setTransposed(qGodNeighbor, ofNeighbor);

                const auto map = seissol::model::coupledNeighborMap<NeighborMaterialT>(
                    rotatedLocal, godunov, normal, tangent1, tangent2);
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
                       << "in different configurations is neither a regular nor a fault face.";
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
                skin = true;
                return;
              }
            }
            seissol::model::getFaceGodunovState(
                nLocalData, materialLocal, neighborMaterial, faceType, qGodLocal, qGodNeighbor);
          }
        });
        liftedCoefficientMatrix<Cfg>(
            seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
            weightAdjusted,
            matATtilde);

        // Calculate transposed T and Tinv instead
        seissol::model::getFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, matT, matTinv);

        // Scale with |S_side|/|J| and multiply with -1 as the flux matrices
        // must be subtracted. The weight of a cell that may be curved has the |J| (see CurvedCell).
        const double fluxScale = -2.0 * surface / (Curvilinear<Cfg> ? 1.0 : 6.0 * volume);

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
        const bool dynamicRupture =
            cellInformation[cell].faceTypes[side] == FaceType::DynamicRupture;

        // the flux of a regular face: the one of the first rule of the face map that selects it
        // by its tag and the mesh groups on both sides, else the one of the parameter file; both
        // cells of the face see the same tag and groups, and take the same flux
        std::optional<std::size_t> rule;
        // the forms of the flux that the cells of the face take, of either side
        bool weightAdjustedFace = weightAdjusted;
        bool interfaceFluxFace = InterfaceFlux<Cfg>;
        if (regular) {
          const auto& neighbor = secondaryInformation[cell].faceNeighbors[side];
          rule = parameters.fluxRuleOf(static_cast<std::uint32_t>(elements[meshId].faultTags[side]),
                                       secondaryInformation[cell].group,
                                       ltsStorage.lookup<LTS::SecondaryInformation>(neighbor).group,
                                       nearFault);
          weightAdjustedFace |= ltsStorage.lookup<LTS::CellInformation>(neighbor).weightAdjusted;
          interfaceFluxFace |= hasInterfaceFlux(neighborConfig);
        }
        const auto& requested = parameters.fluxOfRule(rule, nearFault);

        const auto enforceGodunovBc =
            boundaryProperties(cellInformation[cell].faceTypes[side]).enforcesGodunovFlux;

        const auto enforceGodunovEa = isAtElasticAcousticInterface(material[cell], side);

        // a weight-adjusted cell weighs no damping of the Rusanov flux with the material at its
        // faces, see fluxScalarsOfNode, and the flux in the interface variables is the Godunov flux
        // (InterfaceFace); the cell on the other side then takes the same flux as well
        const auto enforceGodunovWeight =
            (weightAdjustedFace && requested.rusanovFactor() != 0.0) ||
            (interfaceFluxFace && requested != parameters::FluxSetting{});

        const auto enforceGodunov =
            enforceGodunovBc || enforceGodunovEa || interfaceState || enforceGodunovWeight;

        if (regular) {
          const auto& neighborInformation = ltsStorage.lookup<LTS::SecondaryInformation>(
              secondaryInformation[cell].faceNeighbors[side]);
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
        // the states of this flux; a face that enforces the Godunov flux keeps it whole, and so
        // does a fault face, or it has none of its own (see below)
        const auto setting =
            enforceGodunov || dynamicRupture ? parameters::FluxSetting{} : requested;

        // the damping of the Rusanov flux
        real rusanovPlusData[tensor::QcorrLocal<Cfg>::size()]{};
        real rusanovMinusData[tensor::QcorrNeighbor<Cfg>::size()]{};
        auto rusanovPlusView = init::QcorrLocal<Cfg>::view::create(rusanovPlusData);
        auto rusanovMinusView = init::QcorrNeighbor<Cfg>::view::create(rusanovMinusData);
        const double rusanovFactor = setting.rusanovFactor();
        toFluxStates<Cfg>(setting, qGodLocal, qGodNeighbor);
        // the diagonal ends where the stored block does: with the memory variables among the
        // unknowns, these matrices keep only the rows of the quantities of the Riemann problem
        const double damping = wavespeed * 0.5 * rusanovFactor;
        for (std::size_t i = 0;
             i < std::min(tensor::QgodLocal<Cfg>::Shape[0], tensor::QgodLocal<Cfg>::Shape[1]);
             ++i) {
          if (rusanovPlusView.isInRange(i, i)) {
            rusanovPlusView(i, i) = damping;
          }
          if (rusanovMinusView.isInRange(i, i)) {
            rusanovMinusView(i, i) = -damping;
          }
        }

        if constexpr (NodalMaterial<Cfg>) {
          // the flux of the face at its points, from the material of both cells there
          using FaceFlux = InterfaceFace<Cfg>;
          auto& local = localIntegration[cell];
          typename FaceFlux::Normals normals{};
          if constexpr (Curvilinear<Cfg>) {
            normals = FaceFlux::curvedNormals(
                *seissol::geometry::faceTransformOf(meshId, side, meshReader));
          } else {
            // the outward normal: the flux of the matrices is subtracted
            normals = FaceFlux::straightNormals(normal, -fluxScale);
          }
          if constexpr (InterfaceFlux<Cfg>) {
            FaceFlux::setNormals(normals, &local.faceNormal[side][0][0]);
          } else {
            // the scalars are in the coordinates of the face
            std::copy_n(matTData, tensor::T<Cfg>::size(), local.faceRotation[side]);
          }

          std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>> ownAtFace{};
          std::copy_n(faceSamples.atFace<Cfg>(StoragePosition(layer.id(), cell, 0), side),
                      FluxFaceNodes<Cfg>,
                      ownAtFace.begin());

          if (faceType != FaceType::Regular) {
            // no neighbor, or a fault, which supplies the flux
            if (takesOneMaterial<Cfg>(faceType)) {
              ownAtFace.fill(materialLocal);
            }
            if constexpr (InterfaceFlux<Cfg>) {
              FaceFlux::setBoundary(normals,
                                    ownAtFace,
                                    faceType,
                                    local.interfaceFlux[side],
                                    InterfaceSkin<Cfg> ? &local.interfaceSkin[side][0] : nullptr);
            } else {
              setFaceScalars<Cfg>(
                  ownAtFace, ownAtFace, faceType, setting, fluxScale, weightAdjusted, side, local);
            }
          } else {
            dispatchConfig(neighborConfig, [&](auto neighborCfg) {
              using NeighborCfg = decltype(neighborCfg);
              using MaterialT = model::MaterialOf<Cfg>;
              using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
              const auto neighborMaterials =
                  neighborAtFace<Cfg, NeighborCfg>(faceSamples,
                                                   ltsStorage,
                                                   secondaryInformation[cell].faceNeighbors[side],
                                                   cellInformation[cell].faceRelations[side]);
              // what lies between the two cells is a property of their regions of the mesh
              [[maybe_unused]] const auto conductance = model::seriesConductance(
                  model::sideConductance(materialLocal, regionBoundary),
                  model::sideConductance(
                      dynamic_cast<const NeighborMaterialT&>(*material[cell].neighbor[side]),
                      regionBoundary));
              if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg>) {
                assert(coupling[cell][side] != nullptr && weightAdjusted);
                FaceFlux::template setCoupled<NeighborCfg>(
                    normals, ownAtFace, neighborMaterials, conductance, coupling[cell][side]);
              } else if constexpr (Cfg::NumSimulations != NeighborCfg::NumSimulations ||
                                   !model::SameFamily<MaterialT, NeighborMaterialT>) {
                // (all configurations of a run fuse the same number of simulations)
                logError() << "The face between the materials" << MaterialT::Text << "and"
                           << NeighborMaterialT::Text << "has no corrector in this build.";
              } else if constexpr (InterfaceFlux<Cfg>) {
                FaceFlux::setRegular(normals,
                                     ownAtFace,
                                     neighborMaterials,
                                     conductance,
                                     local.interfaceFlux[side],
                                     InterfaceSkin<Cfg> ? &local.interfaceSkin[side][0] : nullptr);
              } else {
                std::array<MaterialT, FluxFaceNodes<Cfg>> neighborOfMedium{};
                for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
                  neighborOfMedium[node] =
                      model::asMediumOf(ownAtFace[node], neighborMaterials[node]);
                }
                setFaceScalars<Cfg>(ownAtFace,
                                    neighborOfMedium,
                                    faceType,
                                    setting,
                                    fluxScale,
                                    weightAdjusted,
                                    side,
                                    local);
              }
            });
          }
        }

        // The state the local flux applies: the one of the flux of the face, in the form the
        // corrector takes (toCorrectorForm): the corrector applies the flux of the face less the
        // normal flux of the cell's own trace, as the volume term is in the strong form. Where the
        // fault lifts the flux of a fault face itself, the face has no Riemann problem of its own
        // here; what is left there is that subtraction alone.
        real localStateData[tensor::QgodLocal<Cfg>::size()]{};
        if (!dynamicRupture || FaultHandsTraction<Cfg>) {
          std::copy_n(qGodLocalData, tensor::QgodLocal<Cfg>::size(), localStateData);
        }
        auto localState = init::QgodLocal<Cfg>::view::create(localStateData);
        toCorrectorForm<Cfg>(localState);

        if constexpr (!NodalMaterial<Cfg>) {
          // at a skin, the flux is not the one of the jump of the two traces: the trace of the cell
          // gets a matrix of its own, in the place of the one for the side of the neighbor (a
          // companion keeps that part at the points of the face, see InterfaceSkin)
          if (skin) {
            splitGodunovStates<Cfg>(localStateData, qGodNeighborData);
            ownTraceFluxes = static_cast<std::uint8_t>(ownTraceFluxes | (1U << side));
          }
        }

        runtime::kernel::computeFluxSolverLocal localKrnl;
        localKrnl.fluxScale = fluxScale;
        localKrnl.AplusT =
            runtime::init::AplusT::view(Variant, localIntegration[cell].nApNm1[side]);
        localKrnl.QgodLocal = runtime::init::QgodLocal::view(Variant, localStateData);
        localKrnl.QcorrLocal = runtime::init::QcorrLocal::view(Variant, rusanovPlusData);
        localKrnl.T = runtime::init::T::view(Variant, matTData);
        localKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        localKrnl.star(0) = runtime::init::star::view(Variant, 0, matATtildeData);
        localKrnl.execute(Variant);

        runtime::kernel::computeFluxSolverNeighbor neighKrnl;
        neighKrnl.fluxScale = fluxScale;
        neighKrnl.AminusT =
            runtime::init::AminusT::view(Variant, neighboringIntegration[cell].nAmNm1[side]);
        neighKrnl.QgodNeighbor = runtime::init::QgodNeighbor::view(Variant, qGodNeighborData);
        neighKrnl.QcorrNeighbor = runtime::init::QcorrNeighbor::view(Variant, rusanovMinusData);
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

        // where the corrector reads what the face carries at its points for the cell's own side,
        // the local flux solver of a face whose condition folds into it keeps what the fold adds
        // alone, which the local integral applies apart (appliesFoldApart)
        if (appliesFoldApart<Cfg>(cellInformation[cell].faceTypes[side])) {
          std::fill_n(localIntegration[cell].nApNm1[side], tensor::AplusT<Cfg>::size(), real{0});
        }

        // Where the cell may be curved, no condition folds into a matrix per face
        // (LocalBoundary::applyToCurvedFace).
        if (!Curvilinear<Cfg> && cellInformation[cell].faceTypes[side] == FaceType::Dirichlet) {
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

        if (!Curvilinear<Cfg> &&
            cellInformation[cell].faceTypes[side] == FaceType::FreeSurfaceGravity) {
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

      cellInformation[cell].ownTraceFluxes = ownTraceFluxes;
      if constexpr (FactoredFlux<Cfg>) {
        cellInformation[cell].factoredFlux =
            FluxNumbers<Cfg>::set(faceNormals, materialLocal, localIntegration[cell]);
      }

      seissol::model::initializeSpecificLocalData<Cfg>(
          materialLocal, timeStepWidth, &localIntegration[cell].specific);

      seissol::model::initializeSpecificNeighborData<Cfg>(materialLocal,
                                                          &neighboringIntegration[cell].specific);
    }
  }
}

/// The numbers of the regular faces of the run by their flux, in the log.
void logFluxes(const parameters::WavePropagationParameters& parameters,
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
    const auto& setting = parameters.fluxOfRule(rule, nearFault);
    const auto source = rule.has_value() ? parameters.fluxRules[rule.value()].name
                                         : std::string("the parameter file");
    const auto line = std::to_string(faceCounts[slot]) +
                      (nearFault ? " near the fault: " : " away from the fault: ") +
                      setting.describe() + " (" + source + ")";
    logInfo() << line.c_str();
  }
  if (faceCounts.back() != 0) {
    const auto line = std::to_string(faceCounts.back()) +
                      " keep the Godunov flux (between materials of different families, at "
                      "hydraulic skins, at weight-adjusted cells)";
    logInfo() << line.c_str();
  }
}

/// How many cells have the numbers of the waves at their faces, for the kernels of a device that
/// take the flux from them (FactoredFlux), in the log of a build with such kernels.
void logFluxNumbers(LTS::Storage& ltsStorage) {
  std::vector<std::size_t> counts(2);
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      if constexpr (FactoredFlux<decltype(cfg)>) {
        const auto* cells = layer.var<LTS::CellInformation>();
        counts[0] += std::count_if(
            cells, cells + layer.size(), [](const auto& cell) { return cell.factoredFlux; });
        counts[1] += layer.size();
      }
    });
  }
  seissol::Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  if (counts[1] != 0) {
    logInfo() << "The flux from the numbers of the waves at the faces:" << counts[0] << "of"
              << counts[1] << "cells have them. The others take their flux matrices.";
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

  // the regular faces by their flux: by the parameter file (away from the fault, near it), by each
  // rule of the face map (alike), and those that keep the Godunov flux whatever these ask for
  std::vector<std::size_t> faceCounts(2 * (parameters.fluxRules.size() + 1) + 1, 0);
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      initializeCellLocalMatricesOfLayer<Cfg>(layer,
                                              meshReader,
                                              ltsStorage,
                                              boundaryStorages,
                                              clusterLayout,
                                              parameters,
                                              faceSamples,
                                              faceCounts);
    });
  }
  logFluxes(parameters, faceCounts);
  logFluxNumbers(ltsStorage);
}

} // namespace seissol::initializer
