// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "CellLocalMatrices.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/operatorlayout.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/BackgroundTrace.h"
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Setup/FluxStates.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/NonLinearCK/FaceMirror.h"
#include "WavePropagation/Solver/Solver.h"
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
#include <mpi.h>
#include <optional>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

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

/// The material of the cell at `position`, a cell of the configuration `Cfg` with the one material
/// `material`, at the points of its face `side`: its samples there, `faceSamples`, where its
/// material may vary inside it, else that one.
template <typename Cfg>
auto ownMaterialAtFace(const FaceSamples& faceSamples,
                       const model::MaterialOf<Cfg>& material,
                       const StoragePosition& position,
                       std::size_t side) -> std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>> {
  std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>> materials{};
  if constexpr (NodalMaterial<Cfg>) {
    std::copy_n(faceSamples.atFace<Cfg>(position, side), FluxFaceNodes<Cfg>, materials.begin());
  } else {
    materials.fill(material);
  }
  return materials;
}

/// Whether the cells of the configuration `config` take their flux in the interface variables. (A
/// lambda for it within the loop over the cells ends NVHPC 24.9 with an internal error.)
bool hasInterfaceFlux(ConfigId config) {
  return dispatchConfig(config, [](auto cfg) { return InterfaceFlux<decltype(cfg)>; });
}

/// The material of the neighbor at `position`, a cell of the configuration `NeighborCfg`, at the
/// points of a face of a cell of the configuration `Cfg`: its samples there, `faceSamples`, where
/// its material may vary inside it, else its one material. `relation` is the neighbor's side of the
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

/// Sets up the corrector of its own that the face `side` of the cell at `position`, of the
/// configuration `Cfg`, takes towards the cell at `neighborPosition`, of the configuration
/// `NeighborCfg` (kernels::TakesCorrector), into `coupling`, what the face keeps of it
/// (LTS::Coupling): with the scaled outward normals `normals` at the points of the face and the
/// conductance `conductance` between the two cells. `relation` is the neighbor's side of the face
/// and how the two sides are turned against each other (CellLocalInformation::faceRelations).
template <typename Cfg, typename NeighborCfg>
void setCoupledFace(LTS::Storage& ltsStorage,
                    const FaceSamples& faceSamples,
                    const StoragePosition& position,
                    std::size_t side,
                    const StoragePosition& neighborPosition,
                    const std::array<std::uint8_t, 2>& relation,
                    const typename InterfaceFace<Cfg>::Normals& normals,
                    double conductance,
                    Real<Cfg>* coupling) {
  using FaceFlux = InterfaceFace<Cfg>;
  const auto& material = ltsStorage.lookup<LTS::MaterialData>(Cfg(), position);
  const auto own = ownMaterialAtFace<Cfg>(faceSamples, material, position, side);
  const auto neighbor =
      neighborAtFace<Cfg, NeighborCfg>(faceSamples, ltsStorage, neighborPosition, relation);

  // next to a damaged solid, on either side, the face takes its background stress off
  const auto background = [&]() -> typename FaceFlux::Background {
    if constexpr (model::CarriesBackgroundStress<model::MaterialOf<Cfg>>) {
      alignas(Alignment) Real<Cfg> trace[kernels::SolverOf<Cfg>::FaceTraceSize];
      backgroundTraceOf<Cfg>(ltsStorage, position, side, trace);
      return FaceFlux::template backgroundOf<Cfg>(trace, normals);
    } else if constexpr (model::CarriesBackgroundStress<model::MaterialOf<NeighborCfg>>) {
      alignas(Alignment) Real<NeighborCfg> trace[kernels::SolverOf<NeighborCfg>::FaceTraceSize];
      backgroundTraceOf<NeighborCfg>(ltsStorage, neighborPosition, relation[0], trace);
      return FaceFlux::template backgroundOf<NeighborCfg>(trace, normals);
    } else {
      return {};
    }
  }();

  FaceFlux::template setCoupled<NeighborCfg>(
      normals, own, neighbor, conductance, material.rho, background, coupling);
}

/// The mirror that the Dirichlet condition `dirichlet` of the face `face` of a damaged cell of the
/// configuration `Cfg` states. There is no other condition for such a cell, which folds that of a
/// face into the signs of what it transports.
template <typename Cfg>
model::FaceMirror mirrorOfDirichletFace(const DirichletFace<Cfg>& dirichlet,
                                        const geometry::FaceTransform& face) {
  const auto mirror = model::mirrorOf<Cfg>(dirichlet.dirichletMap, dirichlet.dirichletOffset);
  // the tangents of a curved face turn from point to point
  if (!mirror.has_value() || (MayBeCurved<Cfg> && mirror->held[1] != mirror->held[2])) {
    const auto center = face.center();
    logError() << "The Dirichlet condition at the face around" << center(0) << center(1)
               << center(2)
               << "belongs to a damaged cell, which can only be held or move freely there: along "
                  "the normal and the tangents of the face, its map has to negate either the "
                  "velocity (v1; v2, v3 with frame: 1) or the strain between them and the normal "
                  "(eps_xx; eps_xy, eps_xz), and nothing else. A curved face treats its two "
                  "tangents alike.";
  }
  return mirror.value_or(model::FaceMirror{});
}

/// The mirror behind the face `face` of a damaged cell: a free surface leaves the solid free in all
/// directions, and a Dirichlet condition states it, the one at `slot` of those of the layer,
/// `dirichletFaces`. The faces of the other types have none.
template <typename Cfg>
std::optional<model::FaceMirror> mirrorOfFace(FaceType faceType,
                                              const geometry::FaceTransform& face,
                                              const DirichletFace<Cfg>* dirichletFaces,
                                              std::uint32_t slot) {
  if (faceType == FaceType::FreeSurface) {
    return model::FaceMirror{};
  }
  if (faceType != FaceType::Dirichlet) {
    return {};
  }
  if (dirichletFaces == nullptr) {
    logError() << "A Dirichlet face needs the data of its condition, which this setup of the cells "
                  "does not have.";
  }
  return mirrorOfDirichletFace<Cfg>(dirichletFaces[slot], face);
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
          MayBeCurved<Cfg> ? seissol::geometry::cellTransformOf(meshId, meshReader) : nullptr;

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
      } else if constexpr (starFromGeometry<Cfg>()) {
        // the operator of a cell whose material follows its state is assembled per step, from the
        // rows of the Jacobian that the cell keeps in place of its star matrices
        seissol::model::MaterialSetup<model::MaterialOf<Cfg>>::fillStarMatrices(
            materialLocal, gradXi, gradEta, gradZeta, localIntegration[cell].starMatrices);
        if constexpr (CurvedParameters<Cfg>) {
          // where it may be curved, its metric at the points its step evaluates the response at,
          // which its kernels apply there in place of the rows above
          seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>::
              initializeCurvedCell(*curvedTransform, &localIntegration[cell].specific);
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
          interfaceFluxFace |= hasInterfaceFlux(cellInformation[cell].neighborConfigIds[side]);
        }
        const auto& requested = parameters.fluxOfRule(rule, nearFault);

        // counts a regular face by its flux (see logFluxes), or as one that keeps the Godunov flux
        // whatever the run asks for: once, at the cell with the smaller global id, and not at the
        // duplicates of the cell in the copy layer, or at its copies which hold other simulations
        const auto countFace = [&](bool keepsGodunov) {
          if (!regular) {
            return;
          }
          const auto& neighborInformation = ltsStorage.lookup<LTS::SecondaryInformation>(
              secondaryInformation[cell].faceNeighbors[side]);
          if (secondaryInformation[cell].globalId < neighborInformation.globalId &&
              secondaryInformation[cell].duplicate == 0 && secondaryInformation[cell].copyId == 0) {
            const auto slot = keepsGodunov ? faceCounts.size() - 1 : faceCountSlot(rule, nearFault);
#pragma omp atomic
            ++faceCounts[slot];
          }
        };

        // A solver whose cells transport more than their state builds the pair of matrices of a
        // face from the flux of the face normal, as there is no Godunov state of what it
        // transports (SolverSetup::assembleTabulatedFaceFlux): the constant half into the local
        // flux solver, the dissipation of the two wave families into the neighboring one and into
        // the data of the solver, as much of either as the flux of the face has.
        if constexpr (kernels::FluxSolverFromTable<Cfg>) {
          using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
          const bool coupled = kernels::coupledFace<Cfg>(cellInformation[cell], side);
          countFace(coupled);
          if (coupled) {
            // A neighbor of another medium: the face takes a corrector of its own, with the Godunov
            // flux between the two materials, whatever the run asks for elsewhere, and reads none
            // of the matrices.
            dispatchConfig(cellInformation[cell].neighborConfigIds[side], [&](auto neighborCfg) {
              using NeighborCfg = decltype(neighborCfg);
              if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg>) {
                using FaceFlux = InterfaceFace<Cfg>;
                // the outward normal; the weight of a cell that may be curved has the |J|
                typename FaceFlux::Normals normals{};
                if constexpr (CurvedParameters<Cfg>) {
                  normals = FaceFlux::curvedNormals(
                      *seissol::geometry::faceTransformOf(meshId, side, meshReader));
                } else {
                  normals = FaceFlux::straightNormals(normal, 2.0 * surface / (6.0 * volume));
                }
                assert(coupling[cell][side] != nullptr);
                // (sealed, as a damaged solid has no pores, see model::sideConductance)
                setCoupledFace<Cfg, NeighborCfg>(ltsStorage,
                                                 faceSamples,
                                                 StoragePosition(layer.id(), cell, 0),
                                                 side,
                                                 secondaryInformation[cell].faceNeighbors[side],
                                                 cellInformation[cell].faceRelations[side],
                                                 normals,
                                                 0.0,
                                                 coupling[cell][side]);
              }
            });
            std::fill_n(localIntegration[cell].nApNm1[side], tensor::AplusT<Cfg>::size(), real{0});
            std::fill_n(
                neighboringIntegration[cell].nAmNm1[side], tensor::AminusT<Cfg>::size(), real{0});
            continue;
          }
          // A face at the boundary takes the Rusanov flux with the run, and the Godunov flux where
          // the run asks for any other: one with less damping would not hold its condition.
          const auto setting = regular || requested.flux == parameters::NumericalFlux::Rusanov
                                   ? requested
                                   : parameters::FluxSetting{};
          const auto mirror =
              mirrorOfFace<Cfg>(cellInformation[cell].faceTypes[side],
                                *geometry::faceTransformOf(meshId, side, meshReader),
                                dirichletFaces,
                                boundarySlots[cell][side]);
          Setup::assembleTabulatedFaceFlux(cellInformation[cell].faceTypes[side],
                                           side,
                                           surface,
                                           volume,
                                           normal,
                                           tangent1,
                                           tangent2,
                                           materialLocal,
                                           *material[cell].neighbor[side],
                                           mirror,
                                           localIntegration[cell].nApNm1[side],
                                           neighboringIntegration[cell].nAmNm1[side],
                                           neighboringIntegration[cell].specific.nAmNm1Shear[side],
                                           setting);
          if constexpr (CurvedParameters<Cfg>) {
            // where the cell may be curved, its corrector takes the flux of the face at the points
            // of the face, with its normal and its scale there (the pair above is not read)
            Setup::initializeCurvedFace(
                side,
                *seissol::geometry::faceTransformOf(meshId, side, meshReader),
                materialLocal,
                *material[cell].neighbor[side],
                mirror,
                setting,
                &localIntegration[cell].specific);
          }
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
        // whether a skin lies between the two cells, both poroelastic
        // (and thus a constant for any other material)
        // NOLINTNEXTLINE(misc-const-correctness)
        bool skin = false;
        dispatchConfig(neighborConfig, [&](auto neighborCfg) {
          using NeighborCfg = decltype(neighborCfg);
          using MaterialT = model::MaterialOf<Cfg>;
          using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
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
                if constexpr (model::CarriesBackgroundStress<NeighborMaterialT>) {
                  // the background stress that the damaged neighbor transports and the cell
                  // does not, in a row of its own, which the conversion takes off (its stress
                  // comes first in its canonical form, in Voigt order)
                  const auto background = neighborMaterial.transportedBackground();
                  for (Eigen::Index p = 0; p < map.cols(); ++p) {
                    double contribution = 0;
                    for (std::size_t j = 0; j < background.size(); ++j) {
                      contribution += background[j] * map(static_cast<Eigen::Index>(j), p);
                    }
                    couplingView(map.rows(), p) = static_cast<real>(-contribution);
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
        // Calculate transposed T and Tinv instead
        seissol::model::getFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, matT, matTinv);

        // Scale with |S_side|/|J| and multiply with -1 as the flux matrices
        // must be subtracted. The weight of a cell that may be curved has the |J| (see CurvedCell).
        const double fluxScale = -2.0 * surface / (Curvilinear<Cfg> ? 1.0 : 6.0 * volume);

        const auto wavespeedLocal = materialLocal.getMaxWaveSpeed();
        const auto wavespeedNeighbor = material[cell].neighbor[side]->getMaxWaveSpeed();
        const auto wavespeed = std::max(wavespeedLocal, wavespeedNeighbor);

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

        countFace(enforceGodunov);

        // the states of this flux; a face that enforces the Godunov flux keeps it whole, and a
        // fault face has none of its own (see below)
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

        if constexpr (NodalFlux<Cfg> || InterfaceFlux<Cfg>) {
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

          auto ownAtFace = ownMaterialAtFace<Cfg>(
              faceSamples, materialLocal, StoragePosition(layer.id(), cell, 0), side);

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
                setCoupledFace<Cfg, NeighborCfg>(ltsStorage,
                                                 faceSamples,
                                                 StoragePosition(layer.id(), cell, 0),
                                                 side,
                                                 secondaryInformation[cell].faceNeighbors[side],
                                                 cellInformation[cell].faceRelations[side],
                                                 normals,
                                                 conductance,
                                                 coupling[cell][side]);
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
        // normal flux of the cell's own trace, as the volume term is in the strong form. A fault
        // face has no Riemann problem of its own here, since the fault supplies its flux; what is
        // left there is that subtraction alone.
        real localStateData[tensor::QgodLocal<Cfg>::size()]{};
        if (!dynamicRupture) {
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

        // Where the cell may be curved, no condition folds into a matrix per face
        // (LocalBoundary::applyToCurvedFace).
        const real* dirichletMap = nullptr;
        if (!Curvilinear<Cfg> && faceType == FaceType::Dirichlet) {
          if (dirichletFaces == nullptr) {
            logError() << "A Dirichlet face needs the data of its condition, which this setup of "
                          "the cells does not have.";
          }
          dirichletMap = dirichletFaces[boundarySlots[cell][side]].dirichletMap;
        }

        // The pair of the face from these states, and what a condition of the face that is
        // constant over it folds into the pair. The setups of the linear solvers run its kernels
        // (GodunovFaceFluxSetup), which only their configurations have; a solver with a table of
        // its own for the pair does not get here (see above), and its star matrices are no
        // coefficient matrix to lift.
        if constexpr (!kernels::FluxSolverFromTable<Cfg>) {
          // the coefficient matrix of the face normal in the frame of the face, lifted
          real matATtildeData[tensor::star<Cfg>::size(0)]{};
          auto matATtilde = init::star<Cfg>::template view<0>::create(matATtildeData);
          liftedCoefficientMatrix<Cfg>(
              seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
              weightAdjusted,
              matATtilde);
          seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>::
              assembleGodunovFaceFlux(
                  faceType,
                  {.fluxScale = fluxScale,
                   .localState = localStateData,
                   .localCorrection = rusanovPlusData,
                   .neighborState = qGodNeighborData,
                   .neighborCorrection = rusanovMinusData,
                   .rotation = matTData,
                   .inverseRotation = matTinvData,
                   .star = matATtildeData,
                   .dirichletMap = dirichletMap,
                   .faceAlignedGhostState = boundaryProperties(faceType).usesFaceAlignedGhostState,
                   .exterior = hasExteriorOperator(faceType)},
                  localIntegration[cell].nApNm1[side],
                  neighboringIntegration[cell].nAmNm1[side]);
        }
      }

      cellInformation[cell].ownTraceFluxes = ownTraceFluxes;

      seissol::model::initializeSpecificLocalData<Cfg>(
          materialLocal, timeStepWidth, &localIntegration[cell].specific);
      if constexpr (NodalParameters<Cfg>) {
        // the material at the points the step evaluates the response at
        seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>::
            initializeNodalParameters(layer.var<LTS::NodalMaterialData>(Cfg())[cell],
                                      &localIntegration[cell].specific);
      }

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

  if (!AnyMayBeCurved && meshReader.geometryOrder() > 1) {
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
}

} // namespace seissol::initializer
