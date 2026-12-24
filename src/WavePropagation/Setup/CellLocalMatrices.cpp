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
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/MaterialOperators.h"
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
#include <string>
#include <utility>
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

/// Whether the medium of the configuration `Cfg` is a fluid: whether its traction on a face is a
/// scalar.
template <typename Cfg>
constexpr bool FluidConfig =
    model::roleKind(model::CanonicalQuantitiesOf<model::MaterialOf<Cfg>>::PrimaryGroups,
                    model::FaceRole::Traction) == model::QuantityKind::Scalar;

/// Whether the matrix of writeTraceConversion takes the normal of the face, as the one normal of
/// all of its points: where a fluid reads the normal traction of a solid.
template <typename Cfg, typename NeighborCfg>
constexpr bool TraceConversionTakesNormal = FluidConfig<Cfg> && !FluidConfig<NeighborCfg>;

/// Writes to `data` the matrix of a face with the normal `normal` with which a cell of the
/// configuration `Cfg` converts the canonical form of the family of a neighbor of the configuration
/// `NeighborCfg` into its own quantities, as the trace of a neighbor of its own medium
/// (kernels::CoupledIntoNeighborTrace): the stress of a solid into the stress, a fluid's pressure
/// into the normal stresses of a solid, the normal traction of a solid into the pressure of a
/// fluid; the velocity into the velocity. The pore pressure of a poroelastic solid stays behind, as
/// at the sealed face a solid without pores makes. Its filtration stops there, and its impedance
/// couples that to its normal traction (model::faceImpedance, model::interfaceGodunov): seen from a
/// solid without pores, its normal traction is the one plus Z_n4 times the filtration across the
/// face, which a normal stress Z_n4 (q n) n n^T more gives (model::equivalentFaceMaterial takes the
/// rest of its impedance). A damaged solid carries its background stress, which the cell does not:
/// a row more takes it off. The neighbor is given by its material at the points of the face,
/// `neighborSamples`; the matrix is one for the face, so it takes the mean of Z_n4 over them (a
/// damaged solid gives the one material of its cell).
template <typename Cfg, typename NeighborCfg, std::size_t SampleCount>
void writeTraceConversion(
    Real<Cfg>* data,
    const CoordinateT& normal,
    const std::array<model::MaterialOf<NeighborCfg>, SampleCount>& neighborSamples) {
  using Own = model::RiemannQuantitiesOf<model::MaterialOf<Cfg>>;
  using Neighbor = model::CanonicalQuantitiesOf<model::MaterialOf<NeighborCfg>>;
  constexpr auto OwnTraction = model::roleOffset(Own::PrimaryGroups, model::FaceRole::Traction);
  constexpr auto OwnVelocity = model::roleOffset(Own::PrimaryGroups, model::FaceRole::Velocity);
  constexpr auto NeighborTraction =
      model::roleOffset(Neighbor::PrimaryGroups, model::FaceRole::Traction);
  constexpr auto NeighborVelocity =
      model::roleOffset(Neighbor::PrimaryGroups, model::FaceRole::Velocity);
  constexpr bool OwnFluid = FluidConfig<Cfg>;
  constexpr bool NeighborFluid = FluidConfig<NeighborCfg>;

  auto view = couplingViewOf<Cfg, NeighborCfg>(data);
  view.setZero();
  // rows: the quantities of the neighbor; columns: those of the cell
  if constexpr (!OwnFluid && !NeighborFluid) {
    for (std::size_t i = 0; i < 6; ++i) {
      view(NeighborTraction + i, OwnTraction + i) = 1;
    }
  } else if constexpr (!OwnFluid && NeighborFluid) {
    for (std::size_t i = 0; i < 3; ++i) {
      view(NeighborTraction, OwnTraction + i) = 1;
    }
  } else if constexpr (OwnFluid && !NeighborFluid) {
    // the normal traction n.s.n, with the stress in Voigt order (xx, yy, zz, xy, yz, xz)
    const std::array<double, 6> weights{normal[0] * normal[0],
                                        normal[1] * normal[1],
                                        normal[2] * normal[2],
                                        2 * normal[0] * normal[1],
                                        2 * normal[1] * normal[2],
                                        2 * normal[0] * normal[2]};
    for (std::size_t i = 0; i < 6; ++i) {
      view(NeighborTraction + i, OwnTraction) = static_cast<Real<Cfg>>(weights[i]);
    }
  }
  for (std::size_t i = 0; i < 3; ++i) {
    view(NeighborVelocity + i, OwnVelocity + i) = 1;
  }
  if constexpr (!OwnFluid &&
                model::roleExtent(Neighbor::PrimaryGroups, model::FaceRole::ExtraVelocity) > 0) {
    constexpr auto NeighborFiltration =
        model::roleOffset(Neighbor::PrimaryGroups, model::FaceRole::ExtraVelocity);
    double filtrationImpedance = 0;
    for (const auto& sample : neighborSamples) {
      filtrationImpedance += model::faceImpedance(sample)(0, 3);
    }
    filtrationImpedance /= static_cast<double>(SampleCount);
    // n n^T in Voigt order (xx, yy, zz, xy, yz, xz)
    const std::array<double, 6> normalNormal{normal[0] * normal[0],
                                             normal[1] * normal[1],
                                             normal[2] * normal[2],
                                             normal[0] * normal[1],
                                             normal[1] * normal[2],
                                             normal[0] * normal[2]};
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t i = 0; i < 6; ++i) {
        view(NeighborFiltration + k, OwnTraction + i) =
            static_cast<Real<Cfg>>(filtrationImpedance * normal[k] * normalNormal[i]);
      }
    }
  }
  if constexpr (model::CarriesBackgroundStress<model::MaterialOf<NeighborCfg>>) {
    // the background stress the neighbor transports, in the last row, mapped as the stress of the
    // neighbor is (its stress comes first in its canonical form, in Voigt order), with the sign
    // that takes it off
    const auto background = neighborSamples[0].transportedBackground();
    const auto row = view.shape(0) - 1;
    for (std::size_t p = 0; p < view.shape(1); ++p) {
      double contribution = 0;
      for (std::size_t j = 0; j < background.size(); ++j) {
        contribution += background[j] * view(NeighborTraction + j, p);
      }
      view(row, p) = static_cast<Real<Cfg>>(-contribution);
    }
  }
}

/// The faces of damaged cells towards another medium at which the background stress the cell
/// transports varies inside it, and by how much (see countVaryingBackgrounds).
struct VaryingBackgrounds {
  std::size_t faces{0};
  /// the largest difference to the one of the cell, in Pa
  double difference{0};
};

/// Counts the faces of the cells of a layer of the configuration `Cfg` towards another medium whose
/// background stress varies inside the cell. Both sides of such a face take the background of the
/// one material of the cell off and put it back (writeTraceConversion), which leaves what a
/// background that varies differs from it by; that drives waves at the face.
template <typename Cfg>
void countVaryingBackgrounds(LTS::Layer& layer, VaryingBackgrounds& found) {
  if constexpr (NodalParameters<Cfg> && model::CarriesBackgroundStress<model::MaterialOf<Cfg>>) {
    // more than the rounding of the mean of a material that does not vary
    constexpr double Tolerance = 1e-3;

    const auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
    const auto* samples = layer.var<LTS::NodalMaterialData>(Cfg());
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      std::size_t faces = 0;
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        faces += kernels::coupledFace<Cfg>(cellInformation[cell], side) ? 1 : 0;
      }
      if (faces == 0) {
        continue;
      }
      // the layer holds materials of exactly this type
      // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
      const auto background = materialData[cell].transportedBackground();
      double size = 0;
      double difference = 0;
      for (const auto& sample : samples[cell]) {
        const auto atPoint = sample.transportedBackground();
        for (std::size_t i = 0; i < background.size(); ++i) {
          size = std::max(size, std::abs(atPoint[i]));
          difference = std::max(difference, std::abs(atPoint[i] - background[i]));
        }
      }
      if (difference > Tolerance * size) {
        found.faces += faces;
        found.difference = std::max(found.difference, difference);
      }
    }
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

    // what a flux other than Rusanov's adds to the states of a face: nothing
    const real rusanovPlusNull[tensor::QcorrLocal<Cfg>::size()]{};
    const real rusanovMinusNull[tensor::QcorrNeighbor<Cfg>::size()]{};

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
        if constexpr (kernels::FluxSolverFromTable<Cfg>) {
          using Setup = seissol::model::SolverSetup<kernels::SolverOf<Cfg>, model::MaterialOf<Cfg>>;
          if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
            // A neighbor of another family, whose trace the cell converts into what it transports
            // itself (see kernels::CoupledIntoNeighborTrace): the Godunov flux between the two
            // materials, whatever the run asks for elsewhere, and the background stress of the
            // cell, which the conversion puts back.
            dispatchConfig(cellInformation[cell].neighborConfigIds[side], [&](auto neighborCfg) {
              using NeighborCfg = decltype(neighborCfg);
              if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg>) {
                using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
                const auto& neighborMaterial =
                    dynamic_cast<const NeighborMaterialT&>(*material[cell].neighbor[side]);
                std::array<double, 36> nLocalData{};
                seissol::model::getBondMatrix(normal, tangent1, tangent2, nLocalData);
                // the face bounds the region of the mesh of either side
                const auto conductance = seissol::model::seriesConductance(
                    model::sideConductance(materialLocal, true),
                    model::sideConductance(neighborMaterial, true));
                Setup::assembleCoupledFaceFlux(
                    surface,
                    volume,
                    normal,
                    tangent1,
                    tangent2,
                    materialLocal,
                    seissol::model::faceImpedance(seissol::model::getRotatedMaterialCoefficients(
                        nLocalData, neighborMaterial)),
                    conductance,
                    localIntegration[cell].nApNm1[side],
                    neighboringIntegration[cell].nAmNm1[side],
                    neighboringIntegration[cell].specific.nAmNm1Shear[side]);

                assert(coupling[cell][side] != nullptr);
                auto backgroundView = couplingViewOf<Cfg, NeighborCfg>(coupling[cell][side]);
                backgroundView.setZero();
                const auto background = materialLocal.transportedBackground();
                constexpr auto StressColumn = model::roleOffset(
                    model::MaterialOf<Cfg>::TransportGroups, model::FaceRole::Traction);
                for (std::size_t j = 0; j < background.size(); ++j) {
                  backgroundView(StressColumn + j) = static_cast<real>(background[j]);
                }
              }
            });
          } else {
            Setup::assembleTabulatedFaceFlux(
                cellInformation[cell].faceTypes[side],
                side,
                surface,
                volume,
                normal,
                tangent1,
                tangent2,
                materialLocal,
                *material[cell].neighbor[side],
                localIntegration[cell].nApNm1[side],
                neighboringIntegration[cell].nAmNm1[side],
                neighboringIntegration[cell].specific.nAmNm1Shear[side],
                fluxDefault == parameters::NumericalFlux::Godunov);
          }
          if constexpr (CurvedParameters<Cfg>) {
            // where the cell may be curved, its corrector takes the flux of the face at the points
            // of the face, with its normal and its scale there (the pair above is not read)
            Setup::initializeCurvedFace(
                cellInformation[cell].faceTypes[side],
                side,
                *seissol::geometry::faceTransformOf(meshId, side, meshReader),
                materialLocal,
                *material[cell].neighbor[side],
                fluxDefault == parameters::NumericalFlux::Godunov,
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
            // (a damaged cell reads a coupled neighbor as one of its own configuration and sets its
            // faces up above; a companion whose faces carry their flux at their points reads it so
            // as well, kernels::CoupledIntoNeighborTrace)
            if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg> &&
                          kernels::CoupledIntoNeighborTrace<Cfg>) {
              if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
                // its flux at the points of the face, with the neighbor as a material of the
                // medium of the cell there, and the matrix that converts the trace of the
                // neighbor (see below); none of the matrices here
                interfaceState = true;
                return;
              }
            }
            if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg> &&
                          !kernels::CoupledIntoNeighborTrace<Cfg>) {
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
        // fluxScalarsOfNode; the cell on the other side then takes the same flux as well
        const auto enforceGodunovWeight =
            weightAdjusted ||
            (cellInformation[cell].faceTypes[side] == FaceType::Regular &&
             ltsStorage.lookup<LTS::CellInformation>(secondaryInformation[cell].faceNeighbors[side])
                 .weightAdjusted);

        const auto enforceGodunov =
            enforceGodunovBc || enforceGodunovEa || interfaceState || enforceGodunovWeight;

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
          std::array<FaceMaterialT, FluxFaceNodes<Cfg>> ownAtFace{};
          std::copy_n(faceSamples.atFace<Cfg>(StoragePosition(layer.id(), cell, 0), side),
                      FluxFaceNodes<Cfg>,
                      ownAtFace.begin());
          // a boundary face has no neighbor; the matrix form takes the cell's own material for
          // both sides and so does this
          auto neighborAtFace = ownAtFace;
          if (isInternalFaceType(cellInformation[cell].faceTypes[side])) {
            const auto neighborPosition = secondaryInformation[cell].faceNeighbors[side];
            const auto neighborConfig = cellInformation[cell].neighborConfigIds[side];
            const auto& relation = cellInformation[cell].faceRelations[side];
            if (neighborConfig == configIdOf<Cfg>()) {
              neighborAtFace = faceSamples.ofNeighbor<Cfg, Cfg>(neighborPosition, relation);
            } else {
              // a neighbor in another configuration: at the points of the face, its samples where
              // its material may vary inside it, else its one material
              dispatchConfig(neighborConfig, [&](auto neighborCfg) {
                using NeighborCfg = decltype(neighborCfg);
                using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
                std::array<NeighborMaterialT, FluxFaceNodes<Cfg>> neighborSamples{};
                if constexpr (NodalFlux<NeighborCfg>) {
                  neighborSamples =
                      faceSamples.ofNeighbor<Cfg, NeighborCfg>(neighborPosition, relation);
                } else {
                  neighborSamples.fill(
                      ltsStorage.lookup<LTS::MaterialData>(NeighborCfg(), neighborPosition));
                }
                if constexpr (std::is_same_v<NeighborMaterialT, FaceMaterialT>) {
                  neighborAtFace = std::move(neighborSamples);
                } else {
                  // A neighbor of another medium: at each point of the face, a material of the
                  // medium of the cell with the impedances of the neighbor there
                  // (model::equivalentFaceMaterial); and, of another family, the matrix that
                  // converts its trace into the quantities of the cell.
                  for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
                    const auto equivalent =
                        model::equivalentFaceMaterial(ownAtFace[node], neighborSamples[node]);
                    if (!equivalent.has_value()) {
                      logError() << "A face between a cell of a companion configuration (whose "
                                    "material varies inside it, or which is curved) and a cell "
                                    "of an anisotropic solid, or between a fluid of a companion "
                                    "and a poroelastic solid, is not supported yet:"
                                 << configName(configValue(configIdOf<Cfg>())).c_str() << "and"
                                 << configName(configValue(neighborConfig)).c_str();
                    }
                    neighborAtFace[node] = equivalent.value();
                  }
                  if constexpr (!model::SameFamily<FaceMaterialT, NeighborMaterialT> &&
                                kernels::CoupledConvertible<Cfg, NeighborCfg> &&
                                kernels::CoupledIntoNeighborTrace<Cfg>) {
                    if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
                      assert(coupling[cell][side] != nullptr);
                      writeTraceConversion<Cfg, NeighborCfg>(
                          coupling[cell][side], normal, neighborSamples);
                      if constexpr (Curvilinear<Cfg> &&
                                    TraceConversionTakesNormal<Cfg, NeighborCfg>) {
                        // the normal traction at a point of a curved face takes the normal there,
                        // which the one matrix of the face does not have
                        if (!CurvedCell<Cfg>::straightFace(
                                *seissol::geometry::faceTransformOf(meshId, side, meshReader),
                                normal)) {
                          logError() << "A curved face between a fluid of a companion "
                                        "configuration and a solid of another family is not "
                                        "supported yet:"
                                     << configName(configValue(configIdOf<Cfg>())).c_str() << "and"
                                     << configName(configValue(neighborConfig)).c_str();
                        }
                      }
                    }
                  }
                }
              });
            }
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
        const bool rusanov = flux == parameters::NumericalFlux::Rusanov;
        const bool dynamicRupture = faceType == FaceType::DynamicRupture;
        real localStateData[tensor::QgodLocal<Cfg>::size()]{};
        if (!dynamicRupture) {
          std::copy_n(rusanov ? centralFluxData : qGodLocalData,
                      tensor::QgodLocal<Cfg>::size(),
                      localStateData);
        }
        auto localState = init::QgodLocal<Cfg>::view::create(localStateData);
        toCorrectorForm<Cfg>(localState);

        const real* dirichletMap = nullptr;
        if (faceType == FaceType::Dirichlet) {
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
                   .localCorrection =
                       rusanov && !dynamicRupture ? rusanovPlusData : rusanovPlusNull,
                   .neighborState = rusanov ? centralFluxData : qGodNeighborData,
                   .neighborCorrection = rusanov ? rusanovMinusData : rusanovMinusNull,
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

  VaryingBackgrounds varyingBackgrounds;
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (MayBeCurved<Cfg>) {
        // A damaged cell that may be curved takes no face towards a cell of another family yet,
        // whatever the mesh: it forms the flux of a face at the points of the face, and lifts a
        // fault there too, without its Jacobian determinant.
        if (meshReader.geometryOrder() > 1 || CurvedParameters<Cfg>) {
          // What a face of a cell that computes curved cells supports is what its flux carries at
          // its nodes, or a fault at its points. The boundary conditions that state a ghost cell
          // apply it with the one matrix per face, which is a straight face's.
          const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
          const auto* cellInformation = layer.var<LTS::CellInformation>();
          for (std::size_t cell = 0; cell < layer.size(); ++cell) {
            const auto& element = meshReader.getElements()[secondaryInformation[cell].meshId];
            for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
              const auto faceType = element.boundaries[side];
              const bool supported =
                  faceType == FaceType::Regular || faceType == FaceType::FreeSurface ||
                  faceType == FaceType::Outflow || faceType == FaceType::DynamicRupture;
              if (!supported && (meshReader.geometryOrder() > 1 || !CurvedParameters<Cfg>)) {
                logError() << "A curved cell of"
                           << configName(configValue(configIdOf<Cfg>())).c_str()
                           << "supports regular, free-surface, outflow and fault faces so far, "
                              "but has a face of the type"
                           << std::string(faceTypeName(faceType)) << ".";
              }
              if constexpr (CurvedParameters<Cfg>) {
                if (kernels::coupledFace<Cfg>(cellInformation[cell], side)) {
                  logError() << "A cell of" << configName(configValue(configIdOf<Cfg>())).c_str()
                             << "has a face towards a cell of another family, which a damaged cell "
                                "that may be curved does not support yet.";
                }
              }
            }
          }
        }
      }
      initializeCellLocalMatricesOfLayer<Cfg>(
          layer, meshReader, ltsStorage, boundaryStorages, clusterLayout, parameters, faceSamples);
      countVaryingBackgrounds<Cfg>(layer, varyingBackgrounds);
    });
  }

  if constexpr (AnyNodalParameters) {
    const auto faces = Mpi::mpi.allreduce(varyingBackgrounds.faces, MPI_SUM);
    const auto difference = Mpi::mpi.allreduce(varyingBackgrounds.difference, MPI_MAX);
    if (faces > 0) {
      logWarning()
          << "At" << faces
          << "faces between a damaged cell and another medium, the background stress of the "
             "initial strain varies inside the damaged cell, by up to"
          << difference
          << "Pa from the one of its mean material. Such a face takes only the latter off, "
             "and the rest drives waves from the first time step on. The option "
             "heldbackground = 1 keeps the background out of what the cells transport.";
    }
  }
}

} // namespace seissol::initializer
