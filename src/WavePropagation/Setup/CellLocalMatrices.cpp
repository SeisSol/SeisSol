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
#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Solver/BoundaryHelper.h"
#include "WavePropagation/Solver/Setup.h" // IWYU pragma: keep

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace seissol::initializer {

void initializeCellLocalMatrices(const seissol::geometry::MeshReader& meshReader,
                                 LTS::Storage& ltsStorage,
                                 const ClusterLayout& clusterLayout,
                                 const parameters::ModelParameters& modelParameters) {
  const std::vector<Element>& elements = meshReader.getElements();
  const std::vector<Vertex>& vertices = meshReader.getVertices();

  static_assert(seissol::tensor::AplusT::Shape[0] == seissol::tensor::AminusT::Shape[0],
                "Shape mismatch for flux matrices");
  static_assert(seissol::tensor::AplusT::Shape[1] == seissol::tensor::AminusT::Shape[1],
                "Shape mismatch for flux matrices");

  assert(LayerMask(Ghost) == ltsStorage.info<LTS::Material>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::LocalIntegration>().mask);
  assert(LayerMask(Ghost) == ltsStorage.info<LTS::NeighboringIntegration>().mask);

  for (auto& layer : ltsStorage.leaves(Ghost)) {
    auto* material = layer.var<LTS::Material>();
    auto* materialData = layer.var<LTS::MaterialData>();
    auto* localIntegration = layer.var<LTS::LocalIntegration>();
    auto* solverLocalData = layer.var<LTS::SolverLocalData>();
    auto* neighboringIntegration = layer.var<LTS::NeighboringIntegration>();
    auto* cellInformation = layer.var<LTS::CellInformation>();
    auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    auto* boundaryMapping = layer.var<LTS::BoundaryMapping>();

#pragma omp parallel
    {
      // A flux Jacobian of one direction, in the frame of the face it is taken
      // for; not the same width as what a cell keeps for the recursion
      // wherever the operator is assembled per step.
      using Setup = seissol::model::MaterialSetup<seissol::model::MaterialT>;
      real matATtildeData[Setup::CoefficientSize]{};
      auto matATtilde = Setup::CoefficientView::create(matATtildeData);

      real matTData[seissol::tensor::T::size()]{};
      real matTinvData[seissol::tensor::Tinv::size()]{};
      auto matT = init::T::view::create(matTData);
      auto matTinv = init::Tinv::view::create(matTinvData);

      real qGodLocalData[tensor::QgodLocal::size()]{};
      real qGodNeighborData[tensor::QgodNeighbor::size()]{};
      auto qGodLocal = init::QgodLocal::view::create(qGodLocalData);
      auto qGodNeighbor = init::QgodNeighbor::view::create(qGodNeighborData);

      real rusanovPlusNull[tensor::QcorrLocal::size()]{};
      real rusanovMinusNull[tensor::QcorrNeighbor::size()]{};

#pragma omp for schedule(static)
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        const auto clusterId = secondaryInformation[cell].clusterId;
        const auto timeStepWidth = clusterLayout.timestepRate(clusterId);
        const auto meshId = secondaryInformation[cell].meshId;

        // NOLINTNEXTLINE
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

        seissol::model::MaterialSetup<seissol::model::MaterialT>::fillStarMatrices(
            materialLocal,
            gradXi.data(),
            gradEta.data(),
            gradZeta.data(),
            localIntegration[cell].starMatrices);

        const double volume = MeshTools::volume(elements[meshId], vertices);

        for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
          CoordinateT normal{};
          CoordinateT tangent1{};
          CoordinateT tangent2{};
          MeshTools::normalAndTangents(
              elements[meshId], side, vertices, normal, tangent1, tangent2);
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

          // Which numerical flux this face asks for. Read before the two
          // ways of building a pair part, because both of them ask.
          const auto fluxDefault =
              isSpecialBC(side) ? modelParameters.fluxNearFault : modelParameters.flux;

          if constexpr (model::MaterialT::Solver::FluxSolverFromTable) {
            seissol::model::SolverSetup<model::MaterialT::Solver, model::MaterialT>::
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
                                          neighboringIntegration[cell].nAmNm1Shear[side],
                                          fluxDefault == parameters::NumericalFlux::Godunov);
            continue;
          }

          // Defines a rotation matrix for computing material properties in face-local coordinates
          // for anisotropy. It has no effect for isotropic materials.
          std::array<double, 36> nLocalData{};
          seissol::model::getBondMatrix(normal, tangent1, tangent2, nLocalData);
          seissol::model::getTransposedGodunovState(
              seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
              seissol::model::getRotatedMaterialCoefficients(
                  nLocalData, *dynamic_cast<model::MaterialT*>(material[cell].neighbor[side])),
              cellInformation[cell].faceTypes[side],
              qGodLocal,
              qGodNeighbor);
          seissol::model::getTransposedCoefficientMatrix(
              seissol::model::getRotatedMaterialCoefficients(nLocalData, materialLocal),
              0,
              matATtilde);

          // Calculate transposed T and Tinv instead
          seissol::model::getFaceRotationMatrix(normal, tangent1, tangent2, matT, matTinv);

          // Scale with |S_side|/|J| and multiply with -1 as the flux matrices
          // must be subtracted.
          const double fluxScale = -2.0 * surface / (6.0 * volume);

          const auto wavespeedLocal = materialLocal.getMaxWaveSpeed();
          const auto wavespeedNeighbor = material[cell].neighbor[side]->getMaxWaveSpeed();
          const auto wavespeed = std::max(wavespeedLocal, wavespeedNeighbor);

          real centralFluxData[tensor::QgodLocal::size()]{};
          real rusanovPlusData[tensor::QcorrLocal::size()]{};
          real rusanovMinusData[tensor::QcorrNeighbor::size()]{};
          auto centralFluxView = init::QgodLocal::view::create(centralFluxData);
          auto rusanovPlusView = init::QcorrLocal::view::create(rusanovPlusData);
          auto rusanovMinusView = init::QcorrNeighbor::view::create(rusanovMinusData);
          for (size_t i = 0; i < std::min(tensor::QgodLocal::Shape[0], tensor::QgodLocal::Shape[1]);
               i++) {
            centralFluxView(i, i) = 0.5;
            rusanovPlusView(i, i) = wavespeed * 0.5;
            rusanovMinusView(i, i) = -wavespeed * 0.5;
          }

          const auto enforceGodunovBc =
              boundaryProperties(cellInformation[cell].faceTypes[side]).enforcesGodunovFlux;

          const auto enforceGodunovEa = isAtElasticAcousticInterface(material[cell], side);

          const auto enforceGodunov = enforceGodunovBc || enforceGodunovEa;

          const auto flux = enforceGodunov ? parameters::NumericalFlux::Godunov : fluxDefault;

          seissol::model::SolverSetup<model::MaterialT::Solver, model::MaterialT>::
              assembleGodunovFaceFlux(flux == parameters::NumericalFlux::Rusanov,
                                      fluxScale,
                                      cellInformation[cell].faceTypes[side],
                                      localIntegration[cell].nApNm1[side],
                                      neighboringIntegration[cell].nAmNm1[side],
                                      centralFluxData,
                                      rusanovPlusData,
                                      rusanovMinusData,
                                      qGodLocalData,
                                      qGodNeighborData,
                                      rusanovPlusNull,
                                      rusanovMinusNull,
                                      matTData,
                                      matTinvData,
                                      matATtildeData);

          // A boundary condition that is constant over the face folds into the
          // pair; what is left of it is the offset the local kernel adds. Asked
          // of the solver, because the kernels that fold are not generated for
          // one whose transport is wider than the quantities of the Riemann
          // problem -- and such a solver implements neither condition
          // (`Solver::implementsFaceType`), so a mesh that uses one is turned
          // away at startup.
          seissol::model::SolverSetup<model::MaterialT::Solver, model::MaterialT>::
              foldBoundaryIntoFaceFlux(cellInformation[cell].faceTypes[side],
                                       localIntegration[cell].nApNm1[side],
                                       neighboringIntegration[cell].nAmNm1[side],
                                       matTinvData,
                                       boundaryMapping[cell][side].dirichletMap);
        }

        seissol::model::initializeSpecificLocalData(
            materialLocal, timeStepWidth, &localIntegration[cell].specific);
        solverLocalData[cell] = localIntegration[cell].specific;

        seissol::model::initializeSpecificNeighborData(materialLocal,
                                                       &neighboringIntegration[cell].specific);
      }
    }
  }
}

/// The solver's per-cell material data for the cells this rank does not
/// integrate.
///
/// A ghost cell has no local integration data -- its fluxes are somebody
/// else's -- but a fault reads the state of both its sides, and turning that
/// state into what a face reads is a question about the material of the side
/// it came from. The material itself is kept for every cell, so this is the
/// same conversion the integrated cells get, over the rest of them.
///
/// The timestep is the one of the cluster the cell belongs to where that is
/// known and zero otherwise; no solver whose local data depends on it reads
/// this, because no solver whose transported tensor is its state reads it at
/// all.
void initializeGhostSolverLocalData(LTS::Storage& ltsStorage) {
  for (auto& layer : ltsStorage.leaves()) {
    if (layer.getIdentifier().halo != HaloType::Ghost) {
      continue;
    }
    const auto* materialData = layer.var<LTS::MaterialData>();
    auto* solverLocalData = layer.var<LTS::SolverLocalData>();
#pragma omp parallel for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      seissol::model::initializeSpecificLocalData(materialData[cell], 0.0, &solverLocalData[cell]);
    }
  }
}

} // namespace seissol::initializer
