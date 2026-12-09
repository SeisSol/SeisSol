// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "BoundaryMappings.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Setup/BoundarySetup.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

template <typename Cfg>
std::array<double, 2> referenceFaceNode(std::size_t node) {
  // The generated nodes2D run over the nodes along the dimension of the basis functions, which
  // comes second where simulations are fused, and leave out the entries outside their bounds,
  // which are zero.
  const auto nodes = nodal::init::nodes2D<Cfg>::view::create(nodal::init::nodes2D<Cfg>::Values);
  std::array<double, 2> point{};
  for (std::size_t d = 0; d < point.size(); ++d) {
    point[d] = multisim::multisimTranspose<Cfg>(
        [&](std::size_t i, std::size_t j) { return nodes.isInRange(i, j) ? nodes(i, j) : 0.0; },
        node,
        d);
  }
  return point;
}

#define SEISSOL_CONFIG_INSTANTIATE(Cfg)                                                            \
  template std::array<double, 2> referenceFaceNode<Cfg>(std::size_t);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_CONFIG_INSTANTIATE)
#undef SEISSOL_CONFIG_INSTANTIATE

namespace {

/// A boundary condition which fused simulations of a copy of the cells take.
struct FusedCondition {
  /// the condition, among the conditions of the run
  std::size_t condition{};
  /// the first simulation of the run that takes it in the copy
  std::size_t simulation{};
  /// the fused simulations of the copy that take it
  std::vector<std::size_t> fused;
};

/// The boundary conditions which the fused simulations of every copy of the cells take, of which
/// `conditionOfSimulation` names the one of every simulation of the run. The fused simulations
/// which only fill up the last copy repeat the first simulations.
std::vector<std::vector<FusedCondition>>
    fusedConditions(const std::vector<std::size_t>& conditionOfSimulation, std::size_t fusedCount) {
  const auto simulationCount = conditionOfSimulation.size();
  std::vector<std::vector<FusedCondition>> conditions((simulationCount + fusedCount - 1) /
                                                      fusedCount);
  for (std::size_t copy = 0; copy < conditions.size(); ++copy) {
    for (std::size_t fused = 0; fused < fusedCount; ++fused) {
      const auto simulation = (copy * fusedCount + fused) % simulationCount;
      const auto condition = conditionOfSimulation[simulation];
      const auto known = std::ranges::find_if(
          conditions[copy], [&](const auto& taken) { return taken.condition == condition; });
      if (known == conditions[copy].end()) {
        conditions[copy].push_back(
            FusedCondition{.condition = condition, .simulation = simulation, .fused = {fused}});
      } else {
        known->fused.push_back(fused);
      }
    }
  }
  return conditions;
}

/// The data of the faces of the boundary conditions of the face type `type` in the layer `faces` of
/// their storage, whose cells compute in the configuration `Cfg` (see Boundary).
template <typename Cfg>
void initializeBoundaryFacesOfLayer(
    FaceType type,
    Boundary::Layer& faces,
    LTS::Storage& ltsStorage,
    const seissol::geometry::MeshReader& meshReader,
    const std::vector<std::optional<DirichletCondition>>& dirichletConditions,
    const std::vector<std::size_t>& conditionOfSimulation) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();

  const auto* cellPosition = faces.var<Faces::CellPosition>();
  const auto* faceSide = faces.var<Faces::Side>();
  // the cells of the faces, in the layer of the same color
  const auto& cells = ltsStorage.layer(faces.id());
  const auto* secondaryInformation = cells.var<LTS::SecondaryInformation>();

  // A Dirichlet face samples each condition of its copy once, for all fused simulations that take
  // it.
  const auto conditionsOfCopy = fusedConditions(conditionOfSimulation, Cfg::NumSimulations);

#pragma omp for schedule(static)
  for (std::size_t face = 0; face < faces.size(); ++face) {
    const auto cell = cellPosition[face].cell;
    const auto side = faceSide[face];
    const auto meshId = secondaryInformation[cell].meshId;
    const auto transform =
        seissol::geometry::AffineFaceTransform::fromMeshCell(meshId, side, meshReader);

    // the map that rotates into the coordinates of the face, and back
    const auto rotation = [&](real* matTData, real* matTinvData) {
      auto matT = init::T<Cfg>::view::create(matTData);
      auto matTinv = init::Tinv<Cfg>::view::create(matTinvData);
      const auto basis = transform.faceAlignedBasis();
      seissol::model::getFaceRotationMatrix<Cfg>(
          basis[0].normalized(), basis[1].normalized(), basis[2].normalized(), matT, matTinv);
    };

    switch (type) {
    case FaceType::FreeSurfaceGravity: {
      auto& data = faces.var<Boundary::GravityFaces>(Cfg())[face];
      rotation(data.dataT, data.dataTinv);
      break;
    }
    case FaceType::Analytical: {
      // the nodes of the face in global coordinates
      auto& data = faces.var<Boundary::AnalyticalFaces>(Cfg())[face];
      std::size_t offset = 0;
      for (std::size_t i = 0; i < nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>];
           ++i) {
        const auto nodeReference = referenceFaceNode<Cfg>(i);
        const auto xyz = transform.refToSpace(
            seissol::geometry::FaceTransform::FaceVectorT(nodeReference[0], nodeReference[1]));
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          data.nodes[offset++] = xyz(d);
        }
      }
      break;
    }
    case FaceType::Dirichlet: {
      auto& data = faces.var<Boundary::DirichletFaces>(Cfg())[face];
      alignas(Alignment) real matTData[tensor::T<Cfg>::size()]{};
      alignas(Alignment) real matTinvData[tensor::Tinv<Cfg>::size()]{};
      rotation(matTData, matTinvData);
      const auto faceBarycenter = transform.center();

      // Every fused simulation takes the constant terms of its own condition. The map of the face
      // is one for all of them, and so is the frame it is stated in, which their conditions
      // therefore have to agree on.
      const auto& conditions = conditionsOfCopy[secondaryInformation[cell].copyId];
      real globalMapData[tensor::dirichletMapGlobal<Cfg>::size()]{};
      real globalConstantData[tensor::dirichletOffsetGlobal<Cfg>::size()]{};
      BoundaryFrame frame{};
      for (std::size_t i = 0; i < conditions.size(); ++i) {
        const auto& dirichletCondition = dirichletConditions[conditions[i].condition];
        if (!dirichletCondition.has_value()) {
          logError() << "Dirichlet face found, but no boundary condition definition given for "
                        "the simulation"
                     << conditions[i].simulation;
        }
        real mapData[tensor::dirichletMapGlobal<Cfg>::size()]{};
        const auto conditionFrame = dirichletCondition->template query<Cfg>(
            faceBarycenter.data(), mapData, globalConstantData, conditions[i].fused);
        if (i == 0) {
          frame = conditionFrame;
          std::copy_n(mapData, tensor::dirichletMapGlobal<Cfg>::size(), globalMapData);
        } else if (conditionFrame != frame ||
                   !std::equal(
                       mapData, mapData + tensor::dirichletMapGlobal<Cfg>::size(), globalMapData)) {
          logError() << "The simulations" << conditions[0].simulation << "and"
                     << conditions[i].simulation
                     << "are fused into the same cell, whose Dirichlet faces have one map and "
                        "frame for all of them: their boundary conditions can differ in their "
                        "constant terms only, but differ otherwise at the face around"
                     << faceBarycenter[0] << faceBarycenter[1] << faceBarycenter[2];
        }
      }

      if (frame == BoundaryFrame::FaceAligned) {
        std::copy_n(globalMapData, tensor::dirichletMap<Cfg>::size(), data.dirichletMap);
        std::copy_n(globalConstantData, tensor::dirichletOffset<Cfg>::size(), data.dirichletOffset);
      } else {
        runtime::kernel::rotateBoundaryCondition rotateKrnl;
        rotateKrnl.dirichletMapGlobal =
            runtime::init::dirichletMapGlobal::view(Variant, globalMapData);
        rotateKrnl.dirichletOffsetGlobal =
            runtime::init::dirichletOffsetGlobal::view(Variant, globalConstantData);
        rotateKrnl.dirichletMap = runtime::init::dirichletMap::view(Variant, data.dirichletMap);
        rotateKrnl.dirichletOffset =
            runtime::init::dirichletOffset::view(Variant, data.dirichletOffset);
        rotateKrnl.T = runtime::init::T::view(Variant, matTData);
        rotateKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
        rotateKrnl.execute(Variant);
      }
      break;
    }
    default:
      break;
    }
  }
}

} // namespace

void initializeBoundaryMappings(
    const seissol::geometry::MeshReader& meshReader,
    const std::vector<std::optional<DirichletCondition>>& dirichletConditions,
    const std::vector<std::size_t>& conditionOfSimulation,
    LTS::Storage& ltsStorage,
    Boundary::Storages& boundaryStorages) {
  for (const auto type : Boundary::Types) {
    for (auto& faces : boundaryStorages.of(type).leaves(Ghost)) {
      dispatchConfig(faces.getIdentifier().config, [&](auto cfg) {
        initializeBoundaryFacesOfLayer<decltype(cfg)>(
            type, faces, ltsStorage, meshReader, dirichletConditions, conditionOfSimulation);
      });
    }
  }
}

} // namespace seissol::initializer
