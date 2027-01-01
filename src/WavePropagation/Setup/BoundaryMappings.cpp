// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "BoundaryMappings.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellGeometry.h"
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
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Setup/ExteriorFace.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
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

/// The rotation of the quantities of a cell of the configuration `Cfg` into the coordinates of a
/// face (`matTinv`), whose normal and tangents are `basis` (geometry::FaceTransform::
/// faceAlignedBasis), and back (`matT`).
template <typename Cfg>
void setRotation(const std::array<geometry::FaceTransform::VectorT, Cell::Dim>& basis,
                 Real<Cfg>* matTData,
                 Real<Cfg>* matTinvData) {
  auto matT = init::T<Cfg>::view::create(matTData);
  auto matTinv = init::Tinv<Cfg>::view::create(matTinvData);
  seissol::model::getFaceRotationMatrix<Cfg>(
      basis[0].normalized(), basis[1].normalized(), basis[2].normalized(), matT, matTinv);
}

/// The free surface with gravity `transform`.
template <typename Cfg>
void setGravityFace(const seissol::geometry::FaceTransform& transform,
                    GravitationalFreeSurfaceFace<Cfg>& data) {
  if constexpr (Curvilinear<Cfg>) {
    ExteriorFace<Cfg>::setSurface(transform, data);
    ExteriorFace<Cfg>::set(transform, ExteriorFace<Cfg>::gravity(), data.exterior);
  } else {
    setRotation<Cfg>(transform.faceAlignedBasis(), data.dataT, data.dataTinv);
  }
}

/// The face `transform` of the analytical boundary.
template <typename Cfg>
void setAnalyticalFace(const seissol::geometry::FaceTransform& transform,
                       AnalyticalFace<Cfg>& data) {
  std::size_t offset = 0;
  for (std::size_t i = 0; i < AnalyticalFace<Cfg>::NodeCount; ++i) {
    seissol::geometry::FaceTransform::FaceVectorT reference;
    if constexpr (Curvilinear<Cfg>) {
      reference = CurvedCell<Cfg>::facePoint(i);
    } else {
      const auto node = referenceFaceNode<Cfg>(i);
      reference = {node[0], node[1]};
    }
    const auto xyz = transform.refToSpace(reference);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      data.nodes[offset++] = xyz(d);
    }
  }
}

/// The Dirichlet face `transform`. The fused simulations of its cell take the conditions
/// `conditions` of `dirichletConditions`.
template <typename Cfg>
void setDirichletFace(const seissol::geometry::FaceTransform& transform,
                      const std::vector<FusedCondition>& conditions,
                      const std::vector<std::optional<DirichletCondition>>& dirichletConditions,
                      DirichletFace<Cfg>& data) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  const auto faceBarycenter = transform.center();

  // Every fused simulation takes the constant terms of its own condition. The map of the face is
  // one for all of them, and so is the frame it is stated in, which their conditions therefore have
  // to agree on.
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

  if constexpr (Curvilinear<Cfg>) {
    const auto map = init::dirichletMapGlobal<Cfg>::view::create(globalMapData);
    const auto constant = init::dirichletOffsetGlobal<Cfg>::view::create(globalConstantData);
    typename ExteriorFace<Cfg>::Condition condition{.frame = frame};
    for (Eigen::Index i = 0; i < condition.map.rows(); ++i) {
      for (Eigen::Index j = 0; j < condition.map.cols(); ++j) {
        condition.map(i, j) = map(i, j);
      }
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        condition.offset(i, static_cast<Eigen::Index>(sim)) =
            multisim::multisimWrap<Cfg>(constant, sim, i);
      }
    }
    ExteriorFace<Cfg>::set(transform, condition, data.exterior);
  } else if (frame == BoundaryFrame::FaceAligned) {
    std::copy_n(globalMapData, tensor::dirichletMap<Cfg>::size(), data.dirichletMap);
    std::copy_n(globalConstantData, tensor::dirichletOffset<Cfg>::size(), data.dirichletOffset);
  } else {
    // the condition in the coordinates of the face, whose basis is `basis`
    const auto rotate = [&](const auto& basis, real* map, real* offset) {
      alignas(Alignment) real matTData[tensor::T<Cfg>::size()]{};
      alignas(Alignment) real matTinvData[tensor::Tinv<Cfg>::size()]{};
      setRotation<Cfg>(basis, matTData, matTinvData);
      runtime::kernel::rotateBoundaryCondition rotateKrnl;
      rotateKrnl.dirichletMapGlobal =
          runtime::init::dirichletMapGlobal::view(Variant, globalMapData);
      rotateKrnl.dirichletOffsetGlobal =
          runtime::init::dirichletOffsetGlobal::view(Variant, globalConstantData);
      rotateKrnl.dirichletMap = runtime::init::dirichletMap::view(Variant, map);
      rotateKrnl.dirichletOffset = runtime::init::dirichletOffset::view(Variant, offset);
      rotateKrnl.T = runtime::init::T::view(Variant, matTData);
      rotateKrnl.Tinv = runtime::init::Tinv::view(Variant, matTinvData);
      rotateKrnl.execute(Variant);
    };
    rotate(transform.faceAlignedBasis(), data.dirichletMap, data.dirichletOffset);

    // A damaged cell that may be curved takes the condition as one for all points of the face
    // (model::FaceMirror). In the global coordinates it is one only if it does not turn along the
    // face, as a rigid wall does not, or if the face is plane.
    if constexpr (CurvedParameters<Cfg>) {
      constexpr double Tolerance = 1e2 * std::numeric_limits<real>::epsilon();
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        alignas(Alignment) real map[tensor::dirichletMap<Cfg>::size()]{};
        alignas(Alignment) real offset[tensor::dirichletOffset<Cfg>::size()]{};
        rotate(transform.faceAlignedBasis(CurvedCell<Cfg>::facePoint(node)), map, offset);
        for (std::size_t i = 0; i < tensor::dirichletMap<Cfg>::size(); ++i) {
          if (std::abs(map[i] - data.dirichletMap[i]) > Tolerance) {
            logError() << "The Dirichlet condition at the curved face around" << faceBarycenter[0]
                       << faceBarycenter[1] << faceBarycenter[2]
                       << "is stated in the global coordinates, and so differs from point to point "
                          "of the face in the coordinates of the face. A damaged cell needs one "
                          "that is stated in these (frame: 1).";
          }
        }
      }
    }
  }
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
    const auto& cell = secondaryInformation[cellPosition[face].cell];
    const auto transform =
        seissol::geometry::faceTransformOf(cell.meshId, faceSide[face], meshReader);

    switch (type) {
    case FaceType::FreeSurfaceGravity: {
      setGravityFace<Cfg>(*transform, faces.var<Boundary::GravityFaces>(Cfg())[face]);
      break;
    }
    case FaceType::Analytical: {
      setAnalyticalFace<Cfg>(*transform, faces.var<Boundary::AnalyticalFaces>(Cfg())[face]);
      break;
    }
    case FaceType::Dirichlet: {
      setDirichletFace<Cfg>(*transform,
                            conditionsOfCopy[cell.copyId],
                            dirichletConditions,
                            faces.var<Boundary::DirichletFaces>(Cfg())[face]);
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
