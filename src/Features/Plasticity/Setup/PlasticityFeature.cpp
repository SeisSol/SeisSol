// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityFeature.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Setup/PlasticityModel.h"
#include "Features/Plasticity/Setup/PlasticityNodes.h"
#include "Features/Plasticity/Setup/PlasticityPointGenerator.h"
#include "Features/Plasticity/Solver/PlasticityRecorder.h"
#include "Features/Plasticity/Solver/PlasticityStage.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/CellStresses.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::kernels {

namespace {

/// The initial stress that the file `file` has in the cells `meshIds` of the mesh `mesh`.
/// Collective.
initializer::CellStresses stressOf(const std::string& file,
                                   const std::vector<std::size_t>& meshIds,
                                   const geometry::MeshReader& mesh) {
  std::vector<std::size_t> ids;
  std::vector<Eigen::Vector3d> centers;
  ids.reserve(meshIds.size());
  centers.reserve(meshIds.size());
  for (const auto meshId : meshIds) {
    ids.push_back(mesh.getElements()[meshId].globalId);
    centers.push_back(geometry::AffineTransform::fromMeshCell(meshId, mesh)
                          .refToSpace(Eigen::Vector3d(Cell::ReferenceBarycenter.data())));
  }
  return initializer::readCellStresses(file, ids, centers, Mpi::mpi.comm());
}

/**
 * Sets the parameters of the plasticity of the cells of the configuration `Cfg` in `cells`: queries
 * the easi files `files` at the nodes of the plasticity of the cells of the mesh `mesh` that the
 * configuration holds (or at their barycenters, unless `pointwise`), each file once, with `loader`;
 * and the initial stress from `stressFile`, if it is not empty. `ctv` has the cells of the mesh.
 */
template <typename Cfg>
void initPlasticityOfConfig(LTS::Storage& cells,
                            const geometry::MeshReader& mesh,
                            const initializer::CellToVertexArray& ctv,
                            const std::string& stressFile,
                            const initializer::parameters::SimulationFiles& files,
                            const data::ModelLoader& loader,
                            bool pointwise) {
  // the cells of the mesh which the configuration holds (on this rank, without its ghost cells),
  // in increasing order, and the position of each among them
  std::vector<std::size_t> meshIds;
  for (auto& layer : cells.leaves(Ghost)) {
    if (layer.getIdentifier().config == configIdOf<Cfg>()) {
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        meshIds.push_back(secondaryInformation[cell].meshId);
      }
    }
  }
  std::ranges::sort(meshIds);
  const auto duplicates = std::ranges::unique(meshIds);
  meshIds.erase(duplicates.begin(), duplicates.end());
  // a rank without such cells asks for no point, but it opens the models as the others do: ASAGI
  // opens a file on all ranks together where it shares the data among them
  if (!Mpi::mpi.allreduce(!meshIds.empty(), MPI_LOR)) {
    return;
  }
  std::vector<std::size_t> positions(ctv.size);
  for (std::size_t i = 0; i < meshIds.size(); ++i) {
    positions[meshIds[i]] = i;
  }

  const initializer::PlasticityPointGenerator generator(
      initializer::CellToVertexArray::subset(ctv, meshIds),
      initializer::plasticityNodes<Cfg>(),
      pointwise);
  std::vector<std::vector<model::Plasticity>> parameters;
  parameters.reserve(files.files.size());
  for (const auto& file : files.files) {
    parameters.push_back(initializer::evaluatePlasticity(
        *loader(file, {"x", "y", "z"}), generator, !stressFile.empty()));
  }
  if (!stressFile.empty()) {
    const auto stresses = stressOf(stressFile, meshIds, mesh);
    for (auto& ofFile : parameters) {
      initializer::setInitialStress(stresses, generator, ofFile);
    }
  }

  const std::size_t pointsPerCell = pointwise ? model::PlasticityData<Cfg>::PointCount : 1;
  for (auto& layer : cells.leaves(Ghost)) {
    if (layer.getIdentifier().config != configIdOf<Cfg>()) {
      continue;
    }
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const auto* materials = layer.var<LTS::Material>();
    auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg());

#pragma omp parallel for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto& information = secondaryInformation[cell];
      // the copy of the cell holds the simulations from copyId * NumSimulations on
      const auto firstSimulation = information.copyId * Cfg::NumSimulations;
      std::array<const model::Plasticity*, Cfg::NumSimulations> localPlasticity{};
      for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
        const auto simulation = (firstSimulation + i) % files.fileOfSimulation.size();
        localPlasticity[i] = &parameters[files.fileOfSimulation[simulation]]
                                        [positions[information.meshId] * pointsPerCell];
      }
      initializer::initAssign(
          plasticity[cell],
          model::PlasticityData<Cfg>(localPlasticity, materials[cell].local, pointwise));
    }
  }
}

} // namespace

PlasticityFeature::PlasticityFeature(RunContext& run,
                                     initializer::parameters::PlasticityParameters parameters,
                                     std::vector<std::string> files,
                                     std::string stressFile,
                                     GlobalDataStore& globalData,
                                     LTS::Storage& cells,
                                     const geometry::MeshReader& mesh)
    : run_(run), parameters_(std::move(parameters)), files_(std::move(files)),
      stressFile_(std::move(stressFile)), globalData_(globalData),
      moment_(cells, mesh, parameters_.enabled) {}

void PlasticityFeature::addStorage(LTS::Storage& cells) {
  LTSPlasticity::addTo(cells, parameters_.enabled);
}

void PlasticityFeature::layoutCells(LTS::Storage& cells) {
  if (!parameters_.enabled) {
    return;
  }
  const auto& disabledGroups = parameters_.disabledGroups;
  for (auto& layer : cells.leaves(Ghost)) {
    const std::size_t size = layer.size();
    auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const bool supported = dispatchConfig(layer.getIdentifier().config, [](auto config) {
      return model::MaterialOf<decltype(config)>::SupportsPlasticity;
    });

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < size; ++i) {
      cellInformation[i].plasticityEnabled =
          supported && !disabledGroups.contains(secondaryInformation[i].group);
    }
  }
}

void PlasticityFeature::initModel(const geometry::MeshReader& mesh,
                                  LTS::Storage& cells,
                                  const LTS::Backmap& /*backmap*/) {
  if (!parameters_.enabled) {
    return;
  }
  // the cells of the mesh, of which every configuration queries those it holds: another material
  // need not define the parameters in the mesh groups of the other configurations, and one without
  // the stresses of a solid has none
  const auto ctv = initializer::CellToVertexArray::fromMeshReader(mesh);
  const initializer::parameters::SimulationFiles files(files_);
  const auto loader = run_.modelLoader();
  if (!stressFile_.empty()) {
    logInfo() << "The plasticity takes the initial stress of the rock from" << stressFile_;
  }
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      initPlasticityOfConfig<Cfg>(
          cells, mesh, ctv, stressFile_, files, loader, parameters_.pointwise);
    }
  });
}

void PlasticityFeature::addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!parameters_.enabled) {
    return;
  }
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      timeManager.addCellStage(
          layer.id(),
          std::make_unique<PlasticityStage<Cfg>>(
              run_.flopCounter(), parameters_.tv, globalData_.get<Cfg>(), layer));
    });
  }
}

void PlasticityFeature::sizeScratchpads(LTS::Storage& cells) {
  if (parameters_.enabled) {
    sizePlasticityScratchpads(cells);
  }
}

void PlasticityFeature::recordBatches(LTS::Storage& cells) {
  if (parameters_.enabled) {
    recordPlasticity(cells);
  }
}

void PlasticityFeature::registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                                           LTS::Storage& cells) {
  LTSPlasticity::registerCheckpointVariables(checkpoint, cells);
}

} // namespace seissol::kernels
