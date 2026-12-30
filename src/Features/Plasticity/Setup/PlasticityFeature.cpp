// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityFeature.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PointGenerators.h"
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
#include "Features/Plasticity/Solver/PlasticityRecorder.h"
#include "Features/Plasticity/Solver/PlasticityStage.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/Storage.h"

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

/**
 * Sets the parameters of the plasticity of the cells of the configuration `Cfg` in `cells`: queries
 * the easi files `files` at the nodes of the plasticity of the cells of the mesh `ctv` that the
 * configuration holds (or at their barycenters, unless `parameters.pointwise`), each file once,
 * with `loader`; the material as `materialSource` says.
 */
template <typename Cfg>
void initPlasticityOfConfig(LTS::Storage& cells,
                            const initializer::CellToVertexArray& ctv,
                            const initializer::parameters::SimulationFiles& files,
                            const initializer::MaterialSource& materialSource,
                            const data::ModelLoader& loader,
                            const initializer::parameters::PlasticityParameters& parameters) {
  using MaterialT = model::MaterialOf<Cfg>;
  const bool pointwise = parameters.pointwise;
  constexpr auto PointCount = model::PlasticityData<Cfg>::PointCount;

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
  const auto cellsOfConfig = initializer::CellToVertexArray::subset(ctv, meshIds);

  const auto generator = std::make_shared<initializer::NodalPointGenerator>(
      cellsOfConfig, initializer::plasticityPoints<Cfg>(), pointwise);
  std::vector<std::vector<model::Plasticity>> parametersAtNodes(files.files.size());
  for (std::size_t i = 0; i < parametersAtNodes.size(); ++i) {
    initializer::MaterialParameterDB<model::Plasticity> parameterDB;
    parameterDB.setMaterialVector(&parametersAtNodes[i]);
    parameterDB.evaluate(*loader(files.files[i], {"x", "y", "z"}), *generator);
    if (!std::ranges::all_of(parametersAtNodes[i], [](const model::Plasticity& parameters) {
          return parameters.tensionCutoff >= 0;
        })) {
      logError() << "The tension cutoff (tensionCutoff) in" << files.files[i]
                 << "has to be positive or zero everywhere: it is the largest mean stress in"
                 << "tension that a solid with plasticity bears.";
    }
  }

  // The material the plastic strain is formed with, where it varies inside a cell: asked for at the
  // points the plastic strain lives on, unless those are the samples already.
  const bool atSamples = initializer::samePoints(initializer::plasticityPoints<Cfg>(),
                                                 initializer::materialPoints<Cfg>());
  const initializer::parameters::SimulationFiles materialFiles(materialSource.files);
  std::vector<std::vector<MaterialT>> materialsAtNodes;
  if (materialSource.sampled && !atSamples) {
    const auto materialGenerator = std::make_shared<initializer::NodalPointGenerator>(
        cellsOfConfig, initializer::plasticityMaterialPoints<Cfg>());
    materialsAtNodes.resize(materialFiles.files.size());
    for (std::size_t i = 0; i < materialsAtNodes.size(); ++i) {
      initializer::MaterialParameterDB<MaterialT> parameterDB;
      parameterDB.setMaterialVector(&materialsAtNodes[i]);
      parameterDB.evaluate(*loader(materialFiles.files[i], {"x", "y", "z"}), *materialGenerator);
#pragma omp parallel for schedule(static)
      for (std::size_t j = 0; j < materialsAtNodes[i].size(); ++j) {
        materialsAtNodes[i][j].initialize(materialSource.wavePropagation);
      }
    }
  }

  const std::size_t pointsPerCell = pointwise ? PointCount : 1;
  for (auto& layer : cells.leaves(Ghost)) {
    if (layer.getIdentifier().config != configIdOf<Cfg>()) {
      continue;
    }
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const auto* materials = layer.var<LTS::Material>();
    const auto* nodalMaterials =
        materialSource.sampled ? layer.var<LTS::NodalMaterialData>(Cfg()) : nullptr;
    auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg());

#pragma omp parallel for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto& information = secondaryInformation[cell];
      // the copy of the cell holds the simulations from copyId * NumSimulations on
      const auto firstSimulation = information.copyId * Cfg::NumSimulations;
      std::array<const model::Plasticity*, Cfg::NumSimulations> localPlasticity{};
      for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
        const auto simulation = (firstSimulation + i) % files.fileOfSimulation.size();
        localPlasticity[i] = &parametersAtNodes[files.fileOfSimulation[simulation]]
                                               [positions[information.meshId] * pointsPerCell];
      }

      // the material at the nodes
      std::array<const MaterialT*, PointCount> localMaterials{};
      if (!materialSource.sampled) {
        localMaterials.fill(static_cast<const MaterialT*>(materials[cell].local));
      } else {
        const auto file =
            materialFiles.fileOfSimulation[firstSimulation % materialFiles.fileOfSimulation.size()];
        // (the samples of the cell are the same points in the same order, so as many of them)
        const auto* sampled =
            atSamples ? nodalMaterials[cell].data()
                      : &materialsAtNodes[file][positions[information.meshId] * PointCount];
        for (std::size_t node = 0; node < PointCount; ++node) {
          localMaterials[node] = &sampled[node];
        }
      }
      initializer::initAssign(
          plasticity[cell],
          model::PlasticityData<Cfg>(
              localPlasticity, localMaterials, pointwise, parameters.attenuationStrain));
    }
  }
}

} // namespace

PlasticityFeature::PlasticityFeature(RunContext& run,
                                     initializer::parameters::PlasticityParameters parameters,
                                     std::vector<std::string> files,
                                     initializer::MaterialSource materialSource,
                                     GlobalDataStore& globalData,
                                     LTS::Storage& cells,
                                     const geometry::MeshReader& mesh)
    : run_(run), parameters_(std::move(parameters)), files_(std::move(files)),
      materialSource_(std::move(materialSource)), globalData_(globalData),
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
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      initPlasticityOfConfig<Cfg>(cells, ctv, files, materialSource_, loader, parameters_);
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
