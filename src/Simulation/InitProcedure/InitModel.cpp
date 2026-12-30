// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitModel.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Simulation/InitProcedure/Internal/ConfigBoundaryCheck.h"
#include "Simulation/InitProcedure/Internal/FaceTypeCheck.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/AttenuationReport.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h" // IWYU pragma: keep
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/Relaxation.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Setup/Engine.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::initprocedure {

namespace {

// The material of the cell at `position`, which holds it in its own configuration. A function of
// its own rather than part of the body of the loop over the cells: with the lambda in an OpenMP
// loop, NVHPC 24.9 runs it wrongly with several threads.
model::Material* materialAt(LTS::Storage& storage, const StoragePosition& position) {
  model::Material* material = nullptr;
  const auto config = storage.layer(position.color).getIdentifier().config;
  dispatchConfig(config,
                 [&](auto cfg) { material = &storage.lookup<LTS::MaterialData>(cfg, position); });
  return material;
}

template <typename T>
std::vector<T> queryDB(const std::shared_ptr<seissol::initializer::QueryGenerator>& queryGen,
                       const std::string& fileName,
                       const seissol::data::EasiContext& easi) {
  std::vector<T> vectorDB;
  seissol::initializer::MaterialParameterDB<T> parameterDB;
  parameterDB.setMaterialVector(&vectorDB);
  const auto model = seissol::data::buildReader(fileName, {"x", "y", "z"}, easi);
  std::string optional;
  for (const auto& name : seissol::initializer::suppliedOptionalParameters<T>(
           seissol::data::suppliedParameters(*model))) {
    optional += (optional.empty() ? "" : ", ") + name;
  }
  if (!optional.empty()) {
    logInfo() << "The material has optional parameters:" << optional.c_str();
  }
  parameterDB.evaluate(*model, *queryGen);
  return vectorDB;
}

/// Sets the materials of the cells of the configuration `Cfg`. The cells of the mesh are given by
/// `ctv`, the ghost cells following the inner ones from `ghostOffset` on; `cells` are the ones of
/// the configuration, in increasing order. The material file is queried for them only, since
/// another material need not be defined in the groups of the other cells.
template <typename Cfg>
void initializeCellMaterialOfConfig(
    seissol::SeisSol& seissolInstance,
    const seissol::initializer::CellToVertexArray& ctv,
    const std::vector<std::size_t>& cells,
    std::size_t ghostOffset,
    const std::unordered_map<int, std::vector<unsigned>>& ghostIdxMap) {
  using MaterialT = seissol::model::MaterialOf<Cfg>;
  const auto& seissolParams = seissolInstance.parameters();
  const auto& meshReader = seissolInstance.meshReader();
  auto& engine = seissolInstance.engine();

  // the position of a cell of the mesh among the queried ones
  const bool allCells = cells.size() == ctv.size;
  const auto ctvOfConfig =
      allCells ? ctv : seissol::initializer::CellToVertexArray::subset(ctv, cells);
  std::vector<std::size_t> positions;
  if (!allCells) {
    positions.resize(ctv.size);
    for (std::size_t i = 0; i < cells.size(); ++i) {
      positions[cells[i]] = i;
    }
  }
  const auto position = [&](std::size_t cell) { return allCells ? cell : positions[cell]; };

  // The material of every simulation, from each of their files once; a copy of the cells takes the
  // one of the simulations it holds, which all name the same file.
  const parameters::SimulationFiles materialFiles(seissolParams.model.materialFileNames);
  const auto& simulationSettings = engine.simulationSettings();
  const auto materialOfCopy = [&](std::size_t copy) {
    return materialFiles.fileOfSimulation[copy * simulationSettings.fusedCount];
  };
  const auto queryGen = seissol::initializer::getBestQueryGenerator<MaterialT>(
      seissolParams.wavePropagation.useCellHomogenizedMaterial, ctvOfConfig, Cfg::ConvergenceOrder);
  std::vector<std::vector<MaterialT>> materialsDB;
  materialsDB.reserve(materialFiles.files.size());
  for (const auto& materialFile : materialFiles.files) {
    materialsDB.push_back(queryDB<MaterialT>(queryGen, materialFile, seissolInstance.easi()));
  }

  for (auto& materials : materialsDB) {
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < materials.size(); ++i) {
      materials[i].initialize(seissolParams.wavePropagation);
    }
  }
  if constexpr (MaterialT::Mechanisms > 0) {
    const physics::FrequencyBand band{.central = seissolParams.wavePropagation.freqCentral,
                                      .ratio = seissolParams.wavePropagation.freqRatio};
    physics::reportAttenuation(seissolParams.runConfigs.configs().size() == 1
                                   ? std::string()
                                   : configName(configValue(configIdOf<Cfg>())),
                               MaterialT::Mechanisms,
                               band,
                               physics::summarizeAttenuation(materialsDB, band));
  }

  logDebug() << "Setting cell materials in the storage (for interior and copy layers).";

  for (auto& layer : engine.ltsStorage().leaves()) {
    if (layer.getIdentifier().config != configIdOf<Cfg>()) {
      continue;
    }

    const auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    auto* materialDataArray = layer.var<LTS::MaterialData>(Cfg());

    if (layer.getIdentifier().halo == HaloType::Ghost) {

#pragma omp parallel for schedule(static)
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        const auto& localSecondaryInformation = secondaryInformation[cell];
        const auto meshId = localSecondaryInformation.meshId;
        const auto& linear = meshReader.linearGhostlayer()[meshId];

        // the layer holds materials of exactly this type
        // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
        auto& materialData = materialDataArray[cell];

        const auto neighborRank = linear.rank;
        const auto neighborRankIdx = linear.inRankIndices[0];
        const auto materialGhostIdx = ghostIdxMap.at(neighborRank)[neighborRankIdx];
        const auto& localMaterial = materialsDB[materialOfCopy(localSecondaryInformation.copyId)]
                                               [position(materialGhostIdx + ghostOffset)];
        initAssign(materialData, localMaterial);
      }
    } else {
      auto* materialArray = layer.var<LTS::Material>();
      auto* energyDataArray = layer.var<LTS::EnergyData>(Cfg());

#pragma omp parallel for schedule(static)
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        // set the materials for the cell volume and its faces
        const auto& localSecondaryInformation = secondaryInformation[cell];
        const auto meshId = localSecondaryInformation.meshId;
        auto& material = materialArray[cell];
        const auto& localMaterial =
            materialsDB[materialOfCopy(localSecondaryInformation.copyId)][position(meshId)];
        const auto& localCellInformation = cellInformation[cell];

        // the layer holds materials of exactly this type
        // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
        auto& materialData = materialDataArray[cell];
        initAssign(materialData, localMaterial);
        material.local = &materialData;

        energyDataArray[cell] =
            model::EnergyCompute<MaterialT>::template initEnergyData<Cfg>(materialData);

        for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
          if (isInternalFaceType(localCellInformation.faceTypes[side])) {
            // use the neighbor face material info in case that we are not at a boundary
            material.neighbor[side] =
                materialAt(engine.ltsStorage(), localSecondaryInformation.faceNeighbors[side]);
          } else {
            // otherwise, use the material from the own cell
            material.neighbor[side] = material.local;
          }
        }
      }
    }
  }
}

void initializeCellMaterial(seissol::SeisSol& seissolInstance) {
  const auto& meshReader = seissolInstance.meshReader();
  auto& engine = seissolInstance.engine();

  // unpack ghost layer (merely a re-ordering operation, since the CellToVertexArray right now
  // requires an vector there); the vertices as the model sees them
  std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>> ghostVertices;
  std::vector<int> ghostGroups;
  std::unordered_map<int, std::vector<unsigned>> ghostIdxMap;
  for (const auto& neighbor : meshReader.getGhostlayerMetadata()) {
    ghostIdxMap[neighbor.first].reserve(neighbor.second.size());
    for (const auto& metadata : neighbor.second) {
      ghostIdxMap[neighbor.first].push_back(ghostVertices.size());
      auto& vertices = ghostVertices.emplace_back();
      for (size_t i = 0; i < Cell::NumVertices; ++i) {
        for (size_t j = 0; j < Cell::Dim; ++j) {
          vertices[i][j] = metadata.modelVertices[i][j];
        }
      }
      ghostGroups.push_back(metadata.group);
    }
  }

  // material retrieval for copy+interior layers
  const auto ctvInner = seissol::initializer::CellToVertexArray::fromMeshReader(meshReader);
  const auto ctvGhost =
      seissol::initializer::CellToVertexArray::fromVectors(ghostVertices, ghostGroups);
  const auto ctv = seissol::initializer::CellToVertexArray::join({ctvInner, ctvGhost});
  const auto ghostOffset = ctvInner.size;

  // every configuration that some cells compute in sets the materials of its cells, which are
  // the ones of its mesh groups
  const auto& runConfigs = seissolInstance.parameters().runConfigs;
  const bool singleConfig = runConfigs.configs().size() == 1;
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    bool hasCells = false;
    for (const auto& layer : engine.ltsStorage().leaves()) {
      hasCells =
          hasCells || (layer.getIdentifier().config == configIdOf<Cfg>() && layer.size() > 0);
    }
    // a rank without cells of the configuration asks for no point, but it opens the models as the
    // others do: ASAGI opens a file on all ranks together where it shares the data among them
    if (Mpi::mpi.allreduce(hasCells, MPI_LOR)) {
      std::vector<std::size_t> cells;
      for (std::size_t cell = 0; cell < ctv.size; ++cell) {
        if (singleConfig ||
            runConfigs.configOfGroup(ctv.elementGroups(cell)) == configIdOf<Cfg>()) {
          cells.push_back(cell);
        }
      }
      initializeCellMaterialOfConfig<Cfg>(seissolInstance, ctv, cells, ghostOffset, ghostIdxMap);
    }
  });
}

/// What the engine of the run takes of the model besides the materials of its cells.
solver::EngineModel engineModel(seissol::SeisSol& seissolInstance) {
  const auto& seissolParams = seissolInstance.parameters();

  // the Dirichlet conditions of the simulations of the run, from each of their files once
  const parameters::SimulationFiles boundaryFiles(seissolParams.model.boundaryFileNames);
  std::vector<std::optional<DirichletCondition>> dirichletConditions(boundaryFiles.files.size());
  for (std::size_t i = 0; i < boundaryFiles.files.size(); ++i) {
    if (!boundaryFiles.files[i].empty()) {
      dirichletConditions[i] =
          DirichletCondition(seissol::data::buildReader(
                                 boundaryFiles.files[i], {"x", "y", "z"}, seissolInstance.easi()),
                             seissolParams.runConfigs.configs());
    }
  }

  // the cells that SeisSol has put in front of the absorbing boundary are not of the model
  const auto isWritten = [&mesh = seissolInstance.meshReader(),
                          &layers = seissolParams.mesh.absorbingLayers](std::size_t cell) {
    const auto layer = mesh.layerOf(mesh.getElements()[cell], layers);
    return !layer.has_value() || layer->output;
  };

  return solver::EngineModel{.dirichletConditions = std::move(dirichletConditions),
                             .conditionOfSimulation = boundaryFiles.fileOfSimulation,
                             .isWritten = isWritten};
}

} // namespace

void initModel(seissol::SeisSol& seissolInstance) {
  SCOREP_USER_REGION("init_model", SCOREP_USER_REGION_TYPE_FUNCTION);

  logInfo() << "Begin init model.";

  // Call the pre mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PreModel>();

  seissol::Stopwatch watch;
  watch.start();

  logInfo() << "Model info:";
  const auto& runConfigs = seissolInstance.parameters().runConfigs;
  const auto configs = runConfigs.configs();
  if (configs.size() == 1) {
    logInfo() << "Configuration:" << configName(configValue(runConfigs.config)).c_str();
  } else {
    // numbered as in the output
    const std::map<int, ConfigId> groupConfigs(runConfigs.groupConfigs.begin(),
                                               runConfigs.groupConfigs.end());
    for (std::size_t i = 0; i < configs.size(); ++i) {
      std::string groups = i == 0 ? "the mesh groups without one of their own" : "the mesh groups";
      for (const auto& [group, config] : groupConfigs) {
        if (config == configs[i]) {
          groups += " " + std::to_string(group);
        }
      }
      logInfo() << "Configuration" << i << ":" << configName(configValue(configs[i])).c_str()
                << "for" << groups.c_str();
    }
  }
  logInfo() << "Plasticity:" << (seissolInstance.parameters().plasticity.enabled ? "on" : "off");
  logInfo() << "Sponge:" << (seissolInstance.parameters().sponge.enabled() ? "on" : "off");
  const auto& wavePropagation = seissolInstance.parameters().wavePropagation;
  logInfo() << "Flux:" << wavePropagation.flux.describe().c_str();
  logInfo() << "Flux near fault:" << wavePropagation.fluxNearFault.describe().c_str();

  auto& engine = seissolInstance.engine();
  internal::checkConfigBoundaries(engine.ltsStorage());

  // the materials of the cells, which have their places in the storage already
  logInfo() << "Initialize cell material parameters.";
  initializeCellMaterial(seissolInstance);

  // needs the cell materials: the free surface with gravity takes a cell without shear modulus
  internal::checkFaceTypeSupport(engine.ltsStorage(),
                                 seissolInstance.parameters().initialization.type);

  // what the kernels take from the materials, and the rest of the model
  engine.initModel(engineModel(seissolInstance));

  auto& summary = seissolInstance.runSummary();
  summary.setRankValue("initModel", watch.pause());
  summary["time"]["init"]["model"] = monitoring::toJson(watch.printTime("Model initialized in:"));

  // Call the post mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PostModel>();

  logInfo() << "End init model.";
}

} // namespace seissol::initializer::initprocedure
