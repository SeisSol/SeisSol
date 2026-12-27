// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitModel.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/PointGenerators.h"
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
#include "Simulation/InitProcedure/Internal/Boundary.h"
#include "Simulation/InitProcedure/Internal/ConfigBoundaryCheck.h"
#include "Simulation/InitProcedure/Internal/FaceTypeCheck.h"
#include "Simulation/MemoryManager.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h" // IWYU pragma: keep
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/CellLocalMatrices.h"
#include "WavePropagation/Setup/DeviceBatches.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utils/logger.h>
#include <variant>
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
  parameterDB.evaluate(*seissol::data::buildReader(fileName, {"x", "y", "z"}, easi), *queryGen);
  return vectorDB;
}

/// Fits the materials `sets`, one set per material file, as the parameters `wavePropagation` ask.
template <typename MaterialT>
void initializeAll(std::vector<std::vector<MaterialT>>& sets,
                   const parameters::WavePropagationParameters& wavePropagation) {
  for (auto& materials : sets) {
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < materials.size(); ++i) {
      materials[i].initialize(wavePropagation);
    }
  }
}

/// The material of the cells `cells` at the points `points` of each of their faces (see
/// FacePointGenerator), per material file of the simulations.
template <typename MaterialT>
std::vector<std::vector<MaterialT>>
    materialAtFaces(seissol::SeisSol& seissolInstance,
                    const seissol::initializer::CellToVertexArray& cells,
                    const seissol::initializer::FacePoints& points) {
  const auto& seissolParams = seissolInstance.parameters();
  const auto generator = std::make_shared<seissol::initializer::FacePointGenerator>(cells, points);
  std::vector<std::vector<MaterialT>> sets;
  for (const auto& file :
       parameters::SimulationFiles(seissolParams.model.materialFileNames).files) {
    sets.push_back(queryDB<MaterialT>(generator, file, seissolInstance.easi()));
  }
  initializeAll(sets, seissolParams.wavePropagation);
  return sets;
}

/// Sets the materials of the cells of the configuration `Cfg`. The cells of the mesh are given by
/// `ctv`, the ghost cells following the inner ones from `ghostOffset` on; `cells` are the ones of
/// the configuration, in increasing order. The material file is queried for them only, since
/// another material need not be defined in the groups of the other cells. Where the run samples
/// the material inside the cells, it sets those samples as well (LTS::NodalMaterialData), and where
/// the faces carry their flux at their points (NodalFlux), it queries the material there into
/// `faceSamples`.
template <typename Cfg>
void initializeCellMaterialOfConfig(
    seissol::SeisSol& seissolInstance,
    const seissol::initializer::CellToVertexArray& ctv,
    const std::vector<std::size_t>& cells,
    std::size_t ghostOffset,
    const std::unordered_map<int, std::vector<unsigned>>& ghostIdxMap,
    FaceSamples& faceSamples) {
  using MaterialT = seissol::model::MaterialOf<Cfg>;
  const auto& seissolParams = seissolInstance.parameters();
  const auto& meshReader = seissolInstance.meshReader();
  initializer::MemoryManager& memoryManager = seissolInstance.memoryManager();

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
  const auto& simulationSettings = memoryManager.simulationSettings();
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

  // A second sample set, at the points inside the cells the material is sampled at. The
  // homogenized material a cell carries is an effective medium and not the mean of these, so the
  // two are asked for separately rather than derived from one another.
  std::vector<std::vector<MaterialT>> nodalMaterialsDB;
  if (seissolParams.wavePropagation.materialNodal) {
    const auto nodalQueryGen = std::make_shared<seissol::initializer::NodalPointGenerator>(
        ctvOfConfig, seissol::initializer::materialPoints<Cfg>());
    for (const auto& materialFile : materialFiles.files) {
      nodalMaterialsDB.push_back(
          queryDB<MaterialT>(nodalQueryGen, materialFile, seissolInstance.easi()));
    }
  }

  // The material where the faces need it, asked for there rather than taken from the samples
  // inside the cells: the flux of a face is integrated at points of its own, and the two cells
  // sharing a face each see the material of their own side there.
  if constexpr (NodalMaterial<Cfg>) {
    faceSamples.of<Cfg>().flux = materialAtFaces<MaterialT>(
        seissolInstance, ctvOfConfig, seissol::initializer::fluxPoints<Cfg>());
  }

  initializeAll(materialsDB, seissolParams.wavePropagation);
  initializeAll(nodalMaterialsDB, seissolParams.wavePropagation);
  // the samples of the cell `queried` among the queried ones with the material file `file`
  const auto samplesOf = [&](std::size_t file, std::size_t queried) {
    return &nodalMaterialsDB[file][queried * LTS::MaterialNodes<Cfg>];
  };

  logDebug() << "Setting cell materials in the storage (for interior and copy layers).";

  for (auto& layer : memoryManager.ltsStorage().leaves()) {
    if (layer.getIdentifier().config != configIdOf<Cfg>()) {
      continue;
    }

    const auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    auto* materialDataArray = layer.var<LTS::MaterialData>(Cfg());
    auto* nodalMaterialArray =
        nodalMaterialsDB.empty() ? nullptr : layer.var<LTS::NodalMaterialData>(Cfg());
    auto& cellOf = faceSamples.cellOf.at(layer.id());
    auto& fileOf = faceSamples.fileOf.at(layer.id());
    cellOf.resize(layer.size());
    fileOf.resize(layer.size());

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
        const auto file = materialOfCopy(localSecondaryInformation.copyId);
        const auto queried = position(materialGhostIdx + ghostOffset);
        const auto& localMaterial = materialsDB[file][queried];
        initAssign(materialData, localMaterial);
        cellOf[cell] = queried;
        fileOf[cell] = file;

        if (nodalMaterialArray != nullptr) {
          // the samples of a ghost cell, for a fault face whose other side is on another rank; they
          // come from the same query, which covers the ghost cells already
          const auto* sampled = samplesOf(file, queried);
          for (std::size_t node = 0; node < LTS::MaterialNodes<Cfg>; ++node) {
            initAssign(nodalMaterialArray[cell][node], sampled[node]);
          }
        }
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
        const auto file = materialOfCopy(localSecondaryInformation.copyId);
        const auto queried = position(meshId);
        const auto& localMaterial = materialsDB[file][queried];
        const auto& localCellInformation = cellInformation[cell];
        cellOf[cell] = queried;
        fileOf[cell] = file;

        if (nodalMaterialArray != nullptr) {
          const auto* sampled = samplesOf(file, queried);
          for (std::size_t node = 0; node < LTS::MaterialNodes<Cfg>; ++node) {
            initAssign(nodalMaterialArray[cell][node], sampled[node]);
          }
        }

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
            material.neighbor[side] = materialAt(memoryManager.ltsStorage(),
                                                 localSecondaryInformation.faceNeighbors[side]);
          } else {
            // otherwise, use the material from the own cell
            material.neighbor[side] = material.local;
          }
        }
      }
    }
  }
}

/// Queries the material of those cells of the configuration `Cfg` again that are next to a cell of
/// another configuration whose faces carry their flux at other points (FaceSamplesOf::
/// atOtherPoints), at the points of that cell. The cells of the configuration are given as in
/// initializeCellMaterialOfConfig, which has set `faceSamples` up for all configurations before.
template <typename Cfg>
void sampleAtPointsOfNeighbors(seissol::SeisSol& seissolInstance,
                               const seissol::initializer::CellToVertexArray& ctv,
                               const std::vector<std::size_t>& cells,
                               FaceSamples& faceSamples) {
  if constexpr (NodalMaterial<Cfg>) {
    // by the number of points of a face: the points, and which of the queried cells need them
    struct Request {
      seissol::initializer::FacePoints points;
      std::set<std::size_t> queried;
    };
    std::map<std::size_t, Request> requests;
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (NodalMaterial<NeighborCfg> &&
                    FluxFaceNodes<NeighborCfg> != FluxFaceNodes<Cfg>) {
        std::set<std::size_t> queried;
        for (const auto& layer : seissolInstance.memoryManager().ltsStorage().leaves(Ghost)) {
          if (layer.getIdentifier().config != configIdOf<NeighborCfg>()) {
            continue;
          }
          const auto* cellInformation = layer.var<LTS::CellInformation>();
          const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
          for (std::size_t cell = 0; cell < layer.size(); ++cell) {
            for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
              if (isInternalFaceType(cellInformation[cell].faceTypes[side]) &&
                  cellInformation[cell].neighborConfigIds[side] == configIdOf<Cfg>()) {
                const auto position = secondaryInformation[cell].faceNeighbors[side];
                queried.insert(faceSamples.cellOf.at(position.color).at(position.cell));
              }
            }
          }
        }
        // on all ranks if on any, as in initializeCellMaterial
        if (seissol::Mpi::mpi.allreduce(!queried.empty(), MPI_LOR)) {
          auto& request = requests[FluxFaceNodes<NeighborCfg>];
          request.points = seissol::initializer::fluxPoints<NeighborCfg>();
          request.queried.merge(queried);
        }
      }
    });

    auto& samples = faceSamples.of<Cfg>();
    for (const auto& [pointCount, request] : requests) {
      auto& others = samples.atOtherPoints[pointCount];
      std::vector<std::size_t> sampledCells;
      sampledCells.reserve(request.queried.size());
      for (const auto queried : request.queried) {
        others.cellOf[queried] = sampledCells.size();
        sampledCells.push_back(cells[queried]);
      }
      others.flux = materialAtFaces<typename FaceSamplesOf<Cfg>::MaterialT>(
          seissolInstance,
          seissol::initializer::CellToVertexArray::subset(ctv, sampledCells),
          request.points);
    }
  }
}

FaceSamples initializeCellMaterial(seissol::SeisSol& seissolInstance) {
  const auto& meshReader = seissolInstance.meshReader();
  initializer::MemoryManager& memoryManager = seissolInstance.memoryManager();
  FaceSamples faceSamples;
  const auto layerCount = memoryManager.ltsStorage().getColorMap().size();
  faceSamples.cellOf.resize(layerCount);
  faceSamples.fileOf.resize(layerCount);

  // unpack ghost layer (merely a re-ordering operation, since the CellToVertexArray right now
  // requires an vector there)
  std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>> ghostVertices;
  std::vector<int> ghostGroups;
  std::vector<std::uint8_t> ghostVariants;
  std::vector<std::uint8_t> ghostLowerOrders;
  std::vector<double> ghostSlowdowns;
  // where the cells may be curved, the ghost cells are, so that a face across ranks is sampled
  // where it is from both sides
  std::vector<std::vector<CoordinateT>> ghostNodes;
  std::unordered_map<int, std::vector<unsigned>> ghostIdxMap;
  for (const auto& neighbor : meshReader.getGhostlayerMetadata()) {
    ghostIdxMap[neighbor.first].reserve(neighbor.second.size());
    for (std::size_t index = 0; index < neighbor.second.size(); ++index) {
      const auto& metadata = neighbor.second[index];
      ghostIdxMap[neighbor.first].push_back(ghostVertices.size());
      auto& vertices = ghostVertices.emplace_back();
      for (size_t i = 0; i < Cell::NumVertices; ++i) {
        for (size_t j = 0; j < Cell::Dim; ++j) {
          vertices[i][j] = metadata.vertices[i][j];
        }
      }
      ghostGroups.push_back(metadata.group);
      ghostVariants.push_back(static_cast<std::uint8_t>(metadata.variant));
      ghostLowerOrders.push_back(static_cast<std::uint8_t>(metadata.lowerOrder));
      ghostSlowdowns.push_back(metadata.slowdown);
      if (meshReader.geometryOrder() > 1) {
        ghostNodes.emplace_back(meshReader.ghostCellNodes(neighbor.first, index));
      }
    }
  }

  // material retrieval for copy+interior layers
  const auto ctvInner = seissol::initializer::CellToVertexArray::fromMeshReader(meshReader);
  auto ctvGhost = seissol::initializer::CellToVertexArray::fromVectors(
      ghostVertices, ghostGroups, meshReader.geometryOrder(), ghostNodes);
  if (std::ranges::any_of(ghostSlowdowns, [](double slowdown) { return slowdown != 1.0; })) {
    ctvGhost.slowdown = [&](std::size_t ghost) { return ghostSlowdowns[ghost]; };
  }
  const auto ctv = seissol::initializer::CellToVertexArray::join({ctvInner, ctvGhost});
  const auto ghostOffset = ctvInner.size;

  // every configuration that some cells compute in sets the materials of its cells, which are
  // the ones of its mesh groups
  const auto& runConfigs = seissolInstance.parameters().runConfigs;
  // the configuration of every cell, the ghost cells after the others: the one of its mesh group,
  // or a companion of it (Element::variant), or one of a lower order (Element::lowerOrder)
  std::vector<ConfigId> cellConfigs(ctv.size);
  for (std::size_t cell = 0; cell < ghostOffset; ++cell) {
    const auto& element = meshReader.getElements()[cell];
    cellConfigs[cell] = runConfigs.configOfCell(element.group, element.variant, element.lowerOrder);
  }
  for (std::size_t ghost = 0; ghost < ghostVariants.size(); ++ghost) {
    cellConfigs[ghostOffset + ghost] =
        runConfigs.configOfCell(ghostGroups[ghost], ghostVariants[ghost], ghostLowerOrders[ghost]);
  }
  std::vector<std::vector<std::size_t>> cellsOfConfig(std::variant_size_v<ConfigVariant>);
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    bool hasCells = false;
    for (const auto& layer : memoryManager.ltsStorage().leaves()) {
      hasCells =
          hasCells || (layer.getIdentifier().config == configIdOf<Cfg>() && layer.size() > 0);
    }
    // a rank without cells of the configuration asks for no point, but it opens the models as the
    // others do: ASAGI opens a file on all ranks together where it shares the data among them
    if (seissol::Mpi::mpi.allreduce(hasCells, MPI_LOR)) {
      auto& cells = cellsOfConfig[configIdOf<Cfg>()];
      for (std::size_t cell = 0; cell < ctv.size; ++cell) {
        if (cellConfigs[cell] == configIdOf<Cfg>()) {
          cells.push_back(cell);
        }
      }
      initializeCellMaterialOfConfig<Cfg>(
          seissolInstance, ctv, cells, ghostOffset, ghostIdxMap, faceSamples);
    }
  });
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    sampleAtPointsOfNeighbors<Cfg>(
        seissolInstance, ctv, cellsOfConfig[configIdOf<Cfg>()], faceSamples);
  });
  return faceSamples;
}

void initializeCellMatrices(seissol::SeisSol& seissolInstance, const FaceSamples& faceSamples) {
  const auto& seissolParams = seissolInstance.parameters();

  // \todo Move this to some common initialization place
  const auto& meshReader = seissolInstance.meshReader();
  auto& memoryManager = seissolInstance.memoryManager();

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

  // the boundary mappings carry the Dirichlet map, which the flux solvers absorb
  seissol::initializer::initializeBoundaryMappings(meshReader,
                                                   dirichletConditions,
                                                   boundaryFiles.fileOfSimulation,
                                                   memoryManager.ltsStorage(),
                                                   memoryManager.boundaryStorages());

  seissol::initializer::initializeCellLocalMatrices(meshReader,
                                                    memoryManager.ltsStorage(),
                                                    &memoryManager.boundaryStorages(),
                                                    memoryManager.clusterLayout(),
                                                    seissolParams.wavePropagation,
                                                    faceSamples);

  // what the features take from the model, e.g. the matrices of the faces of the faults
  for (auto& feature : seissolInstance.features()) {
    feature->initModel(meshReader, memoryManager.ltsStorage(), memoryManager.backmap());
  }

  if constexpr (isDeviceOn()) {
    // the batches of the wave propagation, and those of the features
    recordWavePropagation(memoryManager.ltsStorage(),
                          seissolParams.wavePropagation.gravitationalAcceleration,
                          &memoryManager.boundaryStorages(),
                          &memoryManager.surfaceStorage());
    for (auto& feature : seissolInstance.features()) {
      feature->recordBatches(memoryManager.ltsStorage());
    }
  }
}

void initializeMemoryLayout(seissol::SeisSol& seissolInstance) {

  // set up scratchpads for WP (i.e. mostly for boundary conditions).
  // has to happen after the buckets/buffers are initialized.

  if constexpr (isDeviceOn()) {

    auto& ltsStorage = seissolInstance.memoryManager().ltsStorage();

    sizeWavePropagationScratchpads(ltsStorage);
    for (auto& feature : seissolInstance.features()) {
      feature->sizeScratchpads(ltsStorage);
    }
    ltsStorage.allocateScratchPads(useScratchpadPerLayer(seissolInstance.env()) ||
                                           useConcurrentClusters(seissolInstance.env())
                                       ? initializer::ScratchpadSharing::PerLayer
                                       : initializer::ScratchpadSharing::Shared);
  }

  auto& mm = seissolInstance.memoryManager();

  // (the storages of the faces of the boundary conditions are laid out with the cells, see
  // initLayout)
  internal::initSurfaceStorage(
      mm.surfaceStorage(), mm.ltsStorage(), seissolInstance.freeSurfaceIntegrator());
}

} // namespace

void initModel(seissol::SeisSol& seissolInstance) {
  SCOREP_USER_REGION("init_model", SCOREP_USER_REGION_TYPE_FUNCTION);

  logInfo() << "Begin init model.";

  // Call the pre mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PreModel>();

  seissol::Stopwatch watch;
  watch.start();

  // these four methods need to be called in this order.
  logInfo() << "Model info:";
  const auto& runConfigs = seissolInstance.parameters().runConfigs;
  const auto chosen = runConfigs.configs();
  const auto configs = runConfigs.configsWithCompanions();
  if (configs.size() == 1) {
    logInfo() << "Configuration:" << configName(configValue(runConfigs.config)).c_str();
  } else {
    // numbered as in the output
    const std::map<int, ConfigId> groupConfigs(runConfigs.groupConfigs.begin(),
                                               runConfigs.groupConfigs.end());
    for (std::size_t i = 0; i < chosen.size(); ++i) {
      std::string groups;
      for (const auto& [group, config] : groupConfigs) {
        if (config == chosen[i]) {
          groups += " " + std::to_string(group);
        }
      }
      std::string cells;
      if (i == 0) {
        cells = "the mesh groups without one of their own" + groups;
      } else if (!groups.empty()) {
        cells = "the mesh groups" + groups;
      }
      // the ones it is a lower order of
      std::string higher;
      for (std::size_t j = 0; j < chosen.size(); ++j) {
        const auto lower = runConfigs.lowerConfigs(chosen[j]);
        if (std::ranges::find(lower, chosen[i]) != lower.end()) {
          higher += (higher.empty() ? "" : ", ") + std::to_string(j);
        }
      }
      if (!higher.empty()) {
        cells +=
            (cells.empty() ? "the cells of configuration " : " and the cells of configuration ") +
            higher + " that its order is enough for";
      }
      logInfo() << "Configuration" << i << ":" << configName(configValue(chosen[i])).c_str()
                << "for" << cells.c_str();
    }
    // the companions, for the cells that need their operator (see closeVariants)
    for (std::size_t i = chosen.size(); i < configs.size(); ++i) {
      std::string of;
      for (std::size_t j = 0; j < chosen.size(); ++j) {
        if (baseConfig(chosen[j]) == baseConfig(configs[i])) {
          of += (of.empty() ? "" : ", ") + std::to_string(j);
        }
      }
      logInfo() << "Configuration" << i << ":" << configName(configValue(configs[i])).c_str()
                << "for the cells of configuration" << of.c_str() << "that need its operator";
    }
  }
  logInfo() << "Plasticity:" << (seissolInstance.parameters().plasticity.enabled ? "on" : "off");
  logInfo() << "Flux:"
            << parameters::fluxToString(seissolInstance.parameters().wavePropagation.flux).c_str();
  logInfo() << "Flux near fault:"
            << parameters::fluxToString(seissolInstance.parameters().wavePropagation.fluxNearFault)
                   .c_str();

  internal::checkConfigBoundaries(seissolInstance.memoryManager().ltsStorage());

  // init cell materials (needs LTS, to place the material in; this part was translated from
  // FORTRAN)
  logInfo() << "Initialize cell material parameters.";
  const auto faceSamples = initializeCellMaterial(seissolInstance);

  // whether the cells can have their faces depends on their material as well
  internal::checkFaceTypeSupport(seissolInstance.memoryManager().ltsStorage(),
                                 seissolInstance.parameters().initialization.type);

  // init memory layout (needs cell material values to initialize e.g. displacements correctly)
  logInfo() << "Initialize Memory layout.";
  initializeMemoryLayout(seissolInstance);

  // init cell matrices
  logInfo() << "Initialize cell-local matrices.";
  initializeCellMatrices(seissolInstance, faceSamples);

  auto& summary = seissolInstance.runSummary();
  summary.setRankValue("initModel", watch.pause());
  summary["time"]["init"]["model"] = monitoring::toJson(watch.printTime("Model initialized in:"));

  // Call the post mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PostModel>();

  logInfo() << "End init model.";
}

} // namespace seissol::initializer::initprocedure
