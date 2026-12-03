// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitModel.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Parallel/Helper.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureMatrices.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/TimeMirror/Solver/InstantaneousTimeMirrorManager.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/Model/FaceSamples.h"
#include "Simulation/Estimator.h"
#include "Simulation/InitProcedure/Internal/Boundary.h"
#include "Simulation/InitProcedure/Internal/FaceTypeCheck.h"
#include "Simulation/InitProcedure/Internal/Recording.h"
#include "Simulation/InitProcedure/Internal/Scratchpads.h"
#include "Simulation/MemoryManager.h"
#include "Simulation/ParameterDB.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/CellLocalMatrices.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utils/env.h>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::initializer::initprocedure {

namespace {

using MaterialT = seissol::model::MaterialT;
using Plasticity = seissol::model::Plasticity;

template <typename T>
std::vector<T> queryDB(const std::shared_ptr<seissol::initializer::QueryGenerator>& queryGen,
                       const std::string& fileName) {
  std::vector<T> vectorDB;
  seissol::initializer::MaterialParameterDB<T> parameterDB;
  parameterDB.setMaterialVector(&vectorDB);
  parameterDB.evaluateModel(fileName, *queryGen);
  return vectorDB;
}

FaceSamples initializeCellMaterial(seissol::SeisSol& seissolInstance) {
  const auto& seissolParams = seissolInstance.parameters();
  const auto& meshReader = seissolInstance.meshReader();
  initializer::MemoryManager& memoryManager = seissolInstance.memoryManager();

  // unpack ghost layer (merely a re-ordering operation, since the CellToVertexArray right now
  // requires an vector there)
  std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>> ghostVertices;
  std::vector<int> ghostGroups;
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
      if (meshReader.geometryOrder() > 1) {
        ghostNodes.emplace_back(meshReader.ghostCellNodes(neighbor.first, index));
      }
    }
  }

  // just a helper function for better readability
  const auto getBestQueryGenerator = [&](const seissol::initializer::CellToVertexArray& ctvArray) {
    return seissol::initializer::getBestQueryGenerator(
        seissolParams.model.useCellHomogenizedMaterial, ctvArray);
  };

  // material retrieval for copy+interior layers
  const auto ctvInner = seissol::initializer::CellToVertexArray::fromMeshReader(meshReader);
  const auto ctvGhost = seissol::initializer::CellToVertexArray::fromVectors(
      ghostVertices, ghostGroups, meshReader.geometryOrder(), ghostNodes);
  const auto ctv = seissol::initializer::CellToVertexArray::join({ctvInner, ctvGhost});
  const auto ghostOffset = ctvInner.size;

  const auto queryGen = getBestQueryGenerator(ctv);
  auto materialsDB = queryDB<MaterialT>(queryGen, seissolParams.model.materialFileName);

  // a second sample set, at the nodal points of the volume basis. The
  // homogenized material a cell carries is an effective medium and not the
  // mean of these, so the two are asked for separately rather than derived
  // from one another.
  std::vector<MaterialT> nodalMaterialsDB;
  if (seissolParams.model.materialNodal) {
    nodalMaterialsDB = queryDB<MaterialT>(
        std::make_shared<NodalPointGenerator>(ctv, NodalPointGenerator::materialPoints()),
        seissolParams.model.materialFileName);
  }

  // The material where the faces need it, asked for there rather than taken from the samples
  // inside the cells: the flux of a face is integrated at points of its own, and the two cells
  // sharing a face each see the material of their own side there. The same for the two sides of a
  // fault face at the points of the fault rule.
  FaceSamples faceSamples;
  if constexpr (NodalFlux) {
    faceSamples.flux = queryDB<MaterialT>(
        std::make_shared<FacePointGenerator>(ctv, FacePointGenerator::fluxPoints()),
        seissolParams.model.materialFileName);
  }
  if constexpr (NodalMaterial) {
    faceSamples.fault = queryDB<MaterialT>(std::make_shared<FaultSidesGenerator>(meshReader),
                                           seissolParams.model.materialFileName);
    faceSamples.faultPoints = FaultSidesGenerator::pointsPerSide();
  }

  // plasticity (if needed)

  const auto plasticityPointwise = seissolParams.model.plasticityPointwise;

  std::array<std::vector<Plasticity>, seissol::multisim::NumSimulations> plasticityDB;

  if (seissolParams.model.plasticity) {

    // plasticity information is only needed on all interior+copy cells.
    for (size_t i = 0; i < seissol::multisim::NumSimulations; i++) {
      plasticityDB[i] =
          queryDB<Plasticity>(std::make_shared<NodalPointGenerator>(ctv, plasticityPointwise),
                              seissolParams.model.plasticityFileNames[i]);
    }
  }

  // The shear modulus the plastic strain is formed with, where the material varies inside a cell:
  // asked for at the points the plastic strain lives on, unless those are the samples already.
  const bool plasticityAtSamples = NodalPointGenerator::samePoints(
      NodalPointGenerator::plasticityPoints(), NodalPointGenerator::materialPoints());
  std::vector<MaterialT> plasticityMaterialsDB;
  if (seissolParams.model.plasticity && seissolParams.model.materialNodal && !plasticityAtSamples) {
    plasticityMaterialsDB = queryDB<MaterialT>(
        std::make_shared<NodalPointGenerator>(ctv, NodalPointGenerator::plasticityMaterialPoints()),
        seissolParams.model.materialFileName);
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < materialsDB.size(); ++i) {
    auto& cellMat = materialsDB[i];
    cellMat.initialize(seissolParams.model);
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < nodalMaterialsDB.size(); ++i) {
    nodalMaterialsDB[i].initialize(seissolParams.model);
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < plasticityMaterialsDB.size(); ++i) {
    plasticityMaterialsDB[i].initialize(seissolParams.model);
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < faceSamples.flux.size(); ++i) {
    faceSamples.flux[i].initialize(seissolParams.model);
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < faceSamples.fault.size(); ++i) {
    faceSamples.fault[i].initialize(seissolParams.model);
  }

  logDebug() << "Setting cell materials in the storage (for interior and copy layers).";

  faceSamples.cellOf.resize(memoryManager.ltsStorage().getColorMap().size());

  for (auto& layer : memoryManager.ltsStorage().leaves()) {
    auto* cellInformation = layer.var<LTS::CellInformation>();
    auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    auto* materialDataArray = layer.var<LTS::MaterialData>();
    auto& cellOf = faceSamples.cellOf.at(layer.id());
    cellOf.resize(layer.size());

    if (layer.getIdentifier().halo == HaloType::Ghost) {

#pragma omp parallel for schedule(static)
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        const auto& localSecondaryInformation = secondaryInformation[cell];
        const auto meshId = localSecondaryInformation.meshId;
        const auto& linear = meshReader.linearGhostlayer()[meshId];

        // explicitly use polymorphic pointer arithmetic here
        // NOLINTNEXTLINE
        auto& materialData = materialDataArray[cell];

        const auto neighborRank = linear.rank;
        const auto neighborRankIdx = linear.inRankIndices[0];
        const auto materialGhostIdx = ghostIdxMap.at(neighborRank)[neighborRankIdx];
        const auto& localMaterial = materialsDB[materialGhostIdx + ghostOffset];
        initAssign(materialData, localMaterial);
        cellOf[cell] = materialGhostIdx + ghostOffset;

        if (!nodalMaterialsDB.empty()) {
          // the samples of a ghost cell, for a fault face whose other side is
          // on another rank; they come from the same query, which covers the
          // ghost cells already
          auto* nodalMaterialArray = layer.var<LTS::NodalMaterialData>();
          const auto* sampled =
              &nodalMaterialsDB[(materialGhostIdx + ghostOffset) * LTS::MaterialNodes];
          for (std::size_t node = 0; node < LTS::MaterialNodes; ++node) {
            initAssign(nodalMaterialArray[cell][node], sampled[node]);
          }
        }
      }
    } else {
      auto* materialArray = layer.var<LTS::Material>();
      auto* nodalMaterialArray =
          nodalMaterialsDB.empty() ? nullptr : layer.var<LTS::NodalMaterialData>();
      auto* plasticityArray =
          seissolParams.model.plasticity ? layer.var<LTS::Plasticity>() : nullptr;
      auto* energyDataArray = layer.var<LTS::EnergyData>();

#pragma omp parallel for schedule(static)
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        // set the materials for the cell volume and its faces
        const auto& localSecondaryInformation = secondaryInformation[cell];
        const auto meshId = localSecondaryInformation.meshId;
        auto& material = materialArray[cell];
        const auto& localMaterial = materialsDB[meshId];
        const auto& localCellInformation = cellInformation[cell];

        // explicitly use polymorphic pointer arithmetic here
        // NOLINTNEXTLINE
        auto& materialData = materialDataArray[cell];
        initAssign(materialData, localMaterial);
        material.local = &materialData;
        cellOf[cell] = meshId;

        if (nodalMaterialArray != nullptr) {
          const auto* sampled =
              &nodalMaterialsDB[static_cast<std::size_t>(meshId) * LTS::MaterialNodes];
          for (std::size_t node = 0; node < LTS::MaterialNodes; ++node) {
            initAssign(nodalMaterialArray[cell][node], sampled[node]);
          }
        }

        energyDataArray[cell] = model::EnergyCompute<MaterialT>::initEnergyData(materialData);

        for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
          if (isInternalFaceType(localCellInformation.faceTypes[side])) {
            // use the neighbor face material info in case that we are not at a boundary
            const auto& globalNeighborIndex = localSecondaryInformation.faceNeighbors[side];

            auto* materialNeighbor =
                &memoryManager.ltsStorage().lookup<LTS::MaterialData>(globalNeighborIndex);
            material.neighbor[side] = materialNeighbor;
          } else {
            // otherwise, use the material from the own cell
            material.neighbor[side] = material.local;
          }
        }

        // if enabled, set up the plasticity as well
        if (seissolParams.model.plasticity) {
          auto& plasticity = plasticityArray[cell];
          assert(plasticityDB.size() == seissol::multisim::NumSimulations &&
                 "Plasticity database size mismatch with number of simulations");
          std::array<const Plasticity*, seissol::multisim::NumSimulations> localPlasticity{};
          for (size_t i = 0; i < seissol::multisim::NumSimulations; ++i) {
            const auto pointsPerCell = plasticityPointwise ? model::PlasticityData::PointCount : 1;
            localPlasticity[i] = &plasticityDB[i][static_cast<std::size_t>(meshId) * pointsPerCell];
          }
          constexpr auto NodeCount = model::PlasticityData::PointCount;
          std::array<double, NodeCount> muBar{};
          if (nodalMaterialArray == nullptr) {
            muBar.fill(material.local->getMuBar());
          } else if (plasticityAtSamples) {
            // the same points in the same order, so as many of them
            for (std::size_t node = 0; node < std::min<std::size_t>(NodeCount, LTS::MaterialNodes);
                 ++node) {
              muBar[node] = nodalMaterialArray[cell][node].getMuBar();
            }
          } else {
            const auto* sampled =
                &plasticityMaterialsDB[static_cast<std::size_t>(meshId) * NodeCount];
            for (std::size_t node = 0; node < NodeCount; ++node) {
              muBar[node] = sampled[node].getMuBar();
            }
          }

          initAssign(plasticity,
                     seissol::model::PlasticityData(localPlasticity, muBar, plasticityPointwise));
        }
      }
    }
  }

  return faceSamples;
}

void initializeCellMatrices(seissol::SeisSol& seissolInstance, const FaceSamples& faceSamples) {
  const auto& seissolParams = seissolInstance.parameters();

  // \todo Move this to some common initialization place
  auto& meshReader = seissolInstance.meshReader();
  auto& memoryManager = seissolInstance.memoryManager();

  std::optional<DirichletCondition> dirichletCondition;
  if (seissolParams.model.hasBoundaryFile) {
    dirichletCondition = DirichletCondition(seissolParams.model.boundaryFileName);
  }

  // the boundary mappings carry the Dirichlet map, which the flux solvers absorb
  seissol::initializer::initializeBoundaryMappings(
      meshReader, dirichletCondition, memoryManager.ltsStorage());

  seissol::initializer::initializeCellLocalMatrices(meshReader,
                                                    memoryManager.ltsStorage(),
                                                    memoryManager.clusterLayout(),
                                                    seissolParams.model,
                                                    *memoryManager.globalData().onHost,
                                                    faceSamples);

  if (seissolParams.drParameters.etaDamp != 1.0) {
    logWarning() << "The \"eta damp\" (=" << seissolParams.drParameters.etaDamp
                 << ") has been enabled in the timeframe [0,"
                 << seissolParams.drParameters.etaDampEnd
                 << ") to mitigate quasi-divergent solutions in the "
                    "friction law. The results may not conform to the existing benchmarks (which "
                    "are (mostly) computed with \"eta damp\" = 1).";
  }

  seissol::initializer::initializeDynamicRuptureMatrices(meshReader,
                                                         memoryManager.ltsStorage(),
                                                         memoryManager.backmap(),
                                                         memoryManager.drStorage(),
                                                         faceSamples);

  memoryManager.initFrictionData();

  internal::setupRecorders(memoryManager.ltsStorage(),
                           memoryManager.drStorage(),
                           seissolParams.model.plasticity,
                           seissolInstance.gravitationSetup().acceleration);

  auto itmParameters = seissolInstance.parameters().model.itmParameters;

  if (itmParameters.itmEnabled) {
    auto& timeMirrorManagers = seissolInstance.getTimeMirrorManagers();
    const double scalingFactor = itmParameters.itmVelocityScalingFactor;
    const double startingTime = itmParameters.itmStartingTime;

    auto& ltsStorage = memoryManager.ltsStorage();
    const auto* clusterLayout = &seissolInstance.timeManager().getClusterLayout();

    // fixed to one inversion (if you want more, add a loop here)
    auto& increaseManager = timeMirrorManagers.emplace_back(seissolInstance);
    auto& decreaseManager = timeMirrorManagers.emplace_back(seissolInstance);

    initializeTimeMirrorManagers(scalingFactor,
                                 startingTime,
                                 &meshReader,
                                 ltsStorage,
                                 increaseManager,
                                 decreaseManager,
                                 seissolInstance,
                                 clusterLayout);
  }
}

void hostDeviceCoexecution(seissol::SeisSol& seissolInstance) {
  if constexpr (isDeviceOn()) {
    logInfo() << "Determine Host-Device switchpoint";

    const auto hdswitch = seissolInstance.env().get<std::string>("DEVICE_HOST_SWITCH", "none");
    bool hdenabled = false;
    if (hdswitch == "none") {
      hdenabled = false;
      logInfo() << "No host-device switching. Everything runs on the GPU.";
    } else if (hdswitch == "auto") {
      hdenabled = true;
      logInfo() << "Automatic host-device switchpoint detection.";
      const auto hdswitchInt = solver::hostDeviceSwitch();
      seissolInstance.setExecutionPlaceCutoff(hdswitchInt);
    } else {
      hdenabled = true;
      const auto hdswitchInt = utils::StringUtils::parse<int>(hdswitch);
      logInfo() << "Manual host-device cutoff set to" << hdswitchInt << ".";
      seissolInstance.setExecutionPlaceCutoff(hdswitchInt);
    }

    const bool usmDefault = useUSM();

    if (!usmDefault && hdenabled) {
      logWarning() << "Using the host-device execution on non-USM systems is not fully supported "
                      "yet. Expect incorrect results.";
    }
  }
}

void initializeMemoryLayout(seissol::SeisSol& seissolInstance) {

  // set up scratchpads for WP (i.e. mostly for boundary conditions).
  // has to happen after the buckets/buffers are initialized.

  if constexpr (isDeviceOn()) {

    auto& ltsStorage = seissolInstance.memoryManager().ltsStorage();

    seissol::initializer::internal::deriveRequiredScratchpadMemoryForWp(
        seissolInstance.parameters().model.plasticity, ltsStorage);
    ltsStorage.allocateScratchPads();
  }

  auto& mm = seissolInstance.memoryManager();

  internal::initBoundaryStorage(mm.boundaryStorage(), mm.ltsStorage());
  internal::initSurfaceStorage(
      mm.surfaceStorage(), mm.ltsStorage(), seissolInstance.freeSurfaceIntegrator());
}

} // namespace

void initModel(seissol::SeisSol& seissolInstance) {
  SCOREP_USER_REGION("init_model", SCOREP_USER_REGION_TYPE_FUNCTION);

  logInfo() << "Begin init model.";

  // Call the pre mesh initialization hook
  seissol::Modules::callHook<ModuleHook::PreModel>();

  seissol::Stopwatch watch;
  watch.start();

  // these four methods need to be called in this order.
  logInfo() << "Model info:";
  logInfo() << "Material:" << MaterialT::Text.c_str();
  logInfo() << "Order:" << ConvergenceOrder;
  logInfo() << "Precision:"
            << (Config::Precision == RealType::F32 ? "single (f32)" : "double (f64)");
  logInfo() << "Number of simulations: " << Config::NumSimulations;
  logInfo() << "Plasticity:" << (seissolInstance.parameters().model.plasticity ? "on" : "off");
  logInfo() << "Flux:" << parameters::fluxToString(seissolInstance.parameters().model.flux).c_str();
  logInfo() << "Flux near fault:"
            << parameters::fluxToString(seissolInstance.parameters().model.fluxNearFault).c_str();

  internal::checkFaceTypeSupport(seissolInstance.memoryManager().ltsStorage(),
                                 seissolInstance.parameters().initialization.type);

  // init cell materials (needs LTS, to place the material in; this part was translated from
  // FORTRAN)
  logInfo() << "Initialize cell material parameters.";
  // what the faces need of the material, until their operators are set up
  const auto faceSamples = initializeCellMaterial(seissolInstance);

  hostDeviceCoexecution(seissolInstance);

  // init memory layout (needs cell material values to initialize e.g. displacements correctly)
  logInfo() << "Initialize Memory layout.";
  initializeMemoryLayout(seissolInstance);

  // init cell matrices
  logInfo() << "Initialize cell-local matrices.";
  initializeCellMatrices(seissolInstance, faceSamples);

  watch.pause();
  watch.printTime("Model initialized in:");

  // Call the post mesh initialization hook
  seissol::Modules::callHook<ModuleHook::PostModel>();

  logInfo() << "End init model.";
}

} // namespace seissol::initializer::initprocedure
