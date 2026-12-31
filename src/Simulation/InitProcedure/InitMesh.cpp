// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitMesh.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Parallel/Helper.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/MeshPartitioning.h"
#include "Core/TimeStepping/Clustering/Placement/ClusterPlacement.h"
#include "Core/TimeStepping/Clustering/VertexWeights/VertexWeightModel.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Simulation/Bench/Proxy.h"
#include "Simulation/Estimator.h"
#include "Simulation/Parameters/CubeGeneratorParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Timesteps.h"
#include "WavePropagation/Setup/Variants.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <system_error>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>
#ifdef USE_HDF
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/PUMLReader.h"

#include <hdf5.h>
#endif // defined(USE_HDF)
#include "Alignment.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/MiniSeisSolWriter.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredWeights.h"
#include "Core/TimeStepping/Clustering/VertexWeights/WeightsFactory.h"
#include "Simulation/SeisSol.h"

namespace seissol::initializer::initprocedure {

namespace {

template <typename TT>
TT _checkH5Err(TT&& status, const char* file, int line) {
  if (status < 0) {
    logError() << utils::nospace << "An HDF5 error occurred (" << file << ": " << line << ")";
  }
  return std::forward<TT>(status);
}

#define _eh(status) _checkH5Err(status, __FILE__, __LINE__)

void postMeshread(seissol::geometry::MeshReader& meshReader,
                  const seissol::SeisSol& seissolInstance) {
  logInfo() << "The mesh has been read. Starting post processing.";

  if (meshReader.getElements().empty()) {
    logWarning(true) << "There are no local mesh elements on this rank. Is your mesh big enough?";
  }

  // a reader that does not cluster the cells while it reads them leaves their time steps to here
  if (!meshReader.inlineTimestepCompute()) {
    const auto& parameters = seissolInstance.parameters();
    const auto timesteps = seissol::initializer::computeTimesteps(
        seissol::initializer::CellToVertexArray::fromMeshReader(meshReader),
        parameters.runConfigs,
        parameters.wavePropagation,
        parameters.timeStepping,
        parameters.plasticity.enabled,
        parameters.model.materialFileNames,
        seissolInstance.modelLoader());
    meshReader.setTimesteps(timesteps.cellTimeStepWidths,
                            timesteps.weightAdjusted,
                            timesteps.curved,
                            timesteps.variants);
  }

  logInfo() << "Exchanging ghostlayer metadata.";
  meshReader.exchangeGhostlayerMetadata();
  // the companions the cells compute in, once their neighbours are known
  seissol::initializer::closeVariants(meshReader, seissolInstance.parameters().runConfigs);

  meshReader.linearizeGhostlayer();

  const auto& drParameters = seissolInstance.parameters().drParameters;
  const CoordinateT center{drParameters.referencePoint[0],
                           drParameters.referencePoint[1],
                           drParameters.referencePoint[2]};
  if (!drParameters.isDynamicRuptureEnabled) {
    logInfo() << "The Dynamic Rupture component has been disabled for this simulation.";
    meshReader.disableDR();
  } else {
    logInfo() << "Extracting fault information.";
    meshReader.extractFaultInformation(center, drParameters.refPointMethod);
  }

  logInfo() << "Check the mesh for geometric errors.";
  meshReader.verifyMeshOrientation();

  std::array<double, 3> maxPointValue{-INFINITY, -INFINITY, -INFINITY};
  std::array<double, 3> minPointValue{INFINITY, INFINITY, INFINITY};

  const auto vertexCount = meshReader.getVertices().size();

  auto* maxPointValuePtr = maxPointValue.data();
  auto* minPointValuePtr = minPointValue.data();

#pragma omp parallel for reduction(min : minPointValuePtr[ : 3])                                   \
    reduction(max : maxPointValuePtr[ : 3])
  for (std::size_t i = 0; i < vertexCount; ++i) {
    const auto& vertex = meshReader.getVertices()[i];
    for (int j = 0; j < 3; ++j) {
      maxPointValuePtr[j] = std::max(maxPointValuePtr[j], vertex.coords[j]);
      minPointValuePtr[j] = std::min(minPointValuePtr[j], vertex.coords[j]);
    }
  }

  seissol::Mpi::mpi.allreduceContainer(maxPointValue, MPI_MAX);
  seissol::Mpi::mpi.allreduceContainer(minPointValue, MPI_MIN);

  logInfo() << "Smallest bounding box around the mesh: <" << minPointValue[0] << minPointValue[1]
            << minPointValue[2] << "> to <" << maxPointValue[0] << maxPointValue[1]
            << maxPointValue[2] << ">";
}

#ifdef USE_HDF
/// The reader of the PUML mesh file of the run, with the face map `faceMap`, which has to outlive
/// it.
std::unique_ptr<seissol::geometry::PUMLReader>
    readPumlFile(const seissol::initializer::parameters::SeisSolParameters& seissolParams,
                 const seissol::FaceMap& faceMap) {
  logInfo() << "Reading PUML mesh";

  auto boundaryFormat = seissolParams.mesh.pumlBoundaryFormat;
  auto topologyFormat = seissolParams.mesh.pumlTopologyFormat;

  if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::Auto ||
      topologyFormat == seissol::initializer::parameters::TopologyFormat::Auto) {
    logInfo() << "Inferring the formats of the boundary and the topology.";
    MPI_Info info = MPI_INFO_NULL;
    const hid_t plistId = _eh(H5Pcreate(H5P_FILE_ACCESS));
    _eh(H5Pset_fapl_mpio(plistId, seissol::Mpi::mpi.comm(), info));
    const hid_t dataFile =
        _eh(H5Fopen(seissolParams.mesh.meshFileName.c_str(), H5F_ACC_RDONLY, plistId));

    if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::Auto) {
      boundaryFormat = seissol::geometry::boundaryFormatOf(dataFile);
    }
    if (topologyFormat == seissol::initializer::parameters::TopologyFormat::Auto) {
      topologyFormat = seissol::geometry::topologyFormatOf(dataFile);
    }

    _eh(H5Fclose(dataFile));
    _eh(H5Pclose(plistId));
  }

  if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::I32) {
    logInfo() << "Using boundary format: i32 (4xi8)";
  }
  if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::I64) {
    logInfo() << "Using boundary format: i64 (4xi16)";
  }
  if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::I32x4) {
    logInfo() << "Using boundary format: i32x4 (4xi32)";
  }

  if (topologyFormat == seissol::initializer::parameters::TopologyFormat::Geometric) {
    logInfo() << "Using the geometric topology.";
  }
  if (topologyFormat == seissol::initializer::parameters::TopologyFormat::IdentifyFace) {
    logInfo() << "Using a topology mesh.";
  }
  if (topologyFormat == seissol::initializer::parameters::TopologyFormat::IdentifyVertex) {
    logInfo() << "Using vertex identification for topology.";
  }

  return std::make_unique<seissol::geometry::PUMLReader>(seissolParams.mesh.meshFileName,
                                                         faceMap,
                                                         boundaryFormat,
                                                         topologyFormat,
                                                         seissolParams.mesh.transform,
                                                         seissolParams.mesh.absorbingLayers);
}

/// The boundary tag of the cube generator for a periodic axis, on both of its ends.
constexpr unsigned int PeriodicCubeTag = 6;

/**
 * The reader of the box of the cube generator of the run (see geometry::readBoxMesh()), with the
 * face map `faceMap`, which has to outlive it: centered at (cubetx, cubety, cubetz) with the extent
 * (cubesx, cubesy, cubesz), of cubex x cubey x cubez cubes, with the boundary tags cubeminx to
 * cubemaxz at the ends of its axes, where 6 at both ends of an axis makes it periodic; all of that
 * before `transform` and the layers `layers` in front of its absorbing boundary.
 */
std::unique_ptr<seissol::geometry::PUMLReader>
    generateCube(const seissol::initializer::parameters::CubeGeneratorParameters& cube,
                 const seissol::initializer::parameters::MeshTransform& transform,
                 const seissol::initializer::parameters::AbsorbingLayerParameters& layers,
                 const seissol::FaceMap& faceMap) {
  const std::array<std::array<unsigned int, 2>, Cell::Dim> tags{{{cube.cubeMinX, cube.cubeMaxX},
                                                                 {cube.cubeMinY, cube.cubeMaxY},
                                                                 {cube.cubeMinZ, cube.cubeMaxZ}}};
  const std::array<double, Cell::Dim> extent{cube.cubeSx, cube.cubeSy, cube.cubeSz};
  const std::array<double, Cell::Dim> center{cube.cubeTx, cube.cubeTy, cube.cubeTz};

  seissol::geometry::BoxMeshSpec spec;
  spec.cubes = {cube.cubeX, cube.cubeY, cube.cubeZ};
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    const bool lower = tags[d][0] == PeriodicCubeTag;
    const bool upper = tags[d][1] == PeriodicCubeTag;
    if (lower != upper) {
      logError() << "The cube generator makes an axis periodic with the boundary tag 6 at both of"
                 << "its ends; axis" << d << "has it at one end only.";
    }
    spec.periodic[d] = lower;
    spec.boundaryTags[d] = {tags[d][0], tags[d][1]};
    spec.extent[d] = extent[d];
    spec.origin[d] = center[d] - extent[d] / 2;
  }
  logInfo() << "Generating a box of" << spec.cubes[0] << "x" << spec.cubes[1] << "x"
            << spec.cubes[2] << "cubes (the cube generator).";
  return seissol::geometry::readBoxMesh(spec, faceMap, transform, layers);
}
#endif // defined(USE_HDF)

#ifdef USE_HDF
/// The number of cells or ranks `setting`, if it is one.
std::optional<std::size_t> parseCount(const std::string& setting) {
  std::size_t count = 0;
  const auto* end = setting.data() + setting.size();
  const auto [parsed, error] = std::from_chars(setting.data(), end, count);
  return error == std::errc{} && parsed == end ? std::optional(count) : std::nullopt;
}

/**
 * Which ranks are reserved for the smallest time cluster (SEISSOL_SMALLEST_CLUSTER_RANKS), and
 * whether the others are leveled (SEISSOL_PARTITION_LEVELING), see ClusterPlacement. What a step of
 * a time cluster costs comes from SEISSOL_PARTITION_STEP_COST, or else from the proxy, for
 * `config`; collective then.
 */
seissol::initializer::PlacementSettings placementSettings(utils::Env& env, ConfigId config) {
  seissol::initializer::PlacementSettings settings;
  const auto ranks = env.get<std::string>("SMALLEST_CLUSTER_RANKS", "0");
  settings.reservedRanks = parseCount(ranks);
  if (!settings.reservedRanks.has_value() && ranks != "auto") {
    logError() << "SEISSOL_SMALLEST_CLUSTER_RANKS has to be a number of ranks or auto, not"
               << ranks;
  }
  constexpr std::size_t DefaultRounds = 20;
  settings.levelingRounds = env.get<std::size_t>(
      "PARTITION_LEVELING", settings.reservedRanks == std::size_t{0} ? 0 : DefaultRounds);
  if (!settings.changesPartition() || seissol::Mpi::mpi.size() == 1) {
    return {};
  }

  // The proxy computes one layer after the other. In a simulation, a device computes several of
  // them at the same time, and each costs less: about this share, in runs of an earthquake on 32 to
  // 256 B200 GPUs, with one and with several orders.
  constexpr double AtTheSameTime = isDeviceOn() ? 0.28 : 1;
  const auto stepCost = env.getOptional<double>("PARTITION_STEP_COST");
  settings.stepCost = stepCost.has_value()
                          ? stepCost.value()
                          : AtTheSameTime * seissol::solver::measureLayerCost(config).fixedCells();
  logInfo() << "For the partition, a step of a layer of a time cluster costs as much as"
            << settings.stepCost << "cells of" << configName(configValue(config))
            << (stepCost.has_value() ? "(SEISSOL_PARTITION_STEP_COST)." : "(measured).");
  // (with "auto", it is not known yet which layers become one)
  settings.combinedCells = parseCount(env.get<std::string>("ICCOMBINE", "0")).value_or(0);
  return settings;
}
#endif // defined(USE_HDF)

void readMeshPUML(const seissol::initializer::parameters::SeisSolParameters& seissolParams,
                  seissol::SeisSol& seissolInstance) {
#ifdef USE_HDF
  double nodeWeight = 1.0;

  // Mini SeisSol measures two things: how fast each rank computes, for the weights of the ranks in
  // the partition (SEISSOL_MINISEISSOL_NODES), and what a cell of each configuration of the run
  // costs (SEISSOL_MINISEISSOL_CONFIGS; otherwise, the FLOPs of the kernels estimate it).
  // SEISSOL_MINISEISSOL switches both.
  auto& env = seissolInstance.env();
  const bool miniSeisSolEnabled = env.get<bool>("MINISEISSOL", true);
  const bool measureNodes = env.get("MINISEISSOL_NODES", miniSeisSolEnabled);
  const bool measureConfigs = env.get("MINISEISSOL_CONFIGS", miniSeisSolEnabled);
  // Costs measured in a run before hold the speed of the ranks they were measured on already; the
  // speed of the ranks would count twice.
  const bool byMeasuredCosts = seissolInstance.measuredCosts() != nullptr ||
                               !seissolParams.timeStepping.vertexWeight.measuredCosts.empty();
  if (measureNodes && byMeasuredCosts) {
    logInfo() << "Skipping mini SeisSol for the node weights (the partition goes by the costs "
                 "measured in a run before).";
  } else if (measureNodes) {
    if (seissol::Mpi::mpi.size() > 1) {
      logInfo() << "Running mini SeisSol to determine node weights.";
      const auto elapsedTime = seissol::solver::miniSeisSol(seissolParams.runConfigs.config);
      nodeWeight = 1.0 / elapsedTime;

      const auto summary = seissol::statistics::parallelSummary(nodeWeight);
      logInfo() << "Node weights: mean =" << summary.mean << " std =" << summary.std
                << " min =" << summary.min << " median =" << summary.median
                << " max =" << summary.max;

      // written in initIO, with the rest of the output
      seissolInstance.miniSeisSolWriter().record(elapsedTime, nodeWeight);
    } else {
      logInfo() << "Skipping mini SeisSol (SeisSol is used with a single rank only).";
    }
  } else {
    logInfo() << "Skipping mini SeisSol for the node weights (disabled).";
  }

  // In a run with several configurations, a cell costs according to its configuration; the
  // companions of a configuration count as configurations of their own (see OperatorVariant).
  // Measuring that only matters with several ranks; a single one gets by with the estimate for the
  // clustering.
  const auto configs = seissolParams.runConfigs.configsWithCompanions();
  std::vector<double> configCostFactors;
  if (configs.size() > 1) {
    const bool measure = measureConfigs && seissol::Mpi::mpi.size() > 1;
    configCostFactors =
        seissol::solver::configCostFactors(configs, seissolParams.runConfigs.config, measure);
  }

  // What a face of dynamic rupture costs the cells at it, from the loops of the friction law of the
  // run, where it asks for that (SEISSOL_MINISEISSOL_DR); otherwise, it weighs
  // vertexWeightDynamicRupture. Measured with Mini SeisSol even on a single rank, as asked for.
  std::vector<double> ruptureFaceCostFactors;
  const auto& drParameters = seissolParams.drParameters;
  if (seissolInstance.env().get<bool>("MINISEISSOL_DR", false) &&
      drParameters.isDynamicRuptureEnabled &&
      drParameters.frictionLawType != seissol::dr::misc::FrictionLawType::NoFault) {
    const seissol::proxy::FrictionLaw frictionLaw{
        .type = static_cast<std::uint32_t>(drParameters.frictionLawType),
        .thermalPressurization = drParameters.isThermalPressureOn,
        .coupledTimeSolve =
            drParameters.rsTimeSolve == seissol::initializer::parameters::RsTimeSolve::Coupled};
    ruptureFaceCostFactors = seissol::solver::ruptureFaceCostFactors(
        configs, seissolParams.runConfigs.config, frictionLaw, miniSeisSolEnabled);
    const auto weightElement = seissolParams.timeStepping.vertexWeight.weightElement;
    for (std::size_t config = 0; config < ruptureFaceCostFactors.size(); ++config) {
      if (ruptureFaceCostFactors[config] > 0) {
        logInfo() << "A face of dynamic rupture weighs"
                  << std::llround(static_cast<double>(weightElement) *
                                  ruptureFaceCostFactors[config])
                  << "at a cell of" << configName(configValue(static_cast<ConfigId>(config)))
                  << "(vertexWeightElement" << weightElement << ", vertexWeightDynamicRupture"
                  << seissolParams.timeStepping.vertexWeight.weightDynamicRupture << ").";
      }
    }
  }

  auto placement = placementSettings(env, seissolParams.runConfigs.config);
  if (placement.changesPartition() && byMeasuredCosts) {
    logWarning()
        << "The costs measured in a run before have the steps of the time clusters in them "
           "already: no ranks are reserved for the smallest one, and none are leveled.";
    placement = {};
  }

  seissol::Stopwatch watch;
  watch.start();

  const auto& faceMap = seissolParams.mesh.faceMap;

  const seissol::initializer::ClusteringConfig config{
      .rate = seissolParams.timeStepping.lts.getRate(),
      .vertexWeightElement = seissolParams.timeStepping.vertexWeight.weightElement,
      .vertexWeightDynamicRupture = seissolParams.timeStepping.vertexWeight.weightDynamicRupture,
      .vertexWeightFreeSurfaceWithGravity =
          seissolParams.timeStepping.vertexWeight.weightFreeSurfaceWithGravity,
      .faceMap = &faceMap,
      .configCostFactors = std::move(configCostFactors),
      .ruptureFaceCostFactors = std::move(ruptureFaceCostFactors),
      .weightAdjustedCostShares = AnyWeightAdjustable
                                      ? seissol::solver::weightAdjustedCostShares(configs)
                                      : std::vector<double>{},
      .ltsUnsupportedMaterial =
          seissol::initializer::ltsUnsupportedMaterial(seissolParams.runConfigs)};

  seissol::initializer::Clustering clustering(
      config,
      seissolParams.runConfigs,
      seissolParams.timeStepping.lts,
      [&seissolParams, models = seissolInstance.modelLoader()](
          const seissol::initializer::CellToVertexArray& cells) {
        return seissol::initializer::computeTimesteps(cells,
                                                      seissolParams.runConfigs,
                                                      seissolParams.wavePropagation,
                                                      seissolParams.timeStepping,
                                                      seissolParams.plasticity.enabled,
                                                      seissolParams.model.materialFileNames,
                                                      models);
      });
  // the costs measured in a run before, if there are any, in place of the model: those of the run
  // before in this process, or else those of a file
  const auto& measuredCosts = seissolParams.timeStepping.vertexWeight.measuredCosts;
  std::unique_ptr<seissol::initializer::VertexWeightModel> weightModel;
  if (seissolInstance.measuredCosts() != nullptr) {
    weightModel =
        std::make_unique<seissol::initializer::MeasuredWeights>(*seissolInstance.measuredCosts());
  } else if (!measuredCosts.empty()) {
    weightModel = std::make_unique<seissol::initializer::MeasuredWeights>(measuredCosts);
  } else {
    weightModel = seissol::initializer::getVertexWeightModel(
        seissolParams.timeStepping.lts.getLtsWeightsType());
  }
  // the reader reads the mesh (or generates the cube); then the clustering and the weights of its
  // cells decide how it gets partitioned
  auto meshReader =
      seissolParams.mesh.meshFormat == seissol::initializer::parameters::MeshFormat::CubeGenerator
          ? generateCube(seissolParams.cubeGenerator,
                         seissolParams.mesh.transform,
                         seissolParams.mesh.absorbingLayers,
                         faceMap)
          : readPumlFile(seissolParams, faceMap);
  seissol::initializer::clusterAndPartition(*meshReader,
                                            clustering,
                                            *weightModel,
                                            seissolParams.mesh.partitioningLib,
                                            nodeWeight,
                                            placement);
  seissolInstance.setMeshReader(std::move(meshReader));
  seissolInstance.setTimestepScale(clustering.result().wiggleFactor);
  seissolInstance.setEffectiveClusterRates(clustering.result().ratios);

  auto& summary = seissolInstance.runSummary();
  summary.setRankValue("initMeshRead", watch.pause());
  summary["time"]["init"]["meshRead"] = monitoring::toJson(watch.printTime("PUML mesh read in:"));

#else  // defined(USE_HDF)
  logError() << "Tried to load a PUML mesh. However, PUML needs SeisSol to be linked against HDF5.";
#endif // defined(USE_HDF)
}

size_t getNumOutgoingEdges(const seissol::geometry::MeshReader& meshReader) {
  const auto& mpiNeighbors = meshReader.getMPINeighbors();
  size_t numEdges{0};
  for (const auto& [_, neighborInfo] : mpiNeighbors) {
    // Note: this includes the case when multiple faces
    // of an element are located at a partition boarder
    numEdges += neighborInfo.elements.size();
  }
  return numEdges;
}

} // namespace

void initMesh(seissol::SeisSol& seissolInstance) {
  SCOREP_USER_REGION("init_mesh", SCOREP_USER_REGION_TYPE_FUNCTION);

  const auto& seissolParams = seissolInstance.parameters();
  const auto commSize = seissol::Mpi::mpi.size();

  logInfo() << "Begin init mesh.";

  // Call the pre mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PreMesh>();

  // before anything times the kernels, e.g. for the weights of the partition
  seissol::solver::chooseDerivativeKeeping(seissolParams.runConfigs.configsWithCompanions(),
                                           cellsToKeepDerivatives(seissolInstance.env()));

  const auto meshFormat = seissolParams.mesh.meshFormat;

  logInfo() << "Mesh file:" << seissolParams.mesh.meshFileName;

  seissol::Stopwatch watch;
  watch.start();

  switch (meshFormat) {
  case seissol::initializer::parameters::MeshFormat::PUML:
  case seissol::initializer::parameters::MeshFormat::CubeGenerator: {
    readMeshPUML(seissolParams, seissolInstance);
    break;
  }
  default:
    logError() << "Mesh reader not implemented for format" << static_cast<int>(meshFormat);
  }

  auto& meshReader = seissolInstance.meshReader();
  postMeshread(meshReader, seissolInstance);

  auto& summary = seissolInstance.runSummary();
  summary.setRankValue("initMesh", watch.pause());
  summary["time"]["init"]["mesh"] = monitoring::toJson(watch.printTime("Mesh initialized in:"));

  // Call the post mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PostMesh>();

  logInfo() << "End init mesh.";

  if (seissolParams.mesh.showEdgeCutStatistics && (commSize > 1)) {
    logInfo() << "Computing edge cut.";
    const auto numEdges = getNumOutgoingEdges(meshReader);
    const auto summary = statistics::parallelSummary(static_cast<double>(numEdges));
    logInfo() << "Edge cut: mean =" << summary.mean << " std =" << summary.std
              << " min =" << summary.min << " median =" << summary.median
              << " max =" << summary.max;
  }
}

} // namespace seissol::initializer::initprocedure
