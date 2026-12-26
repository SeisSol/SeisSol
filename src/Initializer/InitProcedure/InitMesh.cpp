// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitMesh.h"

#include "Geometry/MeshDefinition.h"
#include "Initializer/Clustering/Clustering.h"
#include "Initializer/Parameters/MeshParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Monitoring/Instrumentation.h"
#include "Monitoring/RunSummary.h"
#include "Solver/Estimator.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <mpi.h>
#include <optional>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>
#ifdef USE_HDF
#include "Geometry/PUMLReader.h"

#include <hdf5.h>
#endif // defined(USE_HDF)
#include "Initializer/Clustering/VertexWeights/MeasuredWeights.h"
#include "Initializer/Clustering/VertexWeights/WeightsFactory.h"
#include "Initializer/FaceMap.h"
#include "Modules/Modules.h"
#include "Monitoring/Stopwatch.h"
#include "Numerical/Statistics.h"
#include "Parallel/MPI.h"
#include "ResultWriter/MiniSeisSolWriter.h"
#include "SeisSol.h"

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
                  const Eigen::Vector3d& displacement,
                  const Eigen::Matrix3d& scalingMatrix,
                  seissol::SeisSol& seissolInstance) {
  logInfo() << "The mesh has been read. Starting post processing.";

  if (meshReader.getElements().empty()) {
    logWarning(true) << "There are no local mesh elements on this rank. Is your mesh big enough?";
  }

  meshReader.displaceMesh(displacement);
  meshReader.scaleMesh(scalingMatrix);

  meshReader.computeTimestepIfNecessary(seissolInstance);

  logInfo() << "Exchanging ghostlayer metadata.";
  meshReader.exchangeGhostlayerMetadata();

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

  double maxPointValue[3]{-INFINITY, -INFINITY, -INFINITY};
  double minPointValue[3]{INFINITY, INFINITY, INFINITY};

  const auto vertexCount = meshReader.getVertices().size();

#pragma omp parallel for reduction(min : minPointValue[ : 3]) reduction(max : maxPointValue[ : 3])
  for (std::size_t i = 0; i < vertexCount; ++i) {
    const auto& vertex = meshReader.getVertices()[i];
    for (int j = 0; j < 3; ++j) {
      maxPointValue[j] = std::max(maxPointValue[j], vertex.coords[j]);
      minPointValue[j] = std::min(minPointValue[j], vertex.coords[j]);
    }
  }

  MPI_Allreduce(MPI_IN_PLACE, maxPointValue, 3, MPI_DOUBLE, MPI_MAX, seissol::Mpi::mpi.comm());
  MPI_Allreduce(MPI_IN_PLACE, minPointValue, 3, MPI_DOUBLE, MPI_MIN, seissol::Mpi::mpi.comm());

  logInfo() << "Smallest bounding box around the mesh: <" << minPointValue[0] << minPointValue[1]
            << minPointValue[2] << "> to <" << maxPointValue[0] << maxPointValue[1]
            << maxPointValue[2] << ">";

  // where the scripts of the time loop are evaluated, for the proofs of their checks
  auto& scriptDomain = seissolInstance.scriptDomain();
  scriptDomain.setBox({minPointValue[0], minPointValue[1], minPointValue[2]},
                      {maxPointValue[0], maxPointValue[1], maxPointValue[2]});
  scriptDomain.setEndTime(seissolInstance.parameters().timeStepping.endTime);
  if (seissolInstance.checkpointLoadFile().has_value()) {
    scriptDomain.setRestarted();
  }
}

void readMeshPUML(const seissol::initializer::parameters::SeisSolParameters& seissolParams,
                  seissol::SeisSol& seissolInstance) {
#ifdef USE_HDF
  double nodeWeight = 1.0;

  const bool miniSeisSolEnabled = seissolInstance.env().get<bool>("MINISEISSOL", true);
  // Costs measured in a run before hold the speed of the ranks they were measured on already; the
  // speed of the ranks would count twice.
  const bool byMeasuredCosts = seissolInstance.measuredCosts() != nullptr ||
                               !seissolParams.timeStepping.vertexWeight.measuredCosts.empty();
  if (miniSeisSolEnabled && byMeasuredCosts) {
    logInfo() << "Skipping mini SeisSol for the node weights (the partition goes by the costs "
                 "measured in a run before).";
  } else if (miniSeisSolEnabled) {
    if (seissol::Mpi::mpi.size() > 1) {
      logInfo() << "Running mini SeisSol to determine node weights.";
      const auto elapsedTime = seissol::solver::miniSeisSol(seissolParams.model.config);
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
    logInfo() << "Skipping mini SeisSol (disabled).";
  }

  // In a run with several configurations, a cell costs according to its configuration. Measuring
  // that only matters with several ranks; a single one gets by with the estimate for the
  // clustering.
  const auto configs = seissolParams.model.configs();
  std::vector<double> configCostFactors;
  if (configs.size() > 1) {
    const bool measure = miniSeisSolEnabled && seissol::Mpi::mpi.size() > 1;
    configCostFactors =
        seissol::solver::configCostFactors(configs, seissolParams.model.config, measure);
  }

  logInfo() << "Reading PUML mesh";

  auto boundaryFormat = seissolParams.mesh.pumlBoundaryFormat;
  auto topologyFormat = seissolParams.mesh.pumlTopologyFormat;

  if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::Auto ||
      topologyFormat == seissol::initializer::parameters::TopologyFormat::Auto) {
    logInfo() << "Inferring boundary format.";
    MPI_Info info = MPI_INFO_NULL;
    const hid_t plistId = _eh(H5Pcreate(H5P_FILE_ACCESS));
    _eh(H5Pset_fapl_mpio(plistId, seissol::Mpi::mpi.comm(), info));
    const hid_t dataFile =
        _eh(H5Fopen(seissolParams.mesh.meshFileName.c_str(), H5F_ACC_RDONLY, plistId));

    const auto checkAttribute = [&](const std::string& name) {
      const hid_t existenceTest = _eh(H5Aexists(dataFile, name.c_str()));
      if (existenceTest > 0) {
        hid_t boundaryAttribute = _eh(H5Aopen(dataFile, name.c_str(), H5P_DEFAULT));

        hid_t boundaryAttributeType = _eh(H5Aget_type(boundaryAttribute));

        const auto format = [&] {
          if (_eh(H5Tis_variable_str(boundaryAttributeType))) {
            char* formatRaw = nullptr;
            _eh(H5Aread(
                boundaryAttribute, boundaryAttributeType, reinterpret_cast<void*>(&formatRaw)));
            auto format = std::string(formatRaw);
            _eh(H5free_memory(formatRaw));
            return format;
          } else {
            const auto length = H5Tget_size(boundaryAttributeType);
            std::vector<char> data(length);
            _eh(H5Aread(boundaryAttribute, boundaryAttributeType, data.data()));
            std::size_t actualLength = length;
            for (std::size_t i = 0; i < length; ++i) {
              if (data[i] == '\0') {
                actualLength = i;
                break;
              }
            }
            return std::string(data.begin(), data.begin() + actualLength);
          }
        }();
        _eh(H5Aclose(boundaryAttribute));
        _eh(H5Tclose(boundaryAttributeType));

        return std::optional<std::string>(format);
      }
      return std::optional<std::string>();
    };

    if (boundaryFormat == seissol::initializer::parameters::BoundaryFormat::Auto) {
      const auto boundaryFormatStr = checkAttribute("boundary-format");

      if (boundaryFormatStr.has_value()) {
        logInfo() << "Boundary format given in PUML file.";

        if (boundaryFormatStr.value() == "i32x4") {
          boundaryFormat = seissol::initializer::parameters::BoundaryFormat::I32x4;
        } else if (boundaryFormatStr.value() == "i64") {
          boundaryFormat = seissol::initializer::parameters::BoundaryFormat::I64;
        } else if (boundaryFormatStr.value() == "i32") {
          boundaryFormat = seissol::initializer::parameters::BoundaryFormat::I32;
        } else {
          logError() << "Unkown boundary format given in PUML file:" << boundaryFormatStr.value();
        }
      } else {
        logInfo() << "Boundary format not given in PUML file; inferring from array shape.";
        const hid_t boundaryDataset = _eh(H5Dopen2(dataFile, "boundary", H5P_DEFAULT));
        const hid_t boundarySpace = _eh(H5Dget_space(boundaryDataset));
        const auto boundaryTypeRank = _eh(H5Sget_simple_extent_ndims(boundarySpace));

        _eh(H5Sclose(boundarySpace));
        _eh(H5Dclose(boundaryDataset));

        // avoid checking the type size here
        if (boundaryTypeRank == 2) {
          boundaryFormat = seissol::initializer::parameters::BoundaryFormat::I32x4;
        } else if (boundaryTypeRank == 1) {
          boundaryFormat = seissol::initializer::parameters::BoundaryFormat::I32;
        } else {
          logError() << "Unknown boundary format of rank" << boundaryTypeRank;
        }
      }
    }

    const auto topologyFormatStr = checkAttribute("topology-format");

    if (topologyFormatStr.has_value()) {
      logInfo() << "Topology format given in PUML file.";

      if (topologyFormatStr.value() == "geometric") {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::Geometric;
      } else if (topologyFormatStr.value() == "identify-face") {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::IdentifyFace;
      } else if (topologyFormatStr.value() == "identify-vertex") {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::IdentifyVertex;
      } else {
        logError() << "Unkown topology format given in PUML file:" << topologyFormatStr.value();
      }
    } else {
      logInfo() << "Topology format not given in PUML file; inferring from data present.";

      const hid_t vertexIdentifyTest = _eh(H5Aexists(dataFile, "identify"));
      const hid_t cellIdentifyTest = _eh(H5Aexists(dataFile, "topology"));

      if (vertexIdentifyTest > 0) {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::IdentifyVertex;
      } else if (cellIdentifyTest > 0) {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::IdentifyFace;
      } else {
        topologyFormat = seissol::initializer::parameters::TopologyFormat::Geometric;
      }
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

  seissol::Stopwatch watch;
  watch.start();

  const auto faceMap = [&] {
    const auto faceMapFile = seissolParams.mesh.faceMapFile;
    if (faceMapFile.has_value()) {
      return readFaceMap(faceMapFile.value());
    } else {
      return defaultFaceMap();
    }
  }();

  const seissol::initializer::ClusteringConfig config{
      .rate = seissolParams.timeStepping.lts.getRate(),
      .vertexWeightElement = seissolParams.timeStepping.vertexWeight.weightElement,
      .vertexWeightDynamicRupture = seissolParams.timeStepping.vertexWeight.weightDynamicRupture,
      .vertexWeightFreeSurfaceWithGravity =
          seissolParams.timeStepping.vertexWeight.weightFreeSurfaceWithGravity,
      .faceMap = &faceMap,
      .configCostFactors = std::move(configCostFactors)};

  seissol::initializer::Clustering clustering(config, seissolInstance);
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
  auto meshReader =
      std::make_unique<seissol::geometry::PUMLReader>(seissolParams.mesh.meshFileName,
                                                      seissolParams.mesh.partitioningLib,
                                                      faceMap,
                                                      boundaryFormat,
                                                      topologyFormat,
                                                      &clustering,
                                                      weightModel.get(),
                                                      nodeWeight);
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

void readCubeGenerator(const seissol::initializer::parameters::SeisSolParameters& /*seissolParams*/,
                       seissol::SeisSol& /*seissolInstance*/) {
  // unpack seissolParams
  // const auto cubeParameters = seissolParams.cubeGenerator;

  // seissolInstance.setMeshReader();
  // TODO: re-code and re-enable

  logError() << "The cube generator is (currently) not supported.";
}

} // namespace

void initMesh(seissol::SeisSol& seissolInstance) {
  SCOREP_USER_REGION("init_mesh", SCOREP_USER_REGION_TYPE_FUNCTION);

  const auto& seissolParams = seissolInstance.parameters();
  const auto commSize = seissol::Mpi::mpi.size();

  logInfo() << "Begin init mesh.";

  // Call the pre mesh initialization hook
  seissolInstance.modules().callHook<ModuleHook::PreMesh>();

  const auto meshFormat = seissolParams.mesh.meshFormat;

  logInfo() << "Mesh file:" << seissolParams.mesh.meshFileName;

  seissol::Stopwatch watch;
  watch.start();

  switch (meshFormat) {
  case seissol::initializer::parameters::MeshFormat::PUML: {
    readMeshPUML(seissolParams, seissolInstance);
    break;
  }
  case seissol::initializer::parameters::MeshFormat::CubeGenerator: {
    readCubeGenerator(seissolParams, seissolInstance);
    break;
  }
  default:
    logError() << "Mesh reader not implemented for format" << static_cast<int>(meshFormat);
  }

  auto& meshReader = seissolInstance.meshReader();
  postMeshread(
      meshReader, seissolParams.mesh.displacement, seissolParams.mesh.scaling, seissolInstance);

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
