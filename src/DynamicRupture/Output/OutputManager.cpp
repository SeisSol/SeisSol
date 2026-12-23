// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/Output/OutputManager.h"

#include "Alignment.h"
#include "Common/ConfigDispatch.h"
#include "Common/Constants.h"
#include "Common/Filesystem.h"
#include "Common/Real.h"
#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Output/Builders/ElementWiseBuilder.h"
#include "DynamicRupture/Output/Builders/PickPointBuilder.h"
#include "DynamicRupture/Output/DataTypes.h"
#include "DynamicRupture/Output/Geometry.h"
#include "DynamicRupture/Output/OutputAux.h"
#include "DynamicRupture/Output/ReceiverBasedOutput.h"
#include "GeneratedCode/runtime.h"
#include "IO/Datatype/Inference.h"
#include "IO/Instance/Geometry/Geometry.h"
#include "IO/Instance/Geometry/Typedefs.h"
#include "IO/Instance/Point/Grouping.h"
#include "IO/Instance/Point/Hdf5Table.h"
#include "IO/Instance/Point/TableWriter.h"
#include "IO/Writer/Instructions/FileAppend.h"
#include "IO/Writer/Writer.h"
#include "Initializer/MemoryManager.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Parameters/OutputParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Common.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Backmap.h"
#include "Memory/Tree/Layer.h"
#include "Parallel/Helper.h"
#include "Parallel/MPI.h"
#include "Parallel/Runtime/HostActor.h"
#include "Parallel/Runtime/Stream.h"
#include "SeisSol.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ios>
#include <limits>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <utils/timeutils.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Kernels/DeviceAux/HostCopyAux.h"
#endif

namespace {

struct NativeFormat {};
struct WideFormat {};
template <typename T, typename U = NativeFormat>
struct FormattedBuildinType {
  T value;
};

template <typename T, typename U = NativeFormat>
auto makeFormatted(T value) {
  return FormattedBuildinType<T, U>{value};
}

template <typename T, typename U = NativeFormat>
std::ostream& operator<<(std::ostream& stream, FormattedBuildinType<T, U> obj) {
  if constexpr (std::is_floating_point_v<T>) {
    stream << std::setprecision(16) << std::scientific << obj.value;
  } else if constexpr (std::is_integral_v<T> && std::is_same_v<U, WideFormat>) {
    stream << std::setw(5) << std::setfill('0') << obj.value;
  } else {
    stream << obj.value;
  }
  return stream;
}

std::string buildFileName(const std::string& namePrefix,
                          const std::string& nameSuffix,
                          const std::string& fileExtension = std::string()) {
  std::stringstream fileName;
  fileName << namePrefix << '-' << nameSuffix;
  if (fileExtension.empty()) {
    return fileName.str();
  } else {
    fileName << '.' << fileExtension;
    return fileName.str();
  }
}

std::string buildIndexedMPIFileName(const std::string& namePrefix,
                                    int index,
                                    const std::string& nameSuffix,
                                    const std::string& fileExtension = std::string()) {
  std::stringstream suffix;
  suffix << nameSuffix << '-' << makeFormatted<int, WideFormat>(index);
  return buildFileName(namePrefix, suffix.str(), fileExtension);
}

} // namespace

namespace seissol::dr::output {

OutputManager::OutputManager(std::unique_ptr<ReceiverOutput> concreteImpl,
                             seissol::SeisSol& seissolInstance)
    : seissolInstance_(seissolInstance), ewOutputData_(std::make_shared<ReceiverOutputData>()),
      impl_(std::move(concreteImpl)) {
  backupTimeStamp_ = utils::TimeUtils::timeAsString(BackupTimeStampFormat, time(nullptr));
}

OutputManager::~OutputManager() = default;

void OutputManager::setInputParam(seissol::geometry::MeshReader& userMesher) {
  using namespace initializer;
  meshReader_ = &userMesher;

  impl_->setMeshReader(&userMesher);

  const auto& seissolParameters = seissolInstance_.parameters();
  impl_->setDrParameters(&seissolParameters.drParameters);
  const auto& simulationSettings = seissolInstance_.memoryManager().simulationSettings();

  const bool bothEnabled = seissolParameters.drParameters.outputPointType ==
                           seissol::initializer::parameters::OutputType::AtPickpointAndElementwise;
  const bool pointEnabled = seissolParameters.drParameters.outputPointType ==
                                seissol::initializer::parameters::OutputType::AtPickpoint ||
                            bothEnabled;
  const bool elementwiseEnabled = seissolParameters.drParameters.outputPointType ==
                                      seissol::initializer::parameters::OutputType::Elementwise ||
                                  bothEnabled;
  if (pointEnabled) {
    logInfo() << "Enabling on-fault receiver output";
    ppOutputBuilder_ = std::make_unique<PickPointBuilder>();
    ppOutputBuilder_->setMeshReader(&userMesher);
    ppOutputBuilder_->setParams(seissolParameters.output.pickpointParameters);
    ppOutputBuilder_->setSimulationCount(simulationSettings.simulationCount,
                                         simulationSettings.fusedCount);
    // the shortest time between two samples, which sizes the cache of the samples between writes
    const double pickdt = seissolParameters.output.pickpointParameters.samplingInterval;
    ppOutputBuilder_->setTimestep(
        pickdt > 0 ? pickdt : seissolInstance_.memoryManager().clusterLayout().minimumTimestep,
        seissolParameters.timeStepping.endTime);
  }
  if (elementwiseEnabled) {
    logInfo() << "Enabling 2D fault output";
    ewOutputBuilder_ = std::make_unique<ElementWiseBuilder>();
    ewOutputBuilder_->setMeshReader(&userMesher);
    ewOutputBuilder_->setParams(seissolParameters.output.elementwiseParameters);
    ewOutputBuilder_->setSimulationCount(simulationSettings.simulationCount,
                                         simulationSettings.fusedCount);
  }
  if (!elementwiseEnabled && !pointEnabled) {
    logInfo() << "No dynamic rupture output enabled";
  }
}

void OutputManager::setLtsData(LTS::Storage& userWpStorage,
                               LTS::Backmap& userWpBackmap,
                               DynamicRupture::Storage& userDrStorage) {
  wpStorage_ = &userWpStorage;
  wpBackmap_ = &userWpBackmap;
  drStorage_ = &userDrStorage;
  impl_->setLtsData(userWpStorage, userWpBackmap, userDrStorage);
  initFaceToLtsMap();
  const auto& seissolParameters = seissolInstance_.parameters();
  const bool bothEnabled = seissolParameters.drParameters.outputPointType ==
                           seissol::initializer::parameters::OutputType::AtPickpointAndElementwise;
  const bool pointEnabled = seissolParameters.drParameters.outputPointType ==
                                seissol::initializer::parameters::OutputType::AtPickpoint ||
                            bothEnabled;
  const bool elementwiseEnabled = seissolParameters.drParameters.outputPointType ==
                                      seissol::initializer::parameters::OutputType::Elementwise ||
                                  bothEnabled;
  if (pointEnabled) {
    ppOutputBuilder_->setLtsData(userWpStorage, userWpBackmap, userDrStorage);
    ppOutputBuilder_->setVariableList(impl_->getOutputVariables());
    ppOutputBuilder_->setFaceToLtsMap(&faceToLtsMap_);
  }
  if (elementwiseEnabled) {
    ewOutputBuilder_->setLtsData(userWpStorage, userWpBackmap, userDrStorage);
    ewOutputBuilder_->setFaceToLtsMap(&faceToLtsMap_);
  }
}

namespace {
//! @brief The file grouping a time series mode asks the writer for; none if there is no mode.
std::optional<io::instance::geometry::WriterGroup>
    writerGroupOf(std::optional<seissol::initializer::parameters::TimeSeriesMode> mode) {
  if (!mode.has_value()) {
    return std::nullopt;
  }
  switch (mode.value()) {
  case seissol::initializer::parameters::TimeSeriesMode::Incremental:
    return io::instance::geometry::WriterGroup::IncrementalSnapshot;
  case seissol::initializer::parameters::TimeSeriesMode::Monolith:
    return io::instance::geometry::WriterGroup::Monolith;
  case seissol::initializer::parameters::TimeSeriesMode::Snapshot:
    return io::instance::geometry::WriterGroup::FullSnapshot;
  }
  return io::instance::geometry::WriterGroup::FullSnapshot;
}

//! The samples of the on-fault receivers are taken on streams of their own, and have to be
//! complete before the host reads them.
void waitForPickpointSamples(
    std::unordered_map<std::size_t, std::shared_ptr<ReceiverOutputData>>& outputData) {
  for (auto& [layerId, data] : outputData) {
    if (data->hostQueue != nullptr) {
      data->hostQueue->drain();
    }
    if (data->extraRuntime.has_value()) {
      data->extraRuntime->wait();
    }
  }
}

} // namespace

void OutputManager::initElementwiseOutput() {
  logInfo() << "Setting up the fault output.";
  ewOutputBuilder_->build(ewOutputData_);
  const auto& seissolParameters = seissolInstance_.parameters();
  // the receivers of the simulations of the run follow each other
  const auto numSimulations = seissolInstance_.memoryManager().simulationSettings().simulationCount;

  const auto& receivers = ewOutputData_->receivers;
  // the receivers in the order of the output: cell by cell, then point by point, and simulation by
  // simulation
  const auto& outputOrder = ewOutputData_->outputOrder;

  const double writeInterval = seissolParameters.output.elementwiseParameters.printTimeIntervalSec;

  const auto orderPre = seissolParameters.output.elementwiseParameters.vtkorder;

  const auto order = static_cast<uint32_t>(std::max(0, orderPre));

  const auto dataCount =
      io::instance::geometry::numPoints(order, io::instance::geometry::Shape::Triangle);
  const auto pointCount = io::instance::geometry::numPoints(
      std::max(order, 1U), io::instance::geometry::Shape::Triangle);

  const auto format = orderPre < 0 ? io::instance::geometry::WriterFormat::Xdmf
                                   : io::instance::geometry::WriterFormat::Vtk;

  const auto config = io::instance::geometry::WriterConfig{
      .order = order,
      .format = format,
      .backend = seissolParameters.output.xdmfWriterBackend ==
                         seissol::initializer::parameters::XdmfBackend::Posix
                     ? io::instance::geometry::WriterBackend::Binary
                     : io::instance::geometry::WriterBackend::Hdf5,
      .time = io::instance::geometry::supportedWriterGroup(
          writerGroupOf(seissolParameters.output.elementwiseParameters.timeSeries),
          format,
          "elementwise fault"),
      .compress = seissolParameters.output.hdfcompress};

  auto writer = io::instance::geometry::GeometryWriter(
      "fault",
      receivers.size() / dataCount / numSimulations,
      io::instance::geometry::Shape::Triangle,
      config,
      1,

      [=, &receivers, &outputOrder](double* target, std::size_t index, std::size_t) {
        if (order > 0) {
          for (std::size_t i = 0; i < pointCount; ++i) {
            for (std::size_t j = 0; j < Cell::Dim; ++j) {
              target[i * Cell::Dim + j] =
                  receivers[outputOrder[(pointCount * index + i) * numSimulations]].global[j];
            }
          }
        } else {
          const auto& triangle = receivers[outputOrder[index * numSimulations]].globalTriangle;
          for (std::size_t i = 0; i < pointCount; ++i) {
            for (std::size_t j = 0; j < Cell::Dim; ++j) {
              target[i * Cell::Dim + j] = triangle.point(i)[j];
            }
          }
        }
      });

  const auto rank = seissol::Mpi::mpi.rank();
  writer.addCellData<int>(
      "partition", {}, true, [=](int* target, std::size_t, std::size_t) { target[0] = rank; });

  writer.addCellData<int>(
      "fault-tag",
      {},
      true,
      [=, &receivers, &outputOrder](int* target, std::size_t index, std::size_t) {
        *target = faultTagOfCell(receivers, outputOrder, index, dataCount, numSimulations);
      });

  writer.addCellData<std::size_t>(
      "global-id",
      {},
      true,
      [=, &receivers, &outputOrder](std::size_t* target, std::size_t index, std::size_t) {
        *target = globalFaceIdOfCell(receivers, outputOrder, index, dataCount, numSimulations);
      });

  misc::forEach(ewOutputData_->vars, [&](const auto& var, int i) {
    if (var.isActive) {
      for (std::size_t d = 0; d < var.dim(); ++d) {
        const auto* data = var[d];
        const auto variableName = [&](std::size_t d, std::size_t s) {
          if (numSimulations > 1) {
            return VariableLabels[i][d] + "-" + std::to_string(s);
          } else {
            return VariableLabels[i][d];
          }
        };
        for (std::size_t s = 0; s < numSimulations; ++s) {
          writer.addGeometryOutput<double>(
              variableName(d, s),
              std::vector<std::size_t>(),
              false,
              [=, &outputOrder](double* target, std::size_t index, std::size_t) {
                for (std::size_t i = 0; i < dataCount; ++i) {
                  target[i] = data[outputOrder[(dataCount * index + i) * numSimulations + s]];
                }
              });
        }
      }
    }
  });

  auto& self = *this;
  writer.addHook([&](std::size_t, double time) {
    self.seissolInstance_.dofSync().syncDofs(time);
    self.evaluateElementwiseOutput(time);
  });

  io::writer::ScheduledWriter schedWriter;
  schedWriter.interval = writeInterval;
  schedWriter.extraTimes = seissolParameters.output.elementwiseParameters.extraTimes;
  schedWriter.name = "fault";
  schedWriter.planWrite = writer.makeWriter();
  // the data of the faces comes from the device at the synchronization point itself
  schedWriter.capture = [&self](double /*time*/) { self.gatherElementwiseOutput(); };
  // the faces gather their data from the device themselves; the halo exchange of the unknowns
  // before (dofSync) reads those of the cells
  schedWriter.hostData = {};
  schedWriter.hostData.add<LTS::Dofs>(*wpStorage_).addVariables(*drStorage_);

  seissolInstance_.outputManager().addOutput(schedWriter);
}

std::array<double, 6> OutputManager::initialStress(const ReceiverOutputData& outputData,
                                                   std::size_t index) {
  // every stress source in effect at the start, aligned with strike and dip
  const auto& receiver = outputData.receivers[index];
  // the receivers of a point are numbered contiguously, so the point is the last one whose
  // receivers start at or before this one
  const auto& receiverOffset = outputData.topology.receiverOffset;
  const auto point = static_cast<std::size_t>(std::ranges::upper_bound(receiverOffset, index) -
                                              receiverOffset.begin() - 1);
  const auto& face = outputData.topology.faces[outputData.topology.points[point].faceId];
  const auto position = faceToLtsMap_.get(receiver.faultFaceIndex.value(), receiver.copy);
  const auto sourceCount = dr::stressSourceCount(seissolInstance_.parameters().drParameters);
  auto& drLayer = drStorage_->layer(position.color);

  std::array<double, 6> rotatedInitialStress{};
  dispatchConfig(drLayer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    const auto* stresses = drLayer.var<DynamicRupture::StressSourceInFaultCS>(cfg);
    const auto* onsets = drLayer.var<DynamicRupture::StressSourceOnset>(cfg);
    const auto* riseTimes = drLayer.var<DynamicRupture::StressSourceRiseTime>(cfg);
    auto unrotatedInitialStress =
        dr::stressAtTime<Cfg>(&stresses[position.cell * sourceCount],
                              &riseTimes[position.cell * sourceCount],
                              &onsets[position.cell * sourceCount],
                              sourceCount,
                              static_cast<std::uint32_t>(receiver.gpIndex),
                              static_cast<real>(0.0));

    constexpr auto Variant = configIdOf<Cfg>();
    const auto& transform = std::get<FaceTransform<Cfg>>(face.transform);
    runtime::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;
    alignAlongDipAndStrikeKernel.stressRotationMatrix = runtime::init::stressRotationMatrix::view(
        Variant, transform.stressGlbToDipStrikeAligned.data());
    alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix =
        runtime::init::reducedFaceAlignedMatrix::view(Variant,
                                                      transform.stressFaceAlignedToGlb.data());

    std::array<real, 6> rotatedStress{};
    alignAlongDipAndStrikeKernel.initialStress =
        runtime::init::initialStress::view(Variant, unrotatedInitialStress.data());
    alignAlongDipAndStrikeKernel.rotatedStress =
        runtime::init::rotatedStress::view(Variant, rotatedStress.data());
    alignAlongDipAndStrikeKernel.execute(Variant);
    std::copy(rotatedStress.begin(), rotatedStress.end(), rotatedInitialStress.begin());
  });
  return rotatedInitialStress;
}

void OutputManager::initPickpointOutput() {
  logInfo() << "Setting up on-fault receivers.";
  ppOutputBuilder_->build(ppOutputData_);
  if (isDeviceOn() && useHostActor(seissolInstance_.env())) {
    // the host actor takes the samples, from buffers that hold the derivatives, then the variables
    for (auto& [layerId, data] : ppOutputData_) {
      if (data->deviceDataCollector == nullptr) {
        continue;
      }
      const auto aligned = [](std::size_t bytes) {
        return (bytes + Alignment - 1) / Alignment * Alignment;
      };
      // the start of the step, the derivatives, the variables
      data->dataOffset = aligned(sizeof(double));
      data->variablesOffset =
          aligned(data->dataOffset + data->deviceDataCollector->gatheredBytes());
      const auto bytes =
          data->variablesOffset +
          (data->deviceVariables != nullptr ? data->deviceVariables->gatheredBytes() : 0);
      data->hostQueue = std::make_unique<parallel::runtime::HostActor::Queue>(bytes);
      data->extraRuntime.reset();
    }
  }
  const auto& seissolParameters = seissolInstance_.parameters();
  const auto numSimulations = seissolInstance_.memoryManager().simulationSettings().simulationCount;

  if (seissolParameters.output.pickpointParameters.format ==
      seissol::initializer::parameters::ReceiverOutputFormat::Hdf5) {
    initPickpointTable();
    return;
  }

  for (auto& [id, outputData] : ppOutputData_) {
    // A file holds one receiver. With fused simulations, a sample takes a row per simulation, in
    // the order of their index, which a column of its own names -- the layout of the HDF5 table.
    std::stringstream variables;
    variables << "VARIABLES = \"Time\"";
    if (numSimulations > 1) {
      variables << " ,\"SimulationIndex\"";
    }
    misc::forEach(outputData->vars, [&variables](const auto& var, int i) {
      if (var.isActive) {
        for (std::size_t dim = 0; dim < var.dim(); ++dim) {
          variables << " ,\"" << VariableLabels[i][dim] << '\"';
        }
      }
    });

    std::map<std::size_t, std::vector<std::size_t>> simulationsOfReceiver;
    for (std::size_t i = 0; i < outputData->receivers.size(); ++i) {
      simulationsOfReceiver[outputData->receivers[i].globalReceiverIndex.value()].push_back(i);
    }

    auto& files = ppFiles_[id];
    files.clear();
    // (with OpenMP enabled, Clang 18 does not let a lambda capture the structured binding
    // outputData itself)
    const auto& receivers = outputData->receivers;
    for (auto& [index, simulations] : simulationsOfReceiver) {
      std::ranges::sort(simulations, [&receivers](std::size_t a, std::size_t b) {
        return receivers[a].simIndex < receivers[b].simIndex;
      });

      auto fileName =
          buildIndexedMPIFileName(seissolInstance_.outputPrefix(), index + 1, "faultreceiver");
      seissol::generateBackupFileIfNecessary(fileName, "dat", {backupTimeStamp_});
      fileName += ".dat";
      files.push_back(PickpointFile{.fileName = fileName, .indices = simulations});

      if (std::filesystem::exists(fileName)) {
        continue;
      }
      std::ofstream file(fileName, std::ios_base::out);
      if (!file.is_open()) {
        logError() << "Cannot open fault receiver file" << fileName;
      }

      const auto& receiver = outputData->receivers[simulations.front()];
      const auto& point = receiver.global;
      file << "TITLE = \"Temporal Signal for fault receiver number " << (index + 1) << "\"\n";
      file << variables.str() << '\n';
      file << "# x1\t" << makeFormatted(point[0]) << '\n';
      file << "# x2\t" << makeFormatted(point[1]) << '\n';
      file << "# x3\t" << makeFormatted(point[2]) << '\n';
      file << "# face-global-id\t" << receiver.globalFaultFaceId() << '\n';
      file << "# plus-cell-global-id\t" << receiver.elementGlobalIndex.value() << '\n';
      // sides are int8_t; print them as numbers, not as characters
      file << "# plus-face-side\t" << static_cast<int>(receiver.localFaceSideId.value()) << '\n';
      file << "# minus-cell-global-id\t" << receiver.elementNeighborGlobalIndex.value() << '\n';
      file << "# minus-face-side\t" << static_cast<int>(receiver.localNeighborFaceSideId.value())
           << '\n';

      // a value per simulation, in the order of the rows of a sample
      std::vector<std::array<double, 6>> stresses;
      stresses.reserve(simulations.size());
      for (const auto simulation : simulations) {
        stresses.push_back(initialStress(*outputData, simulation));
      }
      using namespace misc::quantity_indices;
      const std::array<std::pair<const char*, QuantityIndices>, 3> components{
          std::pair{"P_0", XX}, std::pair{"T_s", XY}, std::pair{"T_d", XZ}};
      for (const auto& [label, component] : components) {
        file << "# " << label;
        for (const auto& stress : stresses) {
          file << '\t' << makeFormatted(stress[component]);
        }
        file << '\n';
      }
      file << "# run-id\t" << seissolInstance_.runId() << '\n';
    }
  }

  // The files get appended to by the executor of the rank holding the receivers, rather than the
  // rank itself, whose main thread would wait for the file system. Every rank takes part, also one
  // without on-fault receivers: the output is set up collectively.
  io::writer::ScheduledWriter scheduled;
  scheduled.name = "faultreceivers";
  scheduled.interval = seissolParameters.output.pickpointParameters.writeInterval;
  // the fault receivers take their samples into buffers of their own
  scheduled.hostData = {};
  // the samples cached since the last write get formatted at the synchronization point, before the
  // next epoch adds to the cache
  scheduled.capture = [this](double /*time*/) { takePickpointText(); };
  scheduled.planWrite = [this](const std::string& /*prefix*/,
                               std::size_t /*counter*/,
                               double /*time*/) { return planPickpointText(); };
  seissolInstance_.outputManager().addOutput(scheduled);
}

void OutputManager::init() {
  if (ewOutputBuilder_) {
    initElementwiseOutput();
  }
  if (ppOutputBuilder_) {
    initPickpointOutput();
  }
}

void OutputManager::initFaceToLtsMap() {
  if (drStorage_ != nullptr) {
    faceToLtsMap_.setSize(meshReader_->getFault().size(), wpBackmap_->copyCount());

    const auto* globalFaceInformation = drStorage_->var<DynamicRupture::FaceInformation>();
    for (auto& layer : drStorage_->leaves()) {
      const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
      for (size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {

        faceToLtsMap_.addElement(layer.id(),
                                 globalFaceInformation,
                                 faceInformation,
                                 faceInformation[ltsFace].meshFace,
                                 faceInformation[ltsFace].copy,
                                 ltsFace);
      }
    }
  }
  impl_->setFaceToLtsMap(&faceToLtsMap_);
}

void OutputManager::ensureCacheLevel(ReceiverOutputData& outputData) {
  if (outputData.currentCacheLevel >= outputData.maxCacheLevel) {
    // our calculation was off (maybe due to many intermediate sync points), so resize

    outputData.maxCacheLevel = outputData.currentCacheLevel + 1;
    const auto newCacheLevel = outputData.maxCacheLevel;
    outputData.cachedTime.resize(newCacheLevel);
    misc::forEach(outputData.vars,
                  [newCacheLevel](auto& var, int) { var.resizeCache(newCacheLevel); });
  }
}

bool OutputManager::hasPickpoints(std::size_t layerId) const {
  return this->ppOutputBuilder_ && ppOutputData_.contains(layerId);
}

parallel::runtime::StreamRuntime* OutputManager::pickpointRuntime(std::size_t layerId) {
  const auto& outputData = ppOutputData_.at(layerId);
  return outputData->extraRuntime.has_value() ? &outputData->extraRuntime.value() : nullptr;
}

parallel::runtime::StreamRuntime&
    OutputManager::gatherPickpointData(std::size_t layerId,
                                       [[maybe_unused]] const double* deviceClock,
                                       [[maybe_unused]] double* stepStart,
                                       [[maybe_unused]] double* stepStartOnDevice,
                                       [[maybe_unused]] double hostTime,
                                       parallel::runtime::StreamRuntime& runtime) {
  const auto& outputData = ppOutputData_.at(layerId);
#ifdef ACL_DEVICE
  if (outputData->extraRuntime.has_value()) {
    runtime.eventSync(outputData->extraRuntime->eventRecord());
  }
  // by a kernel, as the copy engines may be busy with a large copy of another stream
  kernels::device::aux::hostcopy::copyToHost(
      stepStartOnDevice, deviceClock, sizeof(double), runtime.stream());
  ReceiverOutput::gatherFaultOutput(outputData, runtime);
  if (outputData->extraRuntime.has_value()) {
    outputData->extraRuntime->eventSync(runtime.eventRecord());
  }
#else
  *stepStart = hostTime;
#endif
  return outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;
}

bool OutputManager::postPickpointsAtRunTime(std::size_t layerId,
                                            const double* deviceClock,
                                            parallel::runtime::StreamRuntime& runtime,
                                            std::function<void(double)> record) {
  const auto& outputData = ppOutputData_.at(layerId);
  if (!isDeviceOn() || outputData->hostQueue == nullptr) {
    return false;
  }
  const auto staging = ReceiverOutput::gatherForHost(outputData, runtime, true, deviceClock);
  outputData->hostQueue->post(
      runtime, staging, [outputData, record = std::move(record)](const void* data) {
        outputData->gathered = data;
        std::invoke(record, *static_cast<const double*>(data));
        outputData->gathered = nullptr;
      });
  return true;
}

void OutputManager::evaluatePickpointOutput(std::size_t layerId,
                                            double time,
                                            double stepSize,
                                            double inStep) {
  const auto& seissolParameters = seissolInstance_.parameters();
  const auto& outputData = ppOutputData_.at(layerId);
  ensureCacheLevel(*outputData);
  impl_->evaluateFaultOutput(seissol::initializer::parameters::OutputType::AtPickpoint,
                             seissolParameters.drParameters.slipRateOutputType,
                             outputData,
                             time,
                             stepSize,
                             inStep);
}

void OutputManager::recordPickpointOutput(std::size_t layerId,
                                          double time,
                                          double stepSize,
                                          double inStep,
                                          parallel::runtime::StreamRuntime& runtime) {
  if (!hasPickpoints(layerId)) {
    return;
  }
  const auto& seissolParameters = seissolInstance_.parameters();
  const auto& outputData = ppOutputData_.at(layerId);
  if (outputData->currentCacheLevel >= outputData->maxCacheLevel) {
    // On CUDA and SYCL, calcFaultOutput leaves the samples to a host function on a stream, which
    // runs once the friction law is done, and stores into whatever memory the cache has at that
    // time. Growing the cache moves it, and a sample stored into the old memory while it is being
    // moved is lost. Hence, all samples taken so far have to be in first. Likewise for the host
    // actor.
    if (outputData->hostQueue != nullptr) {
      outputData->hostQueue->drain();
    } else {
      auto& sampleRuntime =
          outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;
      sampleRuntime.wait();
    }
  }
  ensureCacheLevel(*outputData);

  impl_->calcFaultOutput(seissol::initializer::parameters::OutputType::AtPickpoint,
                         seissolParameters.drParameters.slipRateOutputType,
                         outputData,
                         runtime,
                         time,
                         stepSize,
                         inStep);
}

void OutputManager::recordInitialPickpointOutput(double time) {
  if (!this->ppOutputBuilder_) {
    return;
  }
  for (const auto& [id, _] : ppOutputData_) {
    // at the start of the expansion the cells hold before the first step; the step size only scales
    // the time basis, and has to be positive for that
    recordPickpointOutput(id, time, 1.0, 0.0, runtime_);
    finishPickpointStep(id, true, runtime_);
  }
}

void OutputManager::finishPickpointStep(std::size_t layerId,
                                        bool sampled,
                                        parallel::runtime::StreamRuntime& runtime) {
  if (!hasPickpoints(layerId)) {
    return;
  }
  const auto& outputData = ppOutputData_.at(layerId);
  if (isDeviceOn() && outputData->hostQueue != nullptr) {
    // the friction state at the end of the step, in a buffer of its own for the host actor
    const auto staging = ReceiverOutput::gatherForHost(outputData, runtime, false);
    outputData->hostQueue->post(runtime, staging, [this, outputData](const void* data) {
      outputData->gathered = data;
      impl_->keepStepStart(outputData);
      outputData->gathered = nullptr;
    });
    return;
  }
  if constexpr (isDeviceOn()) {
    if (!sampled) {
      // in the order of the streams that calcFaultOutput() keeps
      if (outputData->extraRuntime.has_value()) {
        runtime.eventSync(outputData->extraRuntime->eventRecord());
      }
      ReceiverOutput::gatherFaultState(outputData, runtime);
      if (outputData->extraRuntime.has_value()) {
        outputData->extraRuntime->eventSync(runtime.eventRecord());
      }
    }
  }
  auto& callRuntime =
      outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;
  callRuntime.enqueueHost([this, outputData] { impl_->keepStepStart(outputData); });
}

void OutputManager::finishPickpointStepNow(std::size_t layerId) {
  impl_->keepStepStart(ppOutputData_.at(layerId));
}

void OutputManager::initPickpointTable() {
  const auto& seissolParameters = seissolInstance_.parameters();

  // A receiver of the fault output is one point of one simulation, so what it records is the
  // time plus the active components -- the per-simulation column names the text files carry are
  // a row of their own here.
  std::vector<io::instance::point::TableQuantity> quantitySet;
  quantitySet.push_back(io::instance::point::TableQuantity{
      .name = "Time", .datatype = io::datatype::inferDatatype<double>()});
  // A rank without on-fault receivers has no point to describe; the table learns the quantity
  // sets of the other ranks when it groups the points.
  if (!ppOutputData_.empty()) {
    misc::forEach(ppOutputData_.begin()->second->vars, [&](const auto& var, int i) {
      if (var.isActive) {
        for (std::size_t dim = 0; dim < var.dim(); ++dim) {
          quantitySet.push_back(io::instance::point::TableQuantity{
              .name = VariableLabels[i][dim], .datatype = io::datatype::inferDatatype<double>()});
        }
      }
    });
  }

  // the rows of a rank are its receivers by the number they have in the receiver file, and the
  // simulations of one of them next to each other
  ppTableRows_.clear();
  for (const auto& [layerId, outputData] : ppOutputData_) {
    for (std::size_t point = 0; point < outputData->receivers.size(); ++point) {
      ppTableRows_.emplace_back(layerId, point);
    }
  }
  std::ranges::sort(ppTableRows_, [this](const auto& a, const auto& b) {
    const auto& left = ppOutputData_.at(a.first)->receivers[a.second];
    const auto& right = ppOutputData_.at(b.first)->receivers[b.second];
    return std::make_tuple(left.globalReceiverIndex.value(), left.simIndex) <
           std::make_tuple(right.globalReceiverIndex.value(), right.simIndex);
  });

  const std::vector<std::vector<io::instance::point::TableQuantity>> pointQuantities(
      ppTableRows_.size(), quantitySet);
  ppTable_ = std::make_unique<io::instance::point::Hdf5Table>(
      "faultreceivers",
      pointQuantities,
      seissol::Mpi::mpi.comm(),
      seissolParameters.output.pickpointParameters.samplechunk);

  // what the header of a text file states about a receiver, as a column each
  std::vector<std::uint64_t> receiverIds;
  std::vector<std::uint64_t> simulations;
  std::vector<std::uint64_t> faceIds;
  std::vector<std::int64_t> plusCells;
  std::vector<std::int64_t> plusSides;
  std::vector<std::int64_t> minusCells;
  std::vector<std::int64_t> minusSides;
  std::vector<double> coordinates;
  for (const auto& [layerId, point] : ppTableRows_) {
    const auto& receiver = ppOutputData_.at(layerId)->receivers[point];
    receiverIds.push_back(static_cast<std::uint64_t>(receiver.globalReceiverIndex.value()));
    simulations.push_back(static_cast<std::uint64_t>(receiver.simIndex));
    faceIds.push_back(static_cast<std::uint64_t>(receiver.globalFaultFaceId()));
    plusCells.push_back(static_cast<std::int64_t>(receiver.elementGlobalIndex.value()));
    plusSides.push_back(receiver.localFaceSideId.value());
    minusCells.push_back(static_cast<std::int64_t>(receiver.elementNeighborGlobalIndex.value()));
    minusSides.push_back(receiver.localNeighborFaceSideId.value());
    for (std::size_t dimension = 0; dimension < Cell::Dim; ++dimension) {
      coordinates.push_back(receiver.global[dimension]);
    }
  }
  ppTable_->addPointData("ReceiverId", {}, receiverIds);
  ppTable_->addPointData("SimulationIndex", {}, simulations);
  ppTable_->addPointData("FaceId", {}, faceIds);
  ppTable_->addPointData("PlusCellId", {}, plusCells);
  ppTable_->addPointData("PlusFaceSide", {}, plusSides);
  ppTable_->addPointData("MinusCellId", {}, minusCells);
  ppTable_->addPointData("MinusFaceSide", {}, minusSides);
  ppTable_->addPointData("Coordinates", {Cell::Dim}, coordinates);

  // the stress the fault starts out under, as the P_0, T_s and T_d of the header of a text file
  std::vector<double> initialStresses;
  initialStresses.reserve(ppTableRows_.size() * 3);
  for (const auto& [layerId, point] : ppTableRows_) {
    const auto stress = initialStress(*ppOutputData_.at(layerId), point);
    using namespace misc::quantity_indices;
    initialStresses.push_back(stress[XX]);
    initialStresses.push_back(stress[XY]);
    initialStresses.push_back(stress[XZ]);
  }
  ppTable_->addPointData("InitialStress", {3}, initialStresses);

  io::writer::ScheduledWriter scheduled;
  scheduled.name = "faultreceivers";
  scheduled.interval = seissolParameters.output.pickpointParameters.writeInterval;
  // the fault receivers take their samples into buffers of their own
  scheduled.hostData = {};
  // the samples get taken into the table at the synchronization point, before the next epoch
  // adds to the cache
  scheduled.capture = [this](double /*time*/) { collectPickpointSamples(); };
  scheduled.planWrite = ppTable_->makeWriter();
  seissolInstance_.outputManager().addOutput(scheduled);
}

void OutputManager::collectPickpointSamples() {
  waitForPickpointSamples(ppOutputData_);
  const auto& grouping = ppTable_->grouping();

  // How far a table grows has to be the same everywhere, and the clusters a rank holds do not all
  // cache the same number of samples between two writes.
  std::vector<std::size_t> samples(grouping.groupCount(), 0);
  for (std::size_t row = 0; row < ppTableRows_.size(); ++row) {
    const auto group = grouping.group[row];
    samples[group] =
        std::max(samples[group], ppOutputData_.at(ppTableRows_[row].first)->currentCacheLevel);
  }
  if (!samples.empty()) {
    seissol::Mpi::mpi.allreduceContainer(samples, MPI_MAX);
  }

  std::vector<double*> storage(grouping.groupCount(), nullptr);
  for (std::size_t group = 0; group < grouping.groupCount(); ++group) {
    auto* prepared = ppTable_->prepare(group, samples[group]);
    storage[group] = reinterpret_cast<double*>(prepared);
    // A receiver that cached fewer samples than the longest one of its table leaves the rest of
    // its column unset, and a zero there is a value a reader cannot tell from a measurement.
    const auto values = samples[group] * ppTable_->localPointCount(group) *
                        ppTable_->sampleSize(group) / sizeof(double);
    std::fill_n(storage[group], values, std::numeric_limits<double>::quiet_NaN());
  }

  for (std::size_t row = 0; row < ppTableRows_.size(); ++row) {
    // named rather than bound, since the lambda below captures the point, which Clang 18 does not
    // allow for a structured binding with OpenMP enabled
    const auto layerId = ppTableRows_[row].first;
    const auto point = ppTableRows_[row].second;
    auto& outputData = *ppOutputData_.at(layerId);
    const auto group = grouping.group[row];
    const auto column = ppTable_->localRow(row);
    const auto points = ppTable_->localPointCount(group);
    const auto components = ppTable_->sampleSize(group) / sizeof(double);

    for (std::size_t level = 0; level < std::min(outputData.currentCacheLevel, samples[group]);
         ++level) {
      auto* target = storage[group] + (level * points + column) * components;
      std::size_t position = 0;
      target[position++] = outputData.cachedTime[level];
      misc::forEach(outputData.vars, [&](const auto& var, int) {
        if (var.isActive) {
          for (std::size_t dim = 0; dim < var.dim(); ++dim) {
            target[position++] = var(dim, level, point);
          }
        }
      });
    }
  }

  for (auto& [layerId, outputData] : ppOutputData_) {
    outputData->currentCacheLevel = 0;
  }
}

void OutputManager::takePickpointText() {
  waitForPickpointSamples(ppOutputData_);
  const auto numSimulations = seissolInstance_.memoryManager().simulationSettings().simulationCount;
  for (auto& [layerId, outputData] : ppOutputData_) {
    for (const auto& ppfile : ppFiles_.at(layerId)) {
      std::stringstream data;
      for (size_t level = 0; level < outputData->currentCacheLevel; ++level) {
        // a row per simulation, in the order the file holds them in; the output variables are
        // indexed per receiver
        for (const std::size_t receiverId : ppfile.indices) {
          data << makeFormatted(outputData->cachedTime[level]) << '\t';
          if (numSimulations > 1) {
            data << outputData->receivers[receiverId].simIndex << '\t';
          }
          auto recordResults = [receiverId, level, &data](const auto& var, int) {
            if (var.isActive) {
              for (std::size_t dim = 0; dim < var.dim(); ++dim) {
                data << makeFormatted(var(dim, level, receiverId)) << '\t';
              }
            }
          };
          misc::forEach(outputData->vars, recordResults);
          data << '\n';
        }
      }

      takenPickpointText_.emplace_back(ppfile.fileName, data.str());
    }
    outputData->currentCacheLevel = 0;
  }
}

io::writer::Writer OutputManager::planPickpointText() {
  // the executor is done with the records of the last write (see WriterModule::processSyncPoint)
  ppRecords_.clear();
  for (const auto& [fileName, data] : takenPickpointText_) {
    if (!data.empty()) {
      ppRecords_.add(fileName, data);
    }
  }
  takenPickpointText_.clear();

  io::writer::Writer writer;
  writer.addInstruction(io::writer::instructions::FileAppendWrite::create(ppRecords_));
  return writer;
}

void OutputManager::gatherElementwiseOutput() {
  if constexpr (isDeviceOn()) {
    if (this->ewOutputBuilder_) {
      ReceiverOutput::gatherFaultOutput(ewOutputData_, runtime_);
      runtime_.wait();
    }
  }
}

void OutputManager::evaluateElementwiseOutput(double time) {
  if (this->ewOutputBuilder_) {
    const auto& seissolParameters = seissolInstance_.parameters();
    // at a synchronization point every cluster has just completed a time step ending here, so this
    // is also the time the stored friction state belongs to: the end of the step
    impl_->evaluateFaultOutput(seissol::initializer::parameters::OutputType::Elementwise,
                               seissolParameters.drParameters.slipRateOutputType,
                               ewOutputData_,
                               time,
                               1.0,
                               1.0);
  }
}
} // namespace seissol::dr::output
