// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/Output/OutputManager.h"

#include "Common/Filesystem.h"
#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Output/Builders/ElementWiseBuilder.h"
#include "DynamicRupture/Output/Builders/PickPointBuilder.h"
#include "DynamicRupture/Output/DataTypes.h"
#include "DynamicRupture/Output/Geometry.h"
#include "DynamicRupture/Output/OutputAux.h"
#include "DynamicRupture/Output/ReceiverBasedOutput.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "IO/Instance/Mesh/VtkHdf.h"
#include "IO/Writer/Writer.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Parameters/OutputParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Precision.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Backmap.h"
#include "Memory/Tree/Layer.h"
#include "Parallel/Runtime/Stream.h"
#include "ResultWriter/FaultWriterExecutor.h"
#include "SeisSol.h"
#include "Solver/MultipleSimulations.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <ios>
#include <memory>
#include <numeric>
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
  if (index >= 0) {
    suffix << nameSuffix << '-' << makeFormatted<int, WideFormat>(index);
  } else {
    suffix << nameSuffix << "-r" << makeFormatted<int, WideFormat>(seissol::Mpi::mpi.rank());
  }
  return buildFileName(namePrefix, suffix.str(), fileExtension);
}

} // namespace

namespace seissol::dr::output {

OutputManager::OutputManager(std::unique_ptr<ReceiverOutput> concreteImpl,
                             seissol::SeisSol& seissolInstance)
    : seissolInstance_(seissolInstance), ewOutputData_(std::make_shared<ReceiverOutputData>()),
      impl_(std::move(concreteImpl)) {
  backupTimeStamp_ = utils::TimeUtils::timeAsString("%Y-%m-%d_%H-%M-%S", time(nullptr));
}

OutputManager::~OutputManager() = default;

void OutputManager::setInputParam(seissol::geometry::MeshReader& userMesher) {
  using namespace initializer;
  meshReader_ = &userMesher;

  impl_->setMeshReader(&userMesher);

  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();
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
    ppOutputBuilder_->setTimestep(
        seissolInstance_.getMemoryManager().clusterLayout().minimumTimestep,
        seissolParameters.timeStepping.endTime);
  }
  if (elementwiseEnabled) {
    logInfo() << "Enabling 2D fault output";
    ewOutputBuilder_ = std::make_unique<ElementWiseBuilder>();
    ewOutputBuilder_->setMeshReader(&userMesher);
    ewOutputBuilder_->setParams(seissolParameters.output.elementwiseParameters);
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
  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();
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
    ppOutputBuilder_->setFaceToLtsMap(&globalFaceToLtsMap_);
  }
  if (elementwiseEnabled) {
    ewOutputBuilder_->setLtsData(userWpStorage, userWpBackmap, userDrStorage);
    ewOutputBuilder_->setFaceToLtsMap(&globalFaceToLtsMap_);
  }
}

void OutputManager::initElementwiseOutput() {
  logInfo() << "Setting up the fault output.";
  if constexpr (multisim::MultisimEnabled) {
    logWarning() << "The elementwise fault output holds only the first of the"
                 << multisim::NumSimulations
                 << "fused simulations. The fault receivers hold all of them.";
  }
  ewOutputBuilder_->build(ewOutputData_);
  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();

  const auto& receiverPoints = ewOutputData_->receiverPoints;
  const auto cellConnectivity = getCellConnectivity(receiverPoints);
  const auto faultTags = getFaultTags(receiverPoints);
  const auto vertices = getAllVertices(receiverPoints);
  constexpr auto MaxNumVars = std::tuple_size_v<DrVarsT>;
  const auto outputMask = seissolParameters.output.elementwiseParameters.outputMask;
  const auto intMask = convertMaskFromBoolToInt<MaxNumVars>(outputMask);

  const double printTime = seissolParameters.output.elementwiseParameters.printTimeIntervalSec;
  const auto backendType = seissolParameters.output.xdmfWriterBackend;

  if (seissolParameters.output.elementwiseParameters.vtkorder < 0) {
    std::vector<real*> dataPointers;
    auto recordPointers = [&dataPointers](auto& var, int) {
      if (var.isActive) {
        for (std::size_t dim = 0; dim < var.dim(); ++dim) {
          dataPointers.push_back(var[dim]);
        }
      }
    };
    misc::forEach(ewOutputData_->vars, recordPointers);

    std::vector<unsigned> faceIdentifiers(receiverPoints.size());

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < faceIdentifiers.size(); ++i) {
      faceIdentifiers[i] =
          receiverPoints[i].elementGlobalIndex * 4 + receiverPoints[i].localFaceSideId;
    }

    seissolInstance_.faultWriter().init(cellConnectivity.data(),
                                        vertices.data(),
                                        faultTags.data(),
                                        faceIdentifiers.data(),
                                        static_cast<unsigned int>(receiverPoints.size()),
                                        static_cast<unsigned int>(3 * receiverPoints.size()),
                                        &intMask[0],
                                        const_cast<const real**>(dataPointers.data()),
                                        seissolParameters.output.prefix.data(),
                                        printTime,
                                        backendType,
                                        backupTimeStamp_);

    seissolInstance_.faultWriter().setupCallbackObject(this);
  } else {
    // Code to be refactored.

    auto order = seissolParameters.output.elementwiseParameters.vtkorder;
    if (order == 0) {
      logError() << "VTK order 0 is currently not supported for the elementwise fault output.";
    }

    io::instance::mesh::VtkHdfWriter writer(
        "fault", receiverPoints.size() / seissol::init::vtk2d::Shape[order][1], 2, order);

    writer.addPointProjector([=](double* target, std::size_t index) {
      for (std::size_t i = 0; i < seissol::init::vtk2d::Shape[order][1]; ++i) {
        for (int j = 0; j < 3; ++j) {
          target[i * 3 + j] =
              receiverPoints[seissol::init::vtk2d::Shape[order][1] * index + i].global.coords[j];
        }
      }
    });

    // the points of a cell follow each other, and belong to the same face
    const std::size_t pointsPerCell = seissol::init::vtk2d::Shape[order][1];

    writer.addCellData<int>("fault-tag", {}, [=, &receiverPoints](int* target, std::size_t index) {
      *target = receiverPoints[index * pointsPerCell].faultTag;
    });

    writer.addCellData<std::size_t>(
        "global-id", {}, [=, &receiverPoints](std::size_t* target, std::size_t index) {
          const auto& point = receiverPoints[index * pointsPerCell];
          *target = point.elementGlobalIndex * 4 + point.localFaceSideId;
        });

    misc::forEach(ewOutputData_->vars, [&](const auto& var, int i) {
      if (var.isActive) {
        for (std::size_t d = 0; d < var.dim(); ++d) {
          auto* data = var[d];
          writer.addPointData<real>(VariableLabels[i][d],
                                    std::vector<std::size_t>(),
                                    [=](real* target, std::size_t index) {
                                      std::memcpy(
                                          target,
                                          data + seissol::init::vtk2d::Shape[order][1] * index,
                                          sizeof(real) * seissol::init::vtk2d::Shape[order][1]);
                                    });
        }
      }
    });

    auto& self = *this;
    writer.addHook([&](std::size_t, double currentTime) {
      seissolInstance_.dofSync().syncDofs(currentTime);
      self.updateElementwiseOutput();
    });

    io::writer::ScheduledWriter schedWriter;
    schedWriter.interval = printTime;
    schedWriter.name = "fault";
    schedWriter.planWrite = writer.makeWriter();

    seissolInstance_.getOutputManager().addOutput(schedWriter);
  }
}

void OutputManager::initPickpointOutput() {
  logInfo() << "Setting up on-fault receivers.";
  ppOutputBuilder_->build(ppOutputData_);
  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();

  seissolInstance_.pickpointWriter().enable(
      seissolParameters.output.pickpointParameters.writeInterval);
  seissolInstance_.pickpointWriter().setupWriter([&]() { flushPickpointDataToFile(); });

  if (seissolParameters.output.pickpointParameters.collectiveio) {
    logError() << "Collective IO for the on-fault receiver output is still under construction.";
  }

  for (auto& [id, outputData] : ppOutputData_) {
    const bool allReceiversInOneFilePerRank =
        seissolParameters.output.pickpointParameters.aggregate;
    auto& files = ppFiles_[id];

    if (allReceiversInOneFilePerRank) {
      // aggregate all receivers per rank

      files.resize(1);
      auto fileName = buildIndexedMPIFileName(seissolParameters.output.prefix, -1, "faultreceiver");
      fileName += ".dat";
      std::vector<std::size_t> receivers(outputData->receiverPoints.size());
      std::iota(receivers.begin(), receivers.end(), 0);
      files[0] = PickpointFile{fileName, receivers};
    } else {
      // aggregate at least all fused simulations

      std::unordered_map<std::size_t, std::vector<std::size_t>> globalIndexMap;
      for (size_t i = 0; i < outputData->receiverPoints.size(); ++i) {
        globalIndexMap[outputData->receiverPoints[i].globalReceiverIndex].push_back(i);
      }

      files.resize(globalIndexMap.size());
      std::size_t counter = 0;
      for (const auto& [index, receivers] : globalIndexMap) {
        auto fileName =
            buildIndexedMPIFileName(seissolParameters.output.prefix, index + 1, "faultreceiver");
        seissol::generateBackupFileIfNecessary(fileName, "dat", {backupTimeStamp_});
        fileName += ".dat";

        files[counter] = PickpointFile{fileName, receivers};
        ++counter;
      }
    }

    std::stringstream baseHeader;

    auto suffix = [&allReceiversInOneFilePerRank](auto pointIndex, auto simIndex) {
      std::string suffix;

      if (allReceiversInOneFilePerRank) {
        suffix += "-" + std::to_string(pointIndex);
      }

      if constexpr (seissol::multisim::MultisimEnabled) {
        suffix += "-" + std::to_string(simIndex);
      }

      return suffix;
    };

    const size_t actualPointCount =
        allReceiversInOneFilePerRank ? outputData->receiverPoints.size() / multisim::NumSimulations
                                     : 1;

    for (std::size_t pointIndex = 0; pointIndex < actualPointCount; ++pointIndex) {
      for (std::size_t simIndex = 0; simIndex < multisim::NumSimulations; ++simIndex) {
        size_t labelCounter = 0;
        auto collectVariableNames =
            [&baseHeader, &labelCounter, &simIndex, &pointIndex, suffix](const auto& var, int) {
              if (var.isActive) {
                for (std::size_t dim = 0; dim < var.dim(); ++dim) {
                  baseHeader << " ,\"" << writer::FaultWriterExecutor::getLabelName(labelCounter)
                             << suffix(pointIndex + 1, simIndex + 1) << '\"';
                  ++labelCounter;
                }
              } else {
                labelCounter += var.dim();
              }
            };
        misc::forEach(outputData->vars, collectVariableNames);
      }
    }

    for (size_t i = 0; i < files.size(); ++i) {
      const auto& ppfile = files[i];

      if (!seissol::filesystem::exists(ppfile.fileName)) {
        std::ofstream file(ppfile.fileName, std::ios_base::out);
        if (file.is_open()) {
          std::stringstream title;

          title << "TITLE = \"Temporal Signal for fault receiver number(s) and simulation(s)";
          for (const auto& gIdx : ppfile.indices) {
            const auto& receiver = outputData->receiverPoints[gIdx];
            const size_t globalIndex = receiver.globalReceiverIndex + 1;
            const size_t simIndex = receiver.simIndex + 1;
            title << " " << globalIndex << "," << simIndex << ";";
          }
          title << "\"";

          file << title.str() << '\n';
          file << "VARIABLES = \"Time\"";

          file << baseHeader.str();

          file << '\n';

          for (const auto& gIdx : ppfile.indices) {
            const auto& receiver = outputData->receiverPoints[gIdx];
            const size_t globalIndex = receiver.globalReceiverIndex + 1;
            const size_t simIndex = receiver.simIndex;
            const auto& point = receiver.global;

            // output coordinates
            if (simIndex == 0) {
              file << "# Receiver number " << globalIndex << '\n';
              file << "# x1\t" << makeFormatted(point[0]) << '\n';
              file << "# x2\t" << makeFormatted(point[1]) << '\n';
              file << "# x3\t" << makeFormatted(point[2]) << '\n';
            }

            // stress info
            std::array<real, 6> rotatedInitialStress{};
            {
              auto [layer, face] = faceToLtsMap_.at(receiver.faultFaceIndex);

              const auto* initialStressVar = layer->var<DynamicRupture::InitialStressInFaultCS>();
              const auto* initialStress = initialStressVar[face];
              std::array<real, 6> unrotatedInitialStress{};
              for (std::size_t stressVar = 0; stressVar < unrotatedInitialStress.size();
                   ++stressVar) {
                unrotatedInitialStress[stressVar] = initialStress[stressVar][receiver.gpIndex];
              }

              seissol::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;
              alignAlongDipAndStrikeKernel.stressRotationMatrix =
                  outputData->stressGlbToDipStrikeAligned[gIdx].data();
              alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix =
                  outputData->stressFaceAlignedToGlb[gIdx].data();

              alignAlongDipAndStrikeKernel.initialStress = unrotatedInitialStress.data();
              alignAlongDipAndStrikeKernel.rotatedStress = rotatedInitialStress.data();
              alignAlongDipAndStrikeKernel.execute();
            }

            file << "# P_0" << simIndex + 1 << "\t" << makeFormatted(rotatedInitialStress[0])
                 << '\n';
            file << "# T_s" << simIndex + 1 << "\t" << makeFormatted(rotatedInitialStress[3])
                 << '\n';
            file << "# T_d" << simIndex + 1 << "\t" << makeFormatted(rotatedInitialStress[5])
                 << '\n';
          }
        } else {
          logError() << "cannot open " << ppfile.fileName;
        }
        file.close();
      }
    }
  }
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
    ::seissol::initializer::StorageBackmap<1> backmap;
    backmap.setSize(meshReader_->getFault().size());

    faceToLtsMap_.resize(meshReader_->getFault().size());
    globalFaceToLtsMap_.resize(faceToLtsMap_.size());

    const auto* globalFaceInformation = drStorage_->var<DynamicRupture::FaceInformation>();
    for (auto& layer : drStorage_->leaves()) {
      const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
      for (size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        faceToLtsMap_[faceInformation[ltsFace].meshFace] = std::make_pair(&layer, ltsFace);
        backmap.addElement(layer.id(),
                           globalFaceInformation,
                           faceInformation,
                           faceInformation[ltsFace].meshFace,
                           ltsFace);
      }
    }

    for (size_t i = 0; i < meshReader_->getFault().size(); ++i) {
      globalFaceToLtsMap_[i] = backmap.get(i);
    }
  }
  impl_->setFaceToLtsMap(&faceToLtsMap_);
}

bool OutputManager::isAtPickpoint(std::size_t layerId, double time, double dt) {
  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();
  const auto iterationStep = iterationSteps_[layerId];
  const bool isFirstStep = iterationStep == 0;
  const double abortTime = seissolParameters.timeStepping.endTime;
  const bool isCloseToTimeOut = (abortTime - time) < (dt * TimeMargin);

  const int printTimeInterval = seissolParameters.output.pickpointParameters.printTimeInterval;
  const bool isOutputIteration = iterationStep % printTimeInterval == 0;

  return (isFirstStep || isOutputIteration || isCloseToTimeOut);
}

void OutputManager::writePickpointOutput(std::size_t layerId,
                                         double time,
                                         double dt,
                                         double meshDt,
                                         double meshInDt,
                                         parallel::runtime::StreamRuntime& runtime) {
  const auto& seissolParameters = seissolInstance_.getSeisSolParameters();
  if (this->ppOutputBuilder_) {
    if (this->isAtPickpoint(layerId, time, dt)) {
      const auto findResult = ppOutputData_.find(layerId);
      if (findResult != ppOutputData_.end()) {
        const auto& outputData = findResult->second;

        if (outputData->currentCacheLevel >= outputData->maxCacheLevel) {
          // our calculation was off (maybe due to many intermediate sync points), so resize

          // On CUDA and SYCL, calcFaultOutput leaves the samples to a host function on a stream,
          // which runs once the friction law is done, and stores into whatever memory the cache
          // has at that time. Growing the cache moves it, and a sample stored into the old memory
          // while it is being moved is lost. Hence, all samples taken so far have to be in first.
          auto& sampleRuntime =
              outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;
          sampleRuntime.wait();

          outputData->maxCacheLevel = outputData->currentCacheLevel + 1;
          const auto newCacheLevel = outputData->maxCacheLevel;
          outputData->cachedTime.resize(newCacheLevel);
          misc::forEach(outputData->vars,
                        [newCacheLevel](auto& var, int) { var.resizeCache(newCacheLevel); });
        }

        impl_->calcFaultOutput(seissol::initializer::parameters::OutputType::AtPickpoint,
                               seissolParameters.drParameters.slipRateOutputType,
                               outputData,
                               runtime,
                               time,
                               meshDt,
                               meshInDt);
      }
    }
    ++iterationSteps_[layerId];
  }
}

void OutputManager::writePickpointOutput(double time, double dt) {
  for (const auto& [id, _] : ppOutputData_) {
    // At the start of the expansion the cells hold before the first step. The step size only scales
    // the time basis there, and has to be positive for that: the one of poroelastic materials
    // divides by it.
    writePickpointOutput(id, time, dt, 1, 0, runtime_);
  }
}

void OutputManager::flushPickpointDataToFile() {
  // the samples of the on-fault receivers are taken on streams of their own, and have to be
  // complete before the host reads them
  for (auto& [layerId, outputData] : ppOutputData_) {
    if (outputData->extraRuntime.has_value()) {
      outputData->extraRuntime->wait();
    }
  }
  for (auto& [layerId, outputData] : ppOutputData_) {
    for (const auto& ppfile : ppFiles_.at(layerId)) {
      std::stringstream data;
      for (size_t level = 0; level < outputData->currentCacheLevel; ++level) {
        data << makeFormatted(outputData->cachedTime[level]) << '\t';
        for (std::size_t pointId : ppfile.indices) {
          auto recordResults = [pointId, level, &data](const auto& var, int) {
            if (var.isActive) {
              for (std::size_t dim = 0; dim < var.dim(); ++dim) {
                data << makeFormatted(var(dim, level, pointId)) << '\t';
              }
            }
          };
          misc::forEach(outputData->vars, recordResults);
        }
        data << '\n';
      }

      std::ofstream file(ppfile.fileName, std::ios_base::app);
      if (file.is_open()) {
        file << data.str();
      } else {
        logError() << "cannot open" << ppfile.fileName;
      }
      file.close();
    }
    outputData->currentCacheLevel = 0;
  }
}

void OutputManager::updateElementwiseOutput() {
  if (this->ewOutputBuilder_) {
    const auto& seissolParameters = seissolInstance_.getSeisSolParameters();
    impl_->calcFaultOutput(seissol::initializer::parameters::OutputType::Elementwise,
                           seissolParameters.drParameters.slipRateOutputType,
                           ewOutputData_,
                           runtime_);
    runtime_.wait();
  }
}
} // namespace seissol::dr::output
