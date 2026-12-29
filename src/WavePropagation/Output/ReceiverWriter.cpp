// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: John Rekoske

#include "ReceiverWriter.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PointMapper.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Instance/Point/Grouping.h"
#include "Core/IO/Instance/Point/Hdf5Table.h"
#include "Core/IO/Instance/Point/TableWriter.h"
#include "Core/IO/Writer/Instructions/FileAppend.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Modules/Modules.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "WavePropagation/Output/Receiver.h"
#include "WavePropagation/Output/ReceiverParameters.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <ios>
#include <limits>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <ostream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::writer {

ReceiverWriter::ReceiverWriter(RunContext& run) : run_(run) {}

ReceiverWriter::~ReceiverWriter() = default;

Eigen::Vector3d parseReceiverLine(const std::string& line) {
  // what is between the white space, which may also come first
  const std::regex rgx("\\S+");
  std::sregex_token_iterator iter(line.begin(), line.end(), rgx);
  const std::sregex_token_iterator end;
  Eigen::Vector3d coordinates{};
  std::uint32_t numberOfCoordinates = 0;
  for (; iter != end; ++iter, ++numberOfCoordinates) {
    if (numberOfCoordinates >= coordinates.size()) {
      throw std::runtime_error("Too many coordinates in line " + line + ".");
    }
    coordinates[numberOfCoordinates] = std::stod(*iter);
  }
  if (numberOfCoordinates != coordinates.size()) {
    throw std::runtime_error("To few coordinates in line " + line + ".");
  }
  return coordinates;
}

std::vector<Eigen::Vector3d> parseReceiverFile(const std::string& receiverFileName) {
  std::vector<Eigen::Vector3d> points{};

  std::ifstream file{receiverFileName};
  std::string line{};
  while (std::getline(file, line)) {
    const bool onlyWhiteSpace = std::ranges::all_of(line, [](auto& c) {
      return std::isspace(c); // This lambda is needed (opt. argument)
    });
    if (!onlyWhiteSpace) {
      points.emplace_back(parseReceiverLine(line));
    }
  }
  return points;
}

namespace {
// The columns of a row of a text file. With fused simulations, a sample takes a row per
// simulation, which a column of its own names.
std::vector<std::string> textColumns(const kernels::ReceiverCluster& cluster) {
  std::vector<std::string> names{"Time"};
  if (cluster.simulationCount() > 1) {
    names.emplace_back("SimulationIndex");
  }
  const auto quantities = cluster.quantityNames();
  names.insert(names.end(), quantities.begin(), quantities.end());
  return names;
}
} // namespace

std::string ReceiverWriter::fileName(std::size_t pointId) const {
  // the text files of the receivers have always been named after a single receiver, also those of
  // the output named "receivers"
  const auto stem = name_ == "receivers" ? std::string("receiver") : name_;
  std::stringstream fns;
  fns << std::setfill('0') << fileNamePrefix_ << "-" << stem << "-" << std::setw(5)
      << (pointId + 1);
  fns << ".dat";
  return fns.str();
}

void ReceiverWriter::writeHeader(std::size_t pointId,
                                 const Eigen::Vector3d& point,
                                 std::size_t globalId,
                                 const std::vector<std::string>& names) {
  const auto name = fileName(pointId);

  /// \todo Find a nicer solution that is not so hard-coded.
  struct stat fileStat{};
  // Write header if file does not exist
  if (stat(name.c_str(), &fileStat) != 0) {
    std::ofstream file;
    file.open(name);
    file << "TITLE = \"Temporal Signal for receiver number " << std::setfill('0') << std::setw(5)
         << (pointId + 1) << "\"" << '\n';
    file << "VARIABLES = ";

    for (size_t i = 0; i < names.size(); ++i) {
      if (i > 0) {
        file << ",";
      }
      file << "\"" << names[i] << "\"";
    }
    file << '\n';

    // metadata header
    for (int d = 0; d < 3; ++d) {
      file << "# x" << (d + 1) << "       " << std::scientific << std::setprecision(12) << point[d]
           << '\n';
    }
    file << "# cell-global-id " << globalId << '\n';
    file << "# run-id " << run_.runId() << '\n';
    file.close();
  }
}

void ReceiverWriter::init(
    const std::string& fileNamePrefix,
    const std::string& name,
    double endTime,
    const seissol::initializer::parameters::ReceiverOutputParameters& parameters) {
  fileNamePrefix_ = fileNamePrefix;
  name_ = name;
  receiverFileName_ = parameters.fileName;
  samplingInterval_ = parameters.samplingInterval;
  endTime_ = endTime;
  format_ = parameters.format;
  sampleChunk_ = parameters.samplechunk;

  if (parameters.computeRotation) {
    derivedQuantities_.push_back(std::make_shared<kernels::ReceiverRotation>());
  }
  if (parameters.computeStrain) {
    derivedQuantities_.push_back(std::make_shared<kernels::ReceiverStrain>());
  }

  // the interval of the writes, which the outputs registered in addPoints take; they have the
  // synchronization points, also for the text files
  setSyncInterval(std::min(endTime, parameters.writeInterval));
  run_.modules().registerHook(*this, ModuleHook::SimulationStart);
  run_.modules().registerHook(*this, ModuleHook::Shutdown);
}

void ReceiverWriter::addPoints(const seissol::geometry::MeshReader& mesh,
                               const LTS::Backmap& backmap,
                               const kernels::ReceiverCells& cells) {
  std::vector<Eigen::Vector3d> points;
  // Only parse if we have a receiver file
  if (!receiverFileName_.empty()) {
    points = parseReceiverFile(receiverFileName_);
    logInfo() << "Record points read from" << receiverFileName_;
    logInfo() << "Number of record points =" << points.size();
  } else {
    logInfo() << "No record points read.";
  }

  const auto numberOfPoints = points.size();
  std::vector<std::size_t> meshIds(numberOfPoints);

  logInfo() << "Finding meshIds for receivers...";
  const auto contained = initializer::findUniqueMeshIds(
      points.data(), mesh, numberOfPoints, meshIds.data(), initializer::ReceiverTolerance);

  std::vector<short> globalContained(contained.size());
  for (std::size_t i = 0; i < contained.size(); ++i) {
    globalContained[i] = contained[i] ? 1 : 0;
  }

  // Every receiver has a text file, which the rank that has it writes; rank 0 lists them all. It
  // does so before the ranks learn which receivers were found, so none has begun a file by then.
  if (format_ == seissol::initializer::parameters::ReceiverOutputFormat::Csv &&
      Mpi::mpi.rank() == 0) {
    for (std::size_t point = 0; point < numberOfPoints; ++point) {
      run_.writtenFiles().add(fileName(point), name_, io::EarlierFile::Continued);
    }
  }

  Mpi::mpi.allreduceContainer(globalContained, MPI_MAX);

  bool receiversMissing = false;
  for (std::size_t i = 0; i < numberOfPoints; ++i) {
    if (globalContained[i] == 0) {
      logWarning() << "Receiver point" << i << "could not be found. Coordinates:" << points[i](0)
                   << points[i](1) << points[i](2);
      receiversMissing = true;
    }
  }
  if (receiversMissing) {
    logError() << "Some receivers could not be found. Aborting simulation.";
  }

  logInfo() << "Mapping receivers to LTS cells...";
  receiverClusters_.clear();

  // the receivers of a layer are evaluated in the configuration of the layer
  const auto makeCluster = [&](std::size_t layerId) {
    const auto config = cells.storage.layer(layerId).getIdentifier().config;
    return dispatchConfig(config, [&](auto cfg) -> std::shared_ptr<kernels::ReceiverCluster> {
      using Cfg = decltype(cfg);
      // We want to plot all quantities except for the memory variables
      std::vector<std::size_t> quantities(seissol::model::MaterialOf<Cfg>::Quantities.size());
      std::iota(quantities.begin(), quantities.end(), 0);
      return std::make_shared<kernels::ReceiverClusterImpl<Cfg>>(cells.globalData.get<Cfg>(),
                                                                 quantities,
                                                                 samplingInterval_,
                                                                 syncInterval(),
                                                                 derivedQuantities_,
                                                                 run_,
                                                                 cells);
    });
  };

  for (std::size_t point = 0; point < numberOfPoints; ++point) {
    if (contained[point]) {
      const std::size_t meshId = meshIds[point];
      const auto id = backmap.get(meshId, 0).color; // 0 is enough; they all have the same color

      // Make sure that needed empty clusters are initialized.
      for (std::size_t c = receiverClusters_.size(); c <= id; ++c) {
        receiverClusters_.emplace_back(makeCluster(c));
      }

      if (format_ == seissol::initializer::parameters::ReceiverOutputFormat::Csv) {
        writeHeader(point,
                    points[point],
                    mesh.getElements()[meshId].globalId,
                    textColumns(*receiverClusters_[id]));
      }

      receiverClusters_[id]->addReceiver(meshId, point, points[point], mesh, backmap);
    }
  }

  if (format_ == seissol::initializer::parameters::ReceiverOutputFormat::Hdf5) {
    // A row of the table is one receiver of one simulation, as on the fault, so what a sample
    // records is the time and the quantities of that simulation. What a receiver records follows
    // from the material of the element it sits in, so the table is told for every row and gathers
    // those that agree into a table of their own.
    std::vector<std::vector<io::instance::point::TableQuantity>> pointQuantities;
    // which receiver of the file and which simulation a row belongs to, and where it sits
    std::vector<std::uint64_t> pointIds;
    std::vector<std::uint64_t> simulations;
    std::vector<double> coordinates;
    for (const auto& entry : orderedReceivers()) {
      std::vector<io::instance::point::TableQuantity> quantitySet;
      quantitySet.push_back(io::instance::point::TableQuantity{
          .name = "Time", .datatype = io::datatype::inferDatatype<double>()});
      for (const auto& name : entry.cluster->quantityNames()) {
        quantitySet.push_back(io::instance::point::TableQuantity{
            .name = name, .datatype = io::datatype::inferDatatype<double>()});
      }
      for (std::size_t simulation = 0; simulation < entry.cluster->simulationCount();
           ++simulation) {
        pointQuantities.push_back(quantitySet);
        pointIds.push_back(static_cast<std::uint64_t>(entry.receiver->pointId));
        simulations.push_back(static_cast<std::uint64_t>(simulation));
        for (int dimension = 0; dimension < 3; ++dimension) {
          coordinates.push_back(entry.receiver->position[dimension]);
        }
      }
    }

    table_ = std::make_unique<io::instance::point::Hdf5Table>(
        name_, pointQuantities, seissol::Mpi::mpi.comm(), sampleChunk_);
    table_->addPointData("PointId", {}, pointIds);
    table_->addPointData("SimulationIndex", {}, simulations);
    table_->addPointData("Coordinates", {3}, coordinates);

    io::writer::ScheduledWriter scheduled;
    scheduled.name = name_;
    scheduled.interval = syncInterval();
    // the receivers take their samples into buffers of their own
    scheduled.hostData = {};
    // the samples get taken into the table at the synchronization point, before the next epoch
    // adds to them
    scheduled.capture = [this](double /*time*/) {
      stopwatch_.start();
      collectSamples();
      logInfo() << "Collected receivers in" << stopwatch_.stop() << "seconds.";
    };
    scheduled.planWrite = table_->makeWriter();
    run_.outputManager().addOutput(scheduled);
  } else if (numberOfPoints > 0) {
    // A file per receiver, which the executor of the rank holding the receiver appends to, rather
    // than the rank itself, whose main thread would wait for the file system. Every rank takes
    // part, also one without receivers: the output is set up collectively.
    io::writer::ScheduledWriter scheduled;
    scheduled.name = name_;
    scheduled.interval = syncInterval();
    // the receivers take their samples into buffers of their own
    scheduled.hostData = {};
    // the samples get taken at the synchronization point, before the next epoch adds to them
    scheduled.capture = [this](double /*time*/) { takeSamples(); };
    scheduled.planWrite = [this](const std::string& /*prefix*/,
                                 std::size_t /*counter*/,
                                 double /*time*/) { return planText(); };
    run_.outputManager().addOutput(scheduled);
  }
}

std::vector<ReceiverWriter::OrderedReceiver> ReceiverWriter::orderedReceivers() {
  std::vector<OrderedReceiver> receivers;
  for (const auto& cluster : receiverClusters_) {
    for (auto& receiver : *cluster) {
      receivers.push_back(OrderedReceiver{
          .receiver = &receiver, .cluster = cluster.get(), .columns = cluster->ncols()});
    }
  }
  // the rows of a rank are its receivers in the order of the file they were read from, which is
  // the order the point map and the coordinates are written in as well
  std::ranges::sort(receivers, [](const OrderedReceiver& a, const OrderedReceiver& b) {
    return a.receiver->pointId < b.receiver->pointId;
  });
  return receivers;
}

void ReceiverWriter::collectSamples() {
  for (const auto& cluster : receiverClusters_) {
    cluster->waitForSamples();
  }
  const auto receivers = orderedReceivers();
  const auto& grouping = table_->grouping();

  // the row of the first simulation of every receiver; those of the others follow it
  std::vector<std::size_t> firstRow(receivers.size());
  std::size_t rows = 0;
  for (std::size_t i = 0; i < receivers.size(); ++i) {
    firstRow[i] = rows;
    rows += receivers[i].cluster->simulationCount();
  }

  // How far a table grows is the same on every rank, so the sample count is agreed on rather than
  // taken from what this rank happens to hold -- a rank without receivers holds none at all.
  std::vector<std::size_t> samples(grouping.groupCount(), 0);
  for (std::size_t i = 0; i < receivers.size(); ++i) {
    const auto held = receivers[i].receiver->output.size() / receivers[i].columns;
    for (std::size_t simulation = 0; simulation < receivers[i].cluster->simulationCount();
         ++simulation) {
      const auto group = grouping.group[firstRow[i] + simulation];
      samples[group] = std::max(samples[group], held);
    }
  }
  if (!samples.empty()) {
    seissol::Mpi::mpi.allreduceContainer(samples, MPI_MAX);
  }

  std::vector<double*> storage(grouping.groupCount(), nullptr);
  for (std::size_t group = 0; group < grouping.groupCount(); ++group) {
    storage[group] = reinterpret_cast<double*>(table_->prepare(group, samples[group]));
    // A receiver with fewer samples than the longest one of its table leaves the rest of its
    // column unset, and a zero there is a value a reader cannot tell from a measurement.
    const auto values = samples[group] * table_->localPointCount(group) *
                        table_->sampleSize(group) / sizeof(double);
    std::fill_n(storage[group], values, std::numeric_limits<double>::quiet_NaN());
  }

  for (std::size_t i = 0; i < receivers.size(); ++i) {
    auto& receiver = *receivers[i].receiver;
    const auto columns = receivers[i].columns;
    const auto held = receiver.output.size() / columns;
    const auto simulations = receivers[i].cluster->simulationCount();
    // a sample holds the time, then the quantities of one simulation after the other
    const auto quantities = (columns - 1) / simulations;

    for (std::size_t simulation = 0; simulation < simulations; ++simulation) {
      const auto point = firstRow[i] + simulation;
      const auto group = grouping.group[point];
      const auto row = table_->localRow(point);
      const auto points = table_->localPointCount(group);
      for (std::size_t sample = 0; sample < std::min(held, samples[group]); ++sample) {
        const auto* source = receiver.output.data() + sample * columns;
        auto* target = storage[group] + (sample * points + row) * (1 + quantities);
        target[0] = source[0];
        std::copy_n(source + 1 + simulation * quantities, quantities, target + 1);
      }
    }
    receiver.output.clear();
  }
}

void ReceiverWriter::takeSamples() {
  // the samples move out of the receivers, which collect the next ones while the files get
  // written
  taken_.clear();
  for (const auto& cluster : receiverClusters_) {
    cluster->waitForSamples();
    for (auto& receiver : *cluster) {
      assert(receiver.output.size() % cluster->ncols() == 0);
      auto& taken = taken_.emplace_back();
      taken.pointId = receiver.pointId;
      taken.columns = cluster->ncols();
      taken.simulations = cluster->simulationCount();
      taken.samples.swap(receiver.output);
      // the receiver keeps the room it had (see its construction), instead of growing anew
      receiver.output.reserve(taken.samples.capacity());
    }
  }
}

io::writer::Writer ReceiverWriter::planText() {
  // the executor is done with the records of the last write (see WriterModule::processSyncPoint)
  records_.clear();

  for (const auto& taken : taken_) {
    const auto ncols = taken.columns;
    const auto simulations = taken.simulations;
    // a sample holds the time, then the quantities of one simulation after the other
    const auto quantities = (ncols - 1) / simulations;
    const std::size_t nSamples = taken.samples.size() / ncols;
    if (nSamples == 0) {
      continue;
    }

    std::ostringstream text;
    text << std::scientific << std::setprecision(15);
    for (std::size_t i = 0; i < nSamples; ++i) {
      const auto* sample = taken.samples.data() + i * ncols;
      // with fused simulations, a row per simulation, which the second column names
      for (std::size_t simulation = 0; simulation < simulations; ++simulation) {
        text << "  " << sample[0];
        if (simulations > 1) {
          text << "  " << simulation;
        }
        for (std::size_t q = 0; q < quantities; ++q) {
          text << "  " << sample[1 + simulation * quantities + q];
        }
        text << '\n';
      }
    }
    records_.add(fileName(taken.pointId), text.view());
  }
  taken_.clear();

  io::writer::Writer writer;
  writer.addInstruction(io::writer::instructions::FileAppendWrite::create(records_));
  return writer;
}

// --------------------------------------------------------------------------
void ReceiverWriter::simulationStart(std::optional<double> /*checkpointTime*/) {
  for (const auto& cluster : receiverClusters_) {
    cluster->allocateData();
  }
}

// --------------------------------------------------------------------------
void ReceiverWriter::shutdown() {
  for (const auto& cluster : receiverClusters_) {
    cluster->freeData();
  }
  table_.reset();
}

// --------------------------------------------------------------------------
kernels::ReceiverCluster* ReceiverWriter::receiverCluster(std::size_t id) {
  if (id < receiverClusters_.size()) {
    return receiverClusters_[id].get();
  }
  return nullptr;
}

} // namespace seissol::writer
