// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: John Rekoske

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVERWRITER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVERWRITER_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Point/Hdf5Table.h"
#include "Core/IO/Writer/Instructions/FileAppend.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Modules/Module.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Run/Context.h"
#include "WavePropagation/Output/Receiver.h"
#include "WavePropagation/Output/ReceiverParameters.h"

#include <Eigen/Dense>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace seissol::writer {

/// The point that a line gives by its three coordinates; throws for any other line.
Eigen::Vector3d parseReceiverLine(const std::string& line);
/// The points of a file with a receiver per line, blank lines aside; none if the file cannot be
/// opened.
std::vector<Eigen::Vector3d> parseReceiverFile(const std::string& receiverFileName);

/**
 * \brief Writes out receiver data, either as one text file per receiver or as a single HDF5 table.
 *
 * Both go through the IO module (see io::OutputManager), so the executors of the asynchronous
 * output write the files; the ranks that compute only take the samples, and hand them over.
 */
class ReceiverWriter : public seissol::Module {
  private:
  RunContext& run_;

  public:
  explicit ReceiverWriter(RunContext& run);
  ~ReceiverWriter() override;

  /**
   * \brief Initializes receiver output state and registers hooks required for recording.
   *
   * @param fileNamePrefix Prefix for the output file name including the folder it's stored in.
   * @param name           The name of the output, which its files carry.
   * @param endTime        Final simulation time, which bounds the interval of the writes.
   * @param parameters     Receiver output parameters (e.g., sampling interval).
   */
  void init(const std::string& fileNamePrefix,
            const std::string& name,
            double endTime,
            const seissol::initializer::parameters::ReceiverOutputParameters& parameters);

  /**
   * \brief Reads the positions of the receivers, maps them to the cells, and sets up the output of
   *        their samples; without it, nothing is recorded.
   *
   *        Collective, and to be called after init(). Ends the run if a receiver lies in no cell.
   */
  void addPoints(const seissol::geometry::MeshReader& mesh,
                 const LTS::Backmap& backmap,
                 const kernels::ReceiverCells& cells);

  /**
   * \brief The receivers in the cells of the layer `id`; null if neither this layer nor one after
   *        it has any on this rank.
   */
  kernels::ReceiverCluster* receiverCluster(std::size_t id);

  //
  // Hooks
  //
  /// Called at simulation start.
  void simulationStart(std::optional<double> checkpointTime) override;

  /// Called at shutdown.
  void shutdown() override;

  private:
  [[nodiscard]] std::string fileName(std::size_t pointId) const;
  void writeHeader(std::size_t pointId,
                   const Eigen::Vector3d& point,
                   std::size_t globalId,
                   const std::vector<std::string>& names);

  //! @brief A receiver together with its cluster and the number of columns one of its samples
  //! takes.
  struct OrderedReceiver {
    kernels::Receiver* receiver{nullptr};
    kernels::ReceiverCluster* cluster{nullptr};
    std::size_t columns{0};
  };

  //! @brief The receivers this rank holds, ordered the way their rows are written.
  [[nodiscard]] std::vector<OrderedReceiver> orderedReceivers();

  //! @brief Moves the samples collected since the last write into the table.
  void collectSamples();

  //! @brief Takes the samples collected since the last write, for the text files.
  void takeSamples();

  //! @brief The write of the samples taken to the text files, which the executor carries out.
  [[nodiscard]] io::writer::Writer planText();

  // -- Members --
  seissol::initializer::parameters::ReceiverOutputFormat format_{
      seissol::initializer::parameters::ReceiverOutputFormat::Hdf5};
  std::string receiverFileName_;
  std::string fileNamePrefix_;
  //! the name of the output, which its files carry
  std::string name_;
  double samplingInterval_{0.0};
  double endTime_{0.0};

  /// Additional derived quantities (e.g., rotation, strain)
  std::vector<std::shared_ptr<kernels::DerivedReceiverQuantity>> derivedQuantities_;

  std::vector<std::shared_ptr<kernels::ReceiverCluster>> receiverClusters_;

  /// One HDF5 table per quantity set, with a row per receiver this rank holds and simulation
  std::unique_ptr<io::instance::point::Hdf5Table> table_;

  /// How far a storage chunk of the table reaches along the sample axis
  std::size_t sampleChunk_{0};

  /// Stopwatch for timing receiver I/O only
  Stopwatch stopwatch_;

  //! @brief The samples of a receiver taken at a synchronization point, for its text file.
  struct TakenSamples {
    std::size_t pointId{0};
    std::size_t columns{0};
    std::size_t simulations{1};
    std::vector<double> samples;
  };

  /// The samples taken at the last synchronization point (text output)
  std::vector<TakenSamples> taken_;

  /// What the last write appends to the text files, until the executor is done with it
  io::writer::FileRecords records_;
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVERWRITER_H_
