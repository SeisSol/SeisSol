// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_WRITER_H_
#define SEISSOL_SRC_CORE_IO_WRITER_WRITER_H_

#include "Core/IO/Writer/File/BinaryWriter.h"
#include "Core/IO/Writer/File/Hdf5Writer.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/Memory/HostData.h"
#include "Instructions/Instruction.h"

#include <functional>
#include <memory>
#include <mpi.h>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace async {
class ExecInfo;
} // namespace async

namespace seissol::io::writer {

/**
 * @brief Carries out the write plans of one output, one after the other.
 *
 * The files every plan writes stay open from one plan to the next (see file::Hdf5Writer::endWrite);
 * close() closes them.
 */
class WriteInstance {
  public:
  explicit WriteInstance(MPI_Comm comm, file::RunFiles* runFiles = nullptr);

  void write(const async::ExecInfo& info,
             const std::vector<std::shared_ptr<instructions::WriteInstruction>>& plan);

  void close();

  private:
  void write(const async::ExecInfo& info,
             const std::shared_ptr<instructions::WriteInstruction>& instruction);

  file::Hdf5Writer hdf5_;
  file::BinaryWriter binary_;
};

//! @brief A file that a write plan writes to.
struct PlannedFile {
  std::string name;
  //! What a raw binary file holds, which does not tell by itself (see BinaryWrite::dataset).
  std::vector<std::string> datasets;
};

/// A write plan: the instructions of one write, in the order they are carried out in. All ranks
/// make the same one; what each rank holds of its own is in the buffers it refers to. It reaches
/// the executor as YAML.
class Writer {
  public:
  Writer();

  /// The plan that serialize() turned into `data`.
  explicit Writer(const std::string& data);

  void addInstruction(const std::shared_ptr<instructions::WriteInstruction>& instruction);
  void addInstructions(
      const std::vector<std::shared_ptr<instructions::WriteInstruction>>& instructions) {
    for (const auto& instruction : instructions) {
      addInstruction(instruction);
    }
  }

  std::string serialize();

  //! Carries out the plan with @p instance , which carried out the plans before it.
  void write(const async::ExecInfo& info, WriteInstance& instance) const;

  [[nodiscard]] const std::vector<std::shared_ptr<instructions::WriteInstruction>>&
      getInstructions() const;

  //! @brief The HDF5 files the plan writes to, each once, in the order they first appear in.
  [[nodiscard]] std::vector<std::string> hdf5Files() const;

  /**
   * @brief The files the plan writes to, HDF5 and others, each once, in the order they first appear
   * in. Those that the ranks append to by themselves (see FileAppendWrite) are not in the plan.
   */
  [[nodiscard]] std::vector<PlannedFile> files() const;

  private:
  std::vector<std::shared_ptr<instructions::WriteInstruction>> instructions_;
};

/// An output as OutputManager::addOutput() takes it: its name, when it writes, and how it makes the
/// plan of a write.
struct ScheduledWriter {
  std::string name;
  /// In s of simulated time.
  double interval{};
  /// Times to write at besides the multiples of the interval.
  std::vector<double> extraTimes;
  /// Makes the plan of a write, given the prefix of the files of the run, the number of the write
  /// (from zero) and its time.
  std::function<Writer(const std::string&, std::size_t, double)> planWrite;
  /// The variables of the storages the output reads on the host; all of them unless set.
  initializer::HostData hostData{initializer::HostData::everything()};
  /// What the output takes at the synchronization point itself, on the main thread, before
  /// planWrite may run on the thread of the outputs (such as samples the next epoch would add to).
  std::function<void(double)> capture;
};

} // namespace seissol::io::writer

#endif // SEISSOL_SRC_CORE_IO_WRITER_WRITER_H_
