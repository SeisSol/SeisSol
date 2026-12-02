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
#include "Instructions/Instruction.h"

#include <memory>
#include <mpi.h>
#include <yaml-cpp/yaml.h>

namespace async {
class ExecInfo;
} // namespace async

namespace seissol::io::writer {

class WriteInstance {
  public:
  explicit WriteInstance(MPI_Comm comm, file::RunFiles* runFiles = nullptr);

  void write(const async::ExecInfo& info,
             const std::shared_ptr<instructions::WriteInstruction>& instruction);

  void close();

  private:
  file::Hdf5Writer hdf5_;
  file::BinaryWriter binary_;
};

class Writer {
  public:
  Writer();

  explicit Writer(const std::string& data);

  void addInstruction(const std::shared_ptr<instructions::WriteInstruction>& instruction);
  void addInstructions(
      const std::vector<std::shared_ptr<instructions::WriteInstruction>>& instructions) {
    for (const auto& instruction : instructions) {
      addInstruction(instruction);
    }
  }

  std::string serialize();

  /**
   * @brief Carries out the plan.
   *
   * @p runFiles is what the run has written so far (see file::RunFiles); without it, existing files
   * are opened and appended to.
   */
  WriteInstance
      beginWrite(const async::ExecInfo& info, MPI_Comm comm, file::RunFiles* runFiles = nullptr);

  void endWrite();

  [[nodiscard]] const std::vector<std::shared_ptr<instructions::WriteInstruction>>&
      getInstructions() const;

  private:
  std::vector<std::shared_ptr<instructions::WriteInstruction>> instructions_;
};

struct ScheduledWriter {
  std::string name;
  double interval{};
  std::function<Writer(const std::string&, std::size_t, double)> planWrite;
};

} // namespace seissol::io::writer

#endif // SEISSOL_SRC_CORE_IO_WRITER_WRITER_H_
