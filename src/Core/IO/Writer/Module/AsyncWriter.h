// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_MODULE_ASYNCWRITER_H_
#define SEISSOL_SRC_CORE_IO_WRITER_MODULE_ASYNCWRITER_H_

#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"

#include <async/ExecInfo.h>
#include <async/Module.h>
#include <cstdint>
#include <optional>
#include <string>

namespace seissol::io::writer::module {
struct AsyncWriterInit {};

/// What WriterModule passes to AsyncWriter with a call: a write, or the closing of the files.
struct AsyncWriterExec {
  //! Whether the run resumes from a checkpoint (see file::RunFiles).
  bool resumed{false};
  //! The place of this write among the writes of all outputs, or zero for none (see SharedWrites).
  std::uint64_t ticket{0};
  //! Instead of a write: closes the files the output kept open from one write to the next.
  bool close{false};
};

/// The part of an output that writes: ASYNC calls it on the thread or the rank that carries out the
/// writes. It takes the plan of a write from the first buffer, and carries it out when the turn of
/// this write among those of all outputs comes (see SharedWrites).
class AsyncWriter {
  public:
  //! With what it shares with the writers of the other outputs of the run, which has to outlive it.
  explicit AsyncWriter(SharedWrites& shared);
  ~AsyncWriter();

  AsyncWriter(const AsyncWriter&) = delete;
  AsyncWriter(AsyncWriter&&) = delete;
  auto operator=(const AsyncWriter&) = delete;
  auto operator=(AsyncWriter&&) = delete;

  //! The name of the output, for the log.
  void setName(const std::string& name);
  void execInit(const async::ExecInfo& info, const AsyncWriterInit& params);
  void exec(const async::ExecInfo& info, const AsyncWriterExec& params);
  void execWait(const async::ExecInfo& info);
  /**
   * @brief Closes the files the writes kept open, if any are.
   *
   * For an output whose last write did not close them; called on the main thread, while no write
   * runs.
   */
  void closeFiles();

  private:
  //! Carries out the plan in the first buffer; `files` are those the run has written.
  void write(const async::ExecInfo& info, file::RunFiles& files);
  //! Closes the files the writes kept open.
  void close();

  static constexpr int PlanId = 0;
  bool printPlan_{false};
  std::string name_;
  seissol::io::writer::Writer writer_;
  std::optional<seissol::io::writer::WriteInstance> instance_;
  SharedWrites& shared_;
};

using AsyncWriterModule = async::Module<AsyncWriter, AsyncWriterInit, AsyncWriterExec>;
} // namespace seissol::io::writer::module

#endif // SEISSOL_SRC_CORE_IO_WRITER_MODULE_ASYNCWRITER_H_
