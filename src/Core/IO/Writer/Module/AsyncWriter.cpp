// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AsyncWriter.h"

#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Parallel/MPI.h"

#include <async/ExecInfo.h>
#include <chrono>
#include <cstddef>
#include <mpi.h>
#include <string>
#include <utils/logger.h>

namespace seissol::io::writer::module {

AsyncWriter::AsyncWriter(SharedWrites& shared) : shared_(shared) {}

AsyncWriter::~AsyncWriter() = default;

void AsyncWriter::setName(const std::string& name) { name_ = name; }

void AsyncWriter::execInit(const async::ExecInfo& info, const AsyncWriterInit& params) {
  // (do nothing here)
}
void AsyncWriter::exec(const async::ExecInfo& info, const AsyncWriterExec& params) {
  // for the Hdf5 implementations, we'll need to serialize writes
  // (TODO: make one AsyncWriter only in total)
  shared_.run(params.ticket, [&](file::RunFiles& files) {
    if (params.close) {
      close();
    } else {
      files.resumed = params.resumed;
      write(info, files);
    }
  });
}
void AsyncWriter::write(const async::ExecInfo& info, file::RunFiles& files) {
  const auto start = std::chrono::steady_clock::now();
  const void* data = info.buffer(PlanId);
  const size_t size = info.bufferSize(PlanId);
  const char* strData = reinterpret_cast<const char*>(data);

  // the ranks that write: all of them, or the executors of the nodes
  MPI_Comm comm = info.comm();

  if (printPlan_ && seissol::Mpi::rankOf(comm) == 0) {
    logInfo() << "Printing current plan:" << std::string(strData, strData + size);
  }

  writer_ = Writer(std::string(strData, strData + size));
  // one instance for all writes of the output, which keeps the files open that every write goes to
  if (!instance_.has_value()) {
    instance_.emplace(comm, &files);
  }
  writer_.write(info, instance_.value());
  // what the write itself took, on the thread or process that carries it out
  logInfo() << "Output Writer" << name_ << ": write done in"
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
            << "s";
}
void AsyncWriter::close() {
  if (instance_.has_value()) {
    instance_.value().close();
    instance_.reset();
  }
}
void AsyncWriter::execWait(const async::ExecInfo& info) {
  // TODO: async finalize
}
void AsyncWriter::closeFiles() {
  shared_.run(0, [&](file::RunFiles& /*files*/) { close(); });
}
} // namespace seissol::io::writer::module
