// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AsyncWriter.h"

#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Writer.h"

#include <async/ExecInfo.h>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <mutex>
#include <string>
#include <utils/logger.h>

namespace seissol::io::writer::module {
std::mutex AsyncWriter::globalLock = std::mutex();
std::condition_variable AsyncWriter::turn = std::condition_variable();
std::uint64_t AsyncWriter::nextTicket = 1;
file::RunFiles AsyncWriter::runFiles = file::RunFiles();

AsyncWriter::AsyncWriter() = default;

AsyncWriter::~AsyncWriter() = default;

void AsyncWriter::setComm(MPI_Comm comm) {
  // TODO: currently non-functional for ASYNC_MODE=mpi
  MPI_Comm_dup(comm, &this->comm_);
}

void AsyncWriter::execInit(const async::ExecInfo& info, const AsyncWriterInit& params) {
  // (do nothing here)
}
void AsyncWriter::exec(const async::ExecInfo& info, const AsyncWriterExec& params) {
  const void* data = info.buffer(PlanId);
  const size_t size = info.bufferSize(PlanId);
  const char* strData = reinterpret_cast<const char*>(data);

  int rank = 0;
  MPI_Comm_rank(comm_, &rank);
  if (printPlan_ && rank == 0) {
    logInfo() << "Printing current plan:" << std::string(strData, strData + size);
  }

  {
    // for the Hdf5 implementations, we'll need to serialize writes
    // (TODO: make one AsyncWriter only in total)
    std::unique_lock lock(globalLock);
    if (params.ticket != 0) {
      turn.wait(lock, [&]() { return nextTicket == params.ticket; });
    }
    writer_ = Writer(std::string(strData, strData + size));
    runFiles.resumed = params.resumed;
    instance_ = std::optional(writer_.beginWrite(info, comm_, &runFiles));
    // for now write synchronously
    instance_.value().close();
    instance_.reset();
    if (params.ticket != 0) {
      ++nextTicket;
    }
  }
  turn.notify_all();
}
void AsyncWriter::execWait(const async::ExecInfo& info) {
  // TODO: async finalize
}
void AsyncWriter::finalize() {
  if (comm_ != MPI_COMM_WORLD) {
    // comm has been duplicated
    MPI_Comm_free(&comm_);
    comm_ = MPI_COMM_WORLD;
  }
}
} // namespace seissol::io::writer::module
