// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#include "MPI.h"

#include <array>
#include <cstddef>
#include <mpi.h>
#include <string>
#include <string_view>
#include <utility>
#include <utils/logger.h>

void seissol::Mpi::init(int& argc, char**& argv) {
  // Note: Strictly speaking, we only require MPI_THREAD_MULTIPLE if using
  // a communication thread and/or async I/O.
  // The safer (and more sane) option is to enable it by default.
  const int required = MPI_THREAD_MULTIPLE;
  int provided = 0;
  MPI_Init_thread(&argc, &argv, required, &provided);

  setComm(MPI_COMM_WORLD);

  // Test this after setComm() to get the correct rank_
  if (provided < required) {
    logError() << utils::nospace << "Provided MPI thread support (" << provided
               << ") is less than required thread support (" << required << ").";
  }
}

// (the class wraps the calls that clang-tidy points to it elsewhere)
// NOLINTBEGIN(bugprone-unsafe-functions)
void seissol::Mpi::setComm(MPI_Comm comm) {
  comm_ = comm;
  if (outputComm_ != MPI_COMM_NULL) {
    MPI_Comm_free(&outputComm_);
  }
  MPI_Comm_dup(comm, &outputComm_);

  MPI_Comm_rank(comm, &rank_);
  MPI_Comm_size(comm, &size_);

  if (sharedMemComm_ != MPI_COMM_NULL) {
    MPI_Comm_free(&sharedMemComm_);
  }
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &sharedMemComm_);
  MPI_Comm_rank(sharedMemComm_, &sharedMemMpiRank_);
  MPI_Comm_size(sharedMemComm_, &sharedMemMpiSize_);
}
// NOLINTEND(bugprone-unsafe-functions)

std::string
    seissol::Mpi::fileErrorMessage(int code, std::string_view operation, std::string_view path) {
  if (code == MPI_SUCCESS) {
    return {};
  }
  std::array<char, MPI_MAX_ERROR_STRING> reason{};
  int length = 0;
  if (MPI_Error_string(code, reason.data(), &length) != MPI_SUCCESS || length <= 0) {
    length = 0;
  }
  std::string message = "Could not ";
  message += operation;
  message += " the file ";
  message += path;
  message += ": ";
  message += length > 0 ? std::string(reason.data(), static_cast<std::size_t>(length))
                        : "MPI error " + std::to_string(code);
  return message;
}

void seissol::Mpi::checkFile(int code, std::string_view operation, std::string_view path) {
  if (code != MPI_SUCCESS) {
    logError() << fileErrorMessage(code, operation, path).c_str();
  }
}

void seissol::Mpi::checkFileWrite(int code,
                                  const MPI_Status& status,
                                  std::size_t bytes,
                                  std::string_view path) {
  checkFile(code, "write to", path);
  int count = 0;
  MPI_Get_count(&status, MPI_BYTE, &count);
  if (count == MPI_UNDEFINED || std::cmp_not_equal(count, bytes)) {
    std::string message = "Could not write to the file ";
    message += path;
    message += ": it took " + std::to_string(count) + " of " + std::to_string(bytes) + " bytes.";
    logError() << message.c_str();
  }
}

void seissol::Mpi::finalize() {
  if (sharedMemComm_ != MPI_COMM_NULL) {
    MPI_Comm_free(&sharedMemComm_);
  }
  if (outputComm_ != MPI_COMM_NULL) {
    MPI_Comm_free(&outputComm_);
  }
  MPI_Finalize();
}

seissol::Mpi seissol::Mpi::mpi;
