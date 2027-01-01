// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Parallel/MPI.h"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <mpi.h>
#include <string>
#include <utils/logger.h>

// an error ends the process, so that its check runs in a child; Windows has no fork()
#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace seissol::unit_test {

namespace mpifiletest {

// a directory that does not exist holds no file to open
inline const std::string MissingFile = "no-such-directory-of-the-mpi-file-test/data.bin";

inline int openMissingFile() {
  MPI_File file = MPI_FILE_NULL;
  return MPI_File_open(
      MPI_COMM_SELF, MissingFile.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &file);
}

} // namespace mpifiletest

TEST_CASE("An MPI-IO error names the operation, the file and the reason" *
          doctest::test_suite("parallel")) {
  using namespace mpifiletest;
  const int code = openMissingFile();
  REQUIRE(code != MPI_SUCCESS);

  const auto message = Mpi::fileErrorMessage(code, "open", MissingFile);
  const std::string start = "Could not open the file " + MissingFile + ": ";
  CHECK(message.starts_with(start));
  // MPI's reason comes after it
  CHECK(message.size() > start.size());

  CHECK(Mpi::fileErrorMessage(MPI_SUCCESS, "open", MissingFile).empty());
  // a call that succeeded passes the check
  Mpi::checkFile(MPI_SUCCESS, "open", MissingFile);
}

#ifndef _WIN32
TEST_CASE("An MPI-IO error ends the program" * doctest::test_suite("parallel")) {
  using namespace mpifiletest;
  const int code = openMissingFile();
  REQUIRE(code != MPI_SUCCESS);

  const std::string log = "mpi-file-test-error.txt";
  std::filesystem::remove(log);
  // what is still buffered would be written by both processes
  static_cast<void>(std::fflush(nullptr));
  const pid_t child = fork();
  if (child == 0) {
    // the error reaches the parent through a file, and not the console as well (a cast to void
    // does not keep GCC from warning about the unused result)
    [[maybe_unused]] const auto* const quiet = std::freopen("/dev/null", "w", stderr);
    utils::Logger::setAbortHandler([&log](const utils::LogRecord& record) {
      std::ofstream(log) << record.message();
      std::_Exit(3);
    });
    Mpi::checkFile(code, "open", MissingFile);
    std::_Exit(0);
  }
  int status = 0;
  REQUIRE(waitpid(child, &status, 0) == child);
  CHECK(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 3);

  std::ifstream stream(log);
  const std::string message{std::istreambuf_iterator<char>(stream),
                            std::istreambuf_iterator<char>()};
  CHECK(message.find("Could not open the file " + MissingFile + ": ") != std::string::npos);
  std::filesystem::remove(log);
}
#endif

} // namespace seissol::unit_test
