// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Writer/File/AppendWriter.h"
#include "Core/IO/Writer/Instructions/FileAppend.h"
#include "Core/IO/Writer/Module/AsyncWriter.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <mpi.h>
#include <string>
#include <string_view>
#include <utility>
#include <utils/logger.h>
#include <vector>

// an error ends the process, so that its check runs in a child; Windows has no fork()
#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace seissol::unit_test {

namespace fileappendtest {
using namespace seissol::io::writer;

// in text mode, as the files are written, so that the line ends are "\n" on every system
inline std::string fileContent(const std::string& path) {
  std::ifstream stream(path);
  return {std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
}

inline std::vector<std::pair<std::string, std::string>> decodeRecords(const FileRecords& records) {
  std::vector<std::pair<std::string, std::string>> decoded;
  FileRecords::forEach(
      records.data(), records.size(), [&decoded](std::string_view file, std::string_view data) {
        decoded.emplace_back(file, data);
      });
  return decoded;
}

} // namespace fileappendtest

TEST_CASE("IO/FileAppend: the records come back in the order they were added" *
          doctest::test_suite("io")) {
  using namespace fileappendtest;
  FileRecords records;
  // ASYNC takes the memory of a buffer by its address, also of an empty one
  CHECK(records.data() != nullptr);
  CHECK(records.size() == 0);
  CHECK(decodeRecords(records).empty());

  const std::string binary("with\0a zero\nand a newline", 25);
  records.add("a.dat", "  1.0  2.0\n");
  records.add("b.dat", binary);
  records.add("a.dat", "");
  const auto decoded = decodeRecords(records);
  REQUIRE(decoded.size() == 3);
  CHECK(decoded[0] == std::pair<std::string, std::string>("a.dat", "  1.0  2.0\n"));
  CHECK(decoded[1] == std::pair<std::string, std::string>("b.dat", binary));
  CHECK(decoded[2] == std::pair<std::string, std::string>("a.dat", ""));

  const auto* memory = records.data();
  records.clear();
  CHECK(records.size() == 0);
  CHECK(decodeRecords(records).empty());
  // the memory stays, so that a buffer keeps its address from one write to the next
  CHECK(records.data() == memory);
}

TEST_CASE("IO/FileAppend: a write appends the records to their files" * doctest::test_suite("io")) {
  using namespace seissol::unit_test::io;
  using namespace fileappendtest;
  const TempDir dir;
  const auto first = dir.path + "/first.dat";
  const auto second = dir.path + "/second.dat";
  // what a file holds before, such as the header of a receiver, stays in front
  std::ofstream(first) << "header\n";

  FileRecords records;
  records.add(first, "1\n");
  records.add(second, "2\n");
  Writer writer;
  writer.addInstruction(instructions::FileAppendWrite::create(records));
  runPlan(writer, MPI_COMM_SELF);

  // the next write goes behind the last one
  records.clear();
  records.add(first, "3\n");
  Writer next;
  next.addInstruction(instructions::FileAppendWrite::create(records));
  runPlan(next, MPI_COMM_SELF);

  CHECK(fileContent(first) == "header\n1\n3\n");
  CHECK(fileContent(second) == "2\n");

  // a rank without records takes part in a write all the same
  records.clear();
  Writer empty;
  empty.addInstruction(instructions::FileAppendWrite::create(records));
  runPlan(empty, MPI_COMM_SELF);
  CHECK(fileContent(first) == "header\n1\n3\n");
}

TEST_CASE("IO/FileAppend: the executor of a node appends the records of all of its ranks" *
          doctest::test_suite("io")) {
  using namespace seissol::unit_test::io;
  using namespace fileappendtest;
  const TempDir dir;
  const auto a = dir.path + "/a.dat";
  const auto b = dir.path + "/b.dat";
  const auto c = dir.path + "/c.dat";

  // the records of three ranks, one of which has none
  FileRecords rank0;
  rank0.add(a, "from rank 0\n");
  const FileRecords rank1;
  FileRecords rank2;
  rank2.add(b, "from rank 2\n");
  rank2.add(c, "also from rank 2\n");

  // in ASYNC mode NODE, the executor holds them one after another in one buffer
  LocalExecInfo info;
  const auto planId = info.addBuffer(0);
  std::vector<char> joined;
  for (const auto* records : std::array<const FileRecords*, 3>{&rank0, &rank1, &rank2}) {
    joined.insert(joined.end(), records->data(), records->data() + records->size());
  }
  const auto id = info.addBuffer(joined.size());
  std::ranges::copy(joined, info.bufferData(id).begin());
  info.setParts(id, {rank0.size(), rank1.size(), rank2.size()});

  // the plan is the same on all ranks; it travels as text, as it does to the executor
  const auto instruction = instructions::FileAppendWrite::create(rank0);
  instruction->dataSource->assignId(id);
  Writer writer;
  writer.addInstruction(instruction);
  const auto plan = writer.serialize();
  info.resizeBuffer(planId, plan.size());
  std::ranges::copy(plan, info.bufferData(planId).begin());

  module::SharedWrites run;
  module::AsyncWriter executor(run);
  executor.execInit(info, module::AsyncWriterInit{});
  executor.exec(info, module::AsyncWriterExec{});
  executor.execWait(info);
  executor.closeFiles();

  CHECK(fileContent(a) == "from rank 0\n");
  CHECK(fileContent(b) == "from rank 2\n");
  CHECK(fileContent(c) == "also from rank 2\n");
}

#ifndef _WIN32
TEST_CASE("IO/FileAppend: a file that cannot be appended to ends the program" *
          doctest::test_suite("io")) {
  using namespace seissol::unit_test::io;
  using namespace fileappendtest;
  const TempDir dir;
  // a directory that does not exist holds no file to append to
  const auto missing = dir.path + "/no-such-directory/data.dat";
  const auto log = dir.path + "/error.txt";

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
    file::appendToFile(missing, "data");
    std::_Exit(0);
  }
  int status = 0;
  REQUIRE(waitpid(child, &status, 0) == child);
  CHECK(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 3);
  const auto message = fileContent(log);
  CHECK(message.find("Could not open the file") != std::string::npos);
  CHECK(message.find(missing) != std::string::npos);
}
#endif

} // namespace seissol::unit_test
