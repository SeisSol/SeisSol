// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "IO/Writer/File/BinaryWriter.h"
#include "IO/Writer/Instructions/Binary.h"
#include "IO/Writer/Instructions/Data.h"
#include "IO/Writer/Writer.h"
#include "IO/WriterHarness.t.h"
#include "Parallel/MPI.h"
#include "TestHelper.h"

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <system_error>
#include <vector>

namespace seissol::unit_test {

namespace binaryfileparalleltest {

//! What rank @p rank writes: a size of its own, so that the ranks need different numbers of pieces.
inline std::vector<char> dataOf(int rank, int step = 0) {
  std::vector<char> bytes(static_cast<std::size_t>(11 * (rank + 1)));
  for (std::size_t i = 0; i < bytes.size(); ++i) {
    bytes[i] = static_cast<char>('A' + rank + step + static_cast<int>(i % 7));
  }
  return bytes;
}

//! A directory for the files of a test, the same on all ranks.
inline std::string sharedDirectory() {
  std::string dir;
  if (Mpi::mpi.rank() == 0) {
    dir = createTemporaryDirectory("seissolbinary");
  }
  Mpi::mpi.broadcastContainer(dir, 0);
  return dir;
}

//! Checks on rank 0 that @p file holds @p expected , and removes @p dir then.
inline void checkAndRemove(const std::string& dir,
                           const std::string& file,
                           const std::vector<char>& expected) {
  Mpi::mpi.barrier();
  if (Mpi::mpi.rank() == 0) {
    std::ifstream stream(file, std::ios::binary);
    const std::vector<char> written{std::istreambuf_iterator<char>(stream),
                                    std::istreambuf_iterator<char>()};
    CHECK(written == expected);
    std::error_code error;
    std::filesystem::remove_all(dir, error);
  }
  Mpi::mpi.barrier();
}

} // namespace binaryfileparalleltest

/**
 * In a collective write, a rank whose data takes fewer pieces than another's still has to take
 * part in every round; in an independent one, it writes its own. Either way, the file has to hold
 * the data of all ranks, in rank order.
 */
TEST_CASE("IO/BinaryFile: ranks with different numbers of pieces write in rounds" *
          doctest::test_suite("io")) {
  using namespace binaryfileparalleltest;

  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const auto dir = sharedDirectory();
    const auto file = dir + "/rounds.bin";

    {
      const auto data = dataOf(Mpi::mpi.rank());
      seissol::io::writer::file::BinaryFile binary(Mpi::mpi.comm(), false, 5, collective);
      binary.openFile(file, false);
      binary.writeDistributed(data.data(), data.size());
      binary.closeFile();
    }

    std::vector<char> expected;
    for (int rank = 0; rank < Mpi::mpi.size(); ++rank) {
      const auto data = dataOf(rank);
      expected.insert(expected.end(), data.begin(), data.end());
    }
    checkAndRemove(dir, file, expected);
  }
}

/**
 * Where the data of a fixed layout goes is laid out by the first step alone; after it, every rank
 * places the data of a step behind the earlier ones by itself, which has to come out in step and
 * rank order on all ranks.
 */
TEST_CASE("IO/BinaryWriter: ranks keep to the layout of the first step" *
          doctest::test_suite("io")) {
  using namespace binaryfileparalleltest;
  using namespace seissol::io::writer;

  constexpr int Steps = 3;
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const auto dir = sharedDirectory();
    const auto file = dir + "/fixed.bin";

    {
      file::BinaryWriter binary(Mpi::mpi.comm(), nullptr, collective);
      for (int step = 0; step < Steps; ++step) {
        const auto data = dataOf(Mpi::mpi.rank(), step);
        Writer plan;
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            file, WriteBuffer::create(data.data(), data.size()), 0, step > 0, std::nullopt, true));
        unit_test::io::writeBinaryPlan(binary, plan, Mpi::mpi.comm());
      }
      binary.finalize();
    }

    std::vector<char> expected;
    for (int step = 0; step < Steps; ++step) {
      for (int rank = 0; rank < Mpi::mpi.size(); ++rank) {
        const auto data = dataOf(rank, step);
        expected.insert(expected.end(), data.begin(), data.end());
      }
    }
    checkAndRemove(dir, file, expected);
  }
}

} // namespace seissol::unit_test
