// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Writer/File/BinaryWriter.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/IO/WriterHarness.t.h"
#include "Core/Parallel/MPI.h"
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
#include <utility>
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

//! Checks on rank 0 that each file holds what @p expected has for it, and removes @p dir then.
inline void checkAndRemove(const std::string& dir,
                           const std::vector<std::pair<std::string, std::vector<char>>>& expected) {
  Mpi::mpi.barrier();
  if (Mpi::mpi.rank() == 0) {
    // (no structured binding: CAPTURE takes the name into a lambda, which Clang 18 does not allow
    // for one in a build with OpenMP)
    for (const auto& entry : expected) {
      const auto& file = entry.first;
      CAPTURE(file);
      std::ifstream stream(file, std::ios::binary);
      const std::vector<char> written{std::istreambuf_iterator<char>(stream),
                                      std::istreambuf_iterator<char>()};
      CHECK(written == entry.second);
    }
    std::error_code error;
    std::filesystem::remove_all(dir, error);
  }
  Mpi::mpi.barrier();
}

//! Checks on rank 0 that @p file holds @p expected , and removes @p dir then.
inline void checkAndRemove(const std::string& dir,
                           const std::string& file,
                           const std::vector<char>& expected) {
  checkAndRemove(dir, {{file, expected}});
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

/**
 * A plan lays out the data of all its files of a fixed layout at once, before it writes any. Each
 * file has to keep a layout of its own: one in which the ranks write other amounts than in
 * another, and one that only the first step writes (as the geometry of a mesh output).
 */
TEST_CASE("IO/BinaryWriter: a plan lays out all of its files at once" * doctest::test_suite("io")) {
  using namespace binaryfileparalleltest;
  using namespace seissol::io::writer;

  constexpr int Steps = 3;
  const auto rank = Mpi::mpi.rank();
  const auto ranks = Mpi::mpi.size();
  // what a rank writes to the second file: the more, the lower its rank
  const auto secondOf = [ranks](int writer, int step) {
    return std::vector<char>(static_cast<std::size_t>(3 * (ranks - writer)),
                             static_cast<char>('a' + writer + step));
  };
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const auto dir = sharedDirectory();
    const auto first = dir + "/first.bin";
    const auto second = dir + "/second.bin";
    const auto once = dir + "/once.bin";

    {
      file::BinaryWriter binary(Mpi::mpi.comm(), nullptr, collective);
      const auto onceData = dataOf(rank, 7);
      for (int step = 0; step < Steps; ++step) {
        const auto firstData = dataOf(rank, step);
        const auto secondData = secondOf(rank, step);
        Writer plan;
        if (step == 0) {
          plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
              once,
              WriteBuffer::create(onceData.data(), onceData.size()),
              0,
              false,
              std::nullopt,
              true));
        }
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            first,
            WriteBuffer::create(firstData.data(), firstData.size()),
            0,
            step > 0,
            std::nullopt,
            true));
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            second,
            WriteBuffer::create(secondData.data(), secondData.size()),
            0,
            step > 0,
            std::nullopt,
            true));
        unit_test::io::writeBinaryPlan(binary, plan, Mpi::mpi.comm());
      }
      binary.finalize();
    }

    std::vector<char> expectedFirst;
    std::vector<char> expectedSecond;
    std::vector<char> expectedOnce;
    for (int step = 0; step < Steps; ++step) {
      for (int writer = 0; writer < ranks; ++writer) {
        const auto firstData = dataOf(writer, step);
        expectedFirst.insert(expectedFirst.end(), firstData.begin(), firstData.end());
        const auto secondData = secondOf(writer, step);
        expectedSecond.insert(expectedSecond.end(), secondData.begin(), secondData.end());
      }
    }
    for (int writer = 0; writer < ranks; ++writer) {
      const auto onceData = dataOf(writer, 7);
      expectedOnce.insert(expectedOnce.end(), onceData.begin(), onceData.end());
    }
    checkAndRemove(dir, {{first, expectedFirst}, {second, expectedSecond}, {once, expectedOnce}});
  }
}

/**
 * Distributed data without a fixed layout, as the rows of a CSV table, is laid out anew at every
 * write, behind what the file holds then: behind the header that rank 0 writes alone in the first
 * step, and behind the rows of the steps before, of which every rank wrote another amount in every
 * step. All ranks have to place their rows behind the same end, also when each writes its own.
 */
TEST_CASE("IO/BinaryWriter: rows go behind the header and the rows of the steps before" *
          doctest::test_suite("io")) {
  using namespace binaryfileparalleltest;
  using namespace seissol::io::writer;

  constexpr int Steps = 3;
  const std::string header = "header\n";
  const auto rowsOf = [](int writer, int step) {
    return std::vector<char>(static_cast<std::size_t>((4 * (writer + 1)) + (3 * step)),
                             static_cast<char>('a' + writer + step));
  };
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const auto dir = sharedDirectory();
    const auto file = dir + "/table.csv";

    {
      file::BinaryWriter binary(Mpi::mpi.comm(), nullptr, collective);
      for (int step = 0; step < Steps; ++step) {
        const auto rows = rowsOf(Mpi::mpi.rank(), step);
        Writer plan;
        if (step == 0) {
          plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
              file, WriteInline::createString(header), 0, false));
        }
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            file, WriteBuffer::create(rows.data(), rows.size()), 0, true));
        unit_test::io::writeBinaryPlan(binary, plan, Mpi::mpi.comm());
      }
      binary.finalize();
    }

    std::vector<char> expected(header.begin(), header.end());
    for (int step = 0; step < Steps; ++step) {
      for (int writer = 0; writer < Mpi::mpi.size(); ++writer) {
        const auto rows = rowsOf(writer, step);
        expected.insert(expected.end(), rows.begin(), rows.end());
      }
    }
    checkAndRemove(dir, file, expected);
  }
}

} // namespace seissol::unit_test
