// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Writer/File/BinaryWriter.h"
#include "Core/IO/Writer/File/FileProperties.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Writer.h"
#include "TestHelper.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace binaryfiletest {

inline std::vector<char> pattern(std::size_t size, char first) {
  std::vector<char> bytes(size);
  for (std::size_t i = 0; i < size; ++i) {
    bytes[i] = static_cast<char>(first + static_cast<char>(i % 23));
  }
  return bytes;
}

inline std::vector<char> contents(const std::string& file) {
  std::ifstream stream(file, std::ios::binary);
  return {std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
}

} // namespace binaryfiletest

/**
 * MPI counts bytes in an int, so a write of more than 2 GiB has to go in pieces. With pieces of a
 * few bytes, the same logic shows on small data: the file has to hold every byte, in order.
 */
TEST_CASE("IO/BinaryFile: a write larger than one piece goes in pieces" *
          doctest::test_suite("io")) {
  using namespace binaryfiletest;
  const unit_test::io::TempDir dir;
  const auto file = dir.path + "/pieces.bin";

  const auto head = pattern(100, 'a');
  const auto body = pattern(53, 'A');
  const auto patch = pattern(30, '0');
  const auto tail = pattern(9, 'k');
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    {
      seissol::io::writer::file::BinaryFile binary(MPI_COMM_SELF, false, 7, collective);
      binary.openFile(file, false);
      binary.writeGlobal(head.data(), head.size());
      binary.writeDistributed(body.data(), body.size());
      binary.writeGlobalAt(patch.data(), patch.size(), 10);
      // what follows without an offset goes behind the distributed data
      binary.writeGlobal(tail.data(), tail.size());
      binary.closeFile();
    }

    auto expected = head;
    expected.insert(expected.end(), body.begin(), body.end());
    expected.insert(expected.end(), tail.begin(), tail.end());
    std::ranges::copy(patch, expected.begin() + 10);
    CHECK(contents(file) == expected);
  }
}

/**
 * The data of a mesh output holds the same cells in every step, so where it goes is laid out by
 * the first step alone; the later ones go behind it without asking the file how large it is. That
 * has to hold with either way of writing, and a new start lays the file out anew.
 */
TEST_CASE("IO/BinaryWriter: data of a fixed layout goes behind the earlier steps" *
          doctest::test_suite("io")) {
  using namespace binaryfiletest;
  using namespace seissol::io::writer;
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const unit_test::io::TempDir dir;
    const auto file = dir.path + "/fixed.bin";

    std::vector<char> expected;
    {
      file::BinaryWriter binary(MPI_COMM_SELF, nullptr, collective);
      for (std::size_t step = 0; step < 4; ++step) {
        const auto data = pattern(37, static_cast<char>('a' + step));
        expected.insert(expected.end(), data.begin(), data.end());
        Writer plan;
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            file, WriteBuffer::create(data.data(), data.size()), 0, step > 0, std::nullopt, true));
        unit_test::io::writeBinaryPlan(binary, plan, MPI_COMM_SELF);
      }
      binary.finalize();
    }
    CHECK(contents(file) == expected);

    // a new start lays the file out anew
    {
      file::BinaryWriter binary(MPI_COMM_SELF, nullptr, collective);
      const auto data = pattern(5, 'z');
      Writer plan;
      plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
          file, WriteBuffer::create(data.data(), data.size()), 0, false, std::nullopt, true));
      unit_test::io::writeBinaryPlan(binary, plan, MPI_COMM_SELF);
      binary.finalize();
      CHECK(contents(file) == data);
    }
  }
}

#ifndef _WIN32
/**
 * The file of a fixed layout is opened by the first step and stays open until the end: closing it
 * and opening it again would make every rank wait for the slowest one that still writes. A link to
 * the file, taken after the first step, then sees every later step, while the name the writer
 * knows stays gone (opening the name again would create a new file). Windows does not remove a
 * file that is open.
 */
TEST_CASE("IO/BinaryWriter: the file of a fixed layout stays open from the first step on" *
          doctest::test_suite("io")) {
  using namespace binaryfiletest;
  using namespace seissol::io::writer;
  for (const bool collective : {true, false}) {
    CAPTURE(collective);
    const unit_test::io::TempDir dir;
    const auto file = dir.path + "/fixed.bin";
    const auto link = dir.path + "/link.bin";

    std::vector<char> expected;
    {
      file::BinaryWriter binary(MPI_COMM_SELF, nullptr, collective);
      for (std::size_t step = 0; step < 3; ++step) {
        const auto data = pattern(29, static_cast<char>('a' + step));
        expected.insert(expected.end(), data.begin(), data.end());
        Writer plan;
        plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
            file, WriteBuffer::create(data.data(), data.size()), 0, step > 0, std::nullopt, true));
        unit_test::io::writeBinaryPlan(binary, plan, MPI_COMM_SELF);
        if (step == 0) {
          std::filesystem::create_hard_link(file, link);
          std::filesystem::remove(file);
        }
      }
      binary.finalize();
    }
    CHECK_FALSE(std::filesystem::exists(file));
    CHECK(contents(link) == expected);
  }
}
#endif

/**
 * Auto writes every part by itself where the output lies on NFS, and together elsewhere. It
 * chooses with the first plan that writes distributed data; the data comes out the same either
 * way.
 */
TEST_CASE("IO/BinaryWriter: auto chooses by the file system of the output" *
          doctest::test_suite("io")) {
  using namespace binaryfiletest;
  using namespace seissol::io::writer;
  const unit_test::io::TempDir dir;
  const auto file = dir.path + "/auto.bin";
  const auto data = pattern(17, 'q');

  file::BinaryWriter binary(MPI_COMM_SELF, nullptr, std::nullopt);
  CHECK_FALSE(binary.collective().has_value());
  Writer plan;
  plan.addInstruction(std::make_shared<instructions::BinaryWrite>(
      file, WriteBuffer::create(data.data(), data.size()), 0, false, std::nullopt, true));
  unit_test::io::writeBinaryPlan(binary, plan, MPI_COMM_SELF);
  binary.finalize();

  REQUIRE(binary.collective().has_value());
  CHECK(binary.collective().value() == !file::outputOnNfs(dir.path));
  CHECK(contents(file) == data);
}

TEST_CASE("IO/MpioInfo: a file is opened with the MPI-IO hints of the environment" *
          doctest::test_suite("io")) {
  using namespace seissol::io::writer;
  const auto before = file::outputMpioHints().size();
  const ScopedEnvironment nodes("SEISSOL_IO_MPIO_CB_NODES", "2");
  // the prefix of the previous writer
  const ScopedEnvironment striping("XDMFWRITER_MPIO_STRIPING_UNIT", "4096");

  const auto hints = file::outputMpioHints();
  CHECK(hints.size() >= std::max<std::size_t>(before, 2));
  const auto set = [&](const std::string& name, const std::string& value) {
    return std::ranges::find(hints, std::pair{name, value}) != hints.end();
  };
  CHECK(set("cb_nodes", "2"));
  CHECK(set("striping_unit", "4096"));

  const file::MpioInfo info;
  int count = 0;
  MPI_Info_get_nkeys(info.get(), &count);
  REQUIRE(count == static_cast<int>(hints.size()));
  std::vector<std::string> names;
  for (int i = 0; i < count; ++i) {
    std::array<char, MPI_MAX_INFO_KEY + 1> name{};
    MPI_Info_get_nthkey(info.get(), i, name.data());
    names.emplace_back(name.data());
  }
  for (const auto& [name, _] : hints) {
    CHECK(std::ranges::find(names, name) != names.end());
  }
}

TEST_CASE("IO/BinaryWriter: a fixed layout travels with the plan" * doctest::test_suite("io")) {
  using namespace seissol::io::writer;
  instructions::BinaryWrite fixed(
      "file.bin", WriteInline::createString("data"), 0, true, std::nullopt, true);
  CHECK(instructions::BinaryWrite(fixed.serialize()).fixedLayout);
  instructions::BinaryWrite free("file.bin", WriteInline::createString("data"), 0, true);
  CHECK_FALSE(instructions::BinaryWrite(free.serialize()).fixedLayout);
}

} // namespace seissol::unit_test
