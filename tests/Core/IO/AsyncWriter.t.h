// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Dimension.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Module/AsyncWriter.h"
#include "Core/IO/Writer/Module/SharedWrites.h"
#include "Core/IO/Writer/Writer.h"
#include "WriterHarness.t.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace asyncwritertest {
using namespace seissol::io;
using namespace seissol::io::writer;

//! A plan writing one managed buffer, plus the values that buffer is expected to hold.
inline std::pair<Writer, std::vector<std::int64_t>>
    makePlan(const std::string& file, const std::string& name, std::int64_t base) {
  std::vector<std::int64_t> expected(16);
  for (std::size_t i = 0; i < expected.size(); ++i) {
    expected[i] = base + static_cast<std::int64_t>(i);
  }

  const auto source = GeneratedBuffer::createElementwise<std::int64_t>(
      expected.size(), 1, {}, [base](std::int64_t* target, std::size_t index) {
        target[0] = base + static_cast<std::int64_t>(index);
      });

  Writer writer;
  writer.addInstruction(
      std::make_shared<instructions::Hdf5DataWrite>(instructions::Hdf5Location(file, {"group"}),
                                                    name,
                                                    source,
                                                    datatype::inferDatatype<std::int64_t>()));
  return {std::move(writer), expected};
}

} // namespace asyncwritertest

using namespace asyncwritertest;

// ---------------------------------------------------------------------------
// The executor side: everything reaches it through ExecInfo buffers
// ---------------------------------------------------------------------------

/**
 * WriterModule and AsyncWriter only share ExecInfo: buffer 0 carries the serialized plan, the
 * remaining buffers carry the data, and the plan refers to them by the ids WriterModule assigned.
 * If those two ends ever disagree about an id, the executor writes whatever happens to sit at that
 * index -- silently, since every buffer is just bytes.
 */
TEST_CASE("IO/AsyncWriter: the plan and its buffers travel through ExecInfo" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto file = dir.path + "/async.h5";

  auto [writer, expected] = makePlan(file, "values", 100);

  io::LocalExecInfo info;
  const auto planId = info.addBuffer(0);
  CHECK(planId == 0);

  // materialize the managed buffer and tell the plan where it went, as WriterModule does
  auto sources = writer.getInstructions().front()->dataSources();
  REQUIRE(sources.size() == 1);
  auto* adhoc = dynamic_cast<AdhocBuffer*>(sources.front().get());
  REQUIRE(adhoc != nullptr);
  const auto dataId = info.addBuffer(adhoc->getTargetSize());
  CHECK(dataId == 1);
  adhoc->setData(info.bufferData(dataId).data());
  sources.front()->assignId(dataId);

  const auto plan = writer.serialize();
  info.resizeBuffer(planId, plan.size());
  std::ranges::copy(plan, info.bufferData(planId).begin());

  // the id has to survive into the serialized plan, otherwise the executor cannot find the data
  CHECK(plan.find("id: " + std::to_string(dataId)) != std::string::npos);

  module::SharedWrites run;
  module::AsyncWriter executor(run);
  executor.execInit(info, module::AsyncWriterInit{});
  executor.exec(info, module::AsyncWriterExec{});
  executor.execWait(info);

  REQUIRE(std::filesystem::exists(file));
  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(file);
  hdf5.openGroup("group");
  const auto values = hdf5.readData<std::int64_t>("values");
  REQUIRE(values.size() == expected.size());
  for (std::size_t i = 0; i < expected.size(); ++i) {
    CHECK(values[i] == expected[i]);
  }
  hdf5.closeGroup();
  hdf5.closeFile();
}

/**
 * The executor keeps its Writer and its WriteInstance as members and is reused across output
 * steps, so a leftover from one plan must not leak into the next one.
 */
TEST_CASE("IO/AsyncWriter: one executor runs several plans" * doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;

  module::SharedWrites run;
  module::AsyncWriter executor(run);

  for (std::int64_t step = 0; step < 3; ++step) {
    const auto file = dir.path + "/async-" + std::to_string(step) + ".h5";
    auto [writer, expected] = makePlan(file, "values", 1000 * (step + 1));

    io::LocalExecInfo info;
    const auto planId = info.addBuffer(0);
    auto sources = writer.getInstructions().front()->dataSources();
    auto* adhoc = dynamic_cast<AdhocBuffer*>(sources.front().get());
    const auto dataId = info.addBuffer(adhoc->getTargetSize());
    adhoc->setData(info.bufferData(dataId).data());
    sources.front()->assignId(dataId);

    const auto plan = writer.serialize();
    info.resizeBuffer(planId, plan.size());
    std::ranges::copy(plan, info.bufferData(planId).begin());

    executor.execInit(info, module::AsyncWriterInit{});
    executor.exec(info, module::AsyncWriterExec{});
    executor.execWait(info);

    reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
    hdf5.openFile(file);
    hdf5.openGroup("group");
    const auto values = hdf5.readData<std::int64_t>("values");
    REQUIRE(values.size() == expected.size());
    CHECK(values.front() == expected.front());
    CHECK(values.back() == expected.back());
    hdf5.closeGroup();
    hdf5.closeFile();
  }
}

/**
 * A file every write goes to -- a time series -- stays open from one write to the next, rather than
 * being opened collectively for every step anew. It has to hold every step all the same once the
 * output closes it, as it does when the simulation ends.
 */
TEST_CASE("IO/AsyncWriter: a file every write appends to holds every step once closed" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto file = dir.path + "/series.h5";

  module::SharedWrites run;
  module::AsyncWriter executor(run);

  constexpr std::int64_t Steps = 4;
  constexpr std::int64_t Values = 8;
  std::vector<std::int64_t> expected;
  for (std::int64_t step = 0; step < Steps; ++step) {
    std::vector<std::int64_t> values(Values);
    for (std::int64_t i = 0; i < Values; ++i) {
      values[i] = 100 * step + i;
    }
    expected.insert(expected.end(), values.begin(), values.end());

    Writer writer;
    writer.addInstruction(std::make_shared<instructions::Hdf5DataWrite>(
        instructions::Hdf5Location(file, {"group"}),
        "values",
        WriteInline::createShaped<std::int64_t>({Dimension::appended(Values)}, values),
        datatype::inferDatatype<std::int64_t>()));

    io::LocalExecInfo info;
    const auto planId = info.addBuffer(0);
    const auto plan = writer.serialize();
    info.resizeBuffer(planId, plan.size());
    std::ranges::copy(plan, info.bufferData(planId).begin());

    executor.execInit(info, module::AsyncWriterInit{});
    executor.exec(info, module::AsyncWriterExec{});
    executor.execWait(info);
  }

  // what WriterModule asks for when the simulation ends
  const io::LocalExecInfo info;
  executor.exec(info, module::AsyncWriterExec{.resumed = false, .ticket = 0, .close = true});

  reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
  hdf5.openFile(file);
  hdf5.openGroup("group");
  const auto values = hdf5.readData<std::int64_t>("values");
  REQUIRE(values.size() == expected.size());
  for (std::size_t i = 0; i < expected.size(); ++i) {
    CHECK(values[i] == expected[i]);
  }
  hdf5.closeGroup();
  hdf5.closeFile();
}

/**
 * The plan is written into a buffer of exactly its own length, so a serialization that is not
 * stable under a round trip would truncate or corrupt it on the next step.
 */
TEST_CASE("IO/AsyncWriter: the serialized plan is stable" * doctest::test_suite("io")) {
  auto [writer, expected] = makePlan("some.h5", "values", 0);
  writer.getInstructions().front()->dataSources().front()->assignId(7);

  const auto once = writer.serialize();
  Writer restored(once);
  const auto twice = restored.serialize();
  CHECK(once == twice);

  Writer restoredAgain(twice);
  CHECK(restoredAgain.getInstructions().size() == writer.getInstructions().size());
  CHECK(restoredAgain.serialize() == once);
}

// ---------------------------------------------------------------------------
// What the writes of all outputs of a run share
// ---------------------------------------------------------------------------

/**
 * With a thread per output, the threads come to their writes in any order. A write is collective,
 * though, so all ranks have to run them in the order the main thread has issued them in.
 */
TEST_CASE("IO/SharedWrites: the writes run in the order they are issued in" *
          doctest::test_suite("io")) {
  constexpr std::size_t Threads = 4;
  constexpr std::uint64_t Writes = 200;

  module::SharedWrites run;
  // the first write belongs to the thread that starts last
  std::vector<std::vector<std::uint64_t>> tickets(Threads);
  for (std::uint64_t write = 0; write < Writes; ++write) {
    tickets[Threads - 1 - (write + write / 3) % Threads].push_back(run.issue());
  }

  // one without a place waits for none of them, and none for it
  bool closed = false;
  run.run(0, [&](file::RunFiles& /*files*/) { closed = true; });
  CHECK(closed);

  // (the writes exclude each other)
  std::vector<std::uint64_t> order;
  std::vector<std::thread> threads;
  threads.reserve(Threads);
  for (std::size_t i = 0; i < Threads; ++i) {
    threads.emplace_back([&, i] {
      for (const auto ticket : tickets[i]) {
        run.run(ticket, [&](file::RunFiles& /*files*/) { order.push_back(ticket); });
      }
    });
  }
  for (auto& thread : threads) {
    thread.join();
  }

  std::vector<std::uint64_t> expected(Writes);
  std::iota(expected.begin(), expected.end(), std::uint64_t{1});
  CHECK(order == expected);
}

/**
 * Which files are its own is a matter of the run, not of the process: a second run in the same
 * process finds the files of the first as if another program had left them.
 */
TEST_CASE("IO/SharedWrites: a second run in a process does not append to the files of the first" *
          doctest::test_suite("io")) {
  const unit_test::io::TempDir dir;
  const auto file = dir.path + "/series.h5";

  const auto append = [&](module::SharedWrites& run, std::int64_t value, bool resumed) {
    Writer writer;
    writer.addInstruction(std::make_shared<instructions::Hdf5DataWrite>(
        instructions::Hdf5Location(file, {"group"}),
        "values",
        WriteInline::createShaped<std::int64_t>({Dimension::appended(1)}, {value}),
        datatype::inferDatatype<std::int64_t>()));
    io::LocalExecInfo info;
    static_cast<void>(io::preparePlan(writer, info));

    module::AsyncWriter executor(run);
    executor.execInit(info, module::AsyncWriterInit{});
    executor.exec(info, module::AsyncWriterExec{.resumed = resumed});
    executor.execWait(info);
    executor.closeFiles();
  };
  const auto content = [](const std::string& path) {
    reader::file::Hdf5Reader hdf5(MPI_COMM_SELF);
    hdf5.openFile(path);
    hdf5.openGroup("group");
    auto values = hdf5.readData<std::int64_t>("values");
    hdf5.closeGroup();
    hdf5.closeFile();
    return values;
  };

  module::SharedWrites first;
  append(first, 1, false);
  append(first, 2, false);
  CHECK(content(file) == std::vector<std::int64_t>{1, 2});

  module::SharedWrites second;
  append(second, 3, false);
  append(second, 4, false);
  CHECK(content(file) == std::vector<std::int64_t>{3, 4});

  // one that resumes from a checkpoint keeps them, under the time the run gives its backups
  module::SharedWrites resumed;
  resumed.setBackupStamp("later");
  append(resumed, 5, true);
  append(resumed, 6, true);
  CHECK(content(file) == std::vector<std::int64_t>{5, 6});
  CHECK(content(dir.path + "/series.bak_later.h5") == std::vector<std::int64_t>{3, 4});
}

} // namespace seissol::unit_test
