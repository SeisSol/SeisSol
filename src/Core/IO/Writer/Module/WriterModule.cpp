// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WriterModule.h"

#include "Core/IO/OutputContext.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Module/AsyncWriter.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Modules/Modules.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/Pin.h"

#include <async/Config.h>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::writer::module {

WriterModule::WriterModule(std::string prefix, ScheduledWriter settings, OutputContext context)
    : AsyncWriterModule(context.asyncIO.config()), rank_(seissol::Mpi::mpi.rank()),
      prefix_(std::move(prefix)), executor_(context.asyncIO.writes()),
      settings_(std::move(settings)), context_(context) {}

std::uint64_t WriterModule::nextTicket() {
  // synchronously, the writes run in the order they are issued in anyway
  return context_.asyncIO.config().mode() == async::Mode::Sync ? 0
                                                               : context_.asyncIO.writes().issue();
}

void WriterModule::setUp() {
  logInfo() << "Output Writer" << settings_.name << ": setup.";
  executor_.setName(settings_.name);
  setExecutor(executor_);
  // The thread goes to the CPUs no OpenMP worker uses, with a communication thread or without one:
  // left to ASYNC, it takes the last CPU of the mask it inherits from the main thread, which is the
  // main thread's own core, or its own CPU, while that core computes. The ranks of a node find
  // those CPUs together, so every rank looks them up, also where no thread of the output runs.
  const auto freeCpus = context_.pinning.getFreeCPUsMask();
  if (isAffinityNecessary()) {
    if (!parallel::Pinning::freeCPUsMaskEmpty(freeCpus)) {
      logInfo() << "Output Writer" << settings_.name
                << ": thread affinity: " << parallel::Pinning::maskToString(freeCpus) << "("
                << parallel::Pinning::maskToStringShort(freeCpus).c_str() << ")";
      setAffinityIfNecessary(freeCpus);
    } else if (useCommThread(seissol::Mpi::mpi, context_.env)) {
      logError() << "There are no free CPUs left. Make sure to leave one for the I/O thread(s).";
    }
  }
}

void WriterModule::startup() {
  logInfo() << "Output Writer" << settings_.name << ": startup, running at interval"
            << settings_.interval;
  if (!settings_.extraTimes.empty()) {
    logInfo() << "Output Writer" << settings_.name << ": running also at" << settings_.extraTimes;
  }
  // the dispatcher runs already; the module joins it, together with all ranks
  context_.asyncIO.attach(*this);
  init();

  // we want ASYNC to like us, hence we need to enter a non-zero size here
  planId_ = AsyncWriterModule::addBuffer(nullptr, 1, true);
  assert(planId_ == 0);

  callInit(AsyncWriterInit{});
  // TODO: pinning

  context_.modules.registerHook(*this, ModuleHook::SimulationStart);
  context_.modules.registerHook(*this, ModuleHook::SynchronizationPoint);
  context_.modules.registerHook(*this, ModuleHook::SimulationEnd);
  context_.modules.registerHook(*this, ModuleHook::Shutdown);
  setSyncInterval(settings_.interval);
  addExtraSyncPoints(settings_.extraTimes);
}

void WriterModule::simulationStart(std::optional<double> checkpointTime) {
  const auto startTime = checkpointTime.value_or(0);
  resumed_ = startTime > 0;
  if (startTime == 0) {
    syncPoint(0);
  } else {
    // resume the numbering instead of starting over, which would overwrite the output of the run
    // this one continues
    writeCount_ = outputCountBefore(startTime, settings_.interval, settings_.extraTimes);
    logInfo() << "Output Writer" << settings_.name << ": resuming at output" << writeCount_;
  }
}

void WriterModule::captureSyncPoint(double time) {
  if (settings_.capture) {
    settings_.capture(time);
  }
}

void WriterModule::processSyncPoint(double time) {
  const auto start = std::chrono::steady_clock::now();
  if (lastWrite_ >= 0) {
    logInfo() << "Output Writer" << settings_.name << ": finishing previous write from"
              << lastWrite_;
  }
  wait();
  const auto waited = std::chrono::steady_clock::now();
  logInfo() << "Output Writer" << settings_.name << ": preparing write at" << time;

  // request the write plan
  auto writer = settings_.planWrite(prefix_, writeCount_, time);

  // every HDF5 file of the output says which run wrote to it last
  if (!context_.runId.empty()) {
    for (const auto& file : writer.hdf5Files()) {
      writer.addInstruction(std::make_shared<instructions::Hdf5AttributeWrite>(
          instructions::Hdf5Location(file, {}),
          "runId",
          WriteInline::createString(context_.runId)));
    }
  }
  // the first write to a file moves an earlier one out of the way, if the run resumes
  if (rank_ == 0) {
    for (const auto& file : writer.files()) {
      context_.writtenFiles.add(file.name,
                                settings_.name,
                                resumed_ ? EarlierFile::BackedUp : EarlierFile::Replaced,
                                file.datasets);
    }
  }
  const auto planned = std::chrono::steady_clock::now();

  // decide which buffer each data source of the plan uses; a generated one fills its buffer here
  const auto idsToSend = registry_.assign(writer);
  const auto generated = std::chrono::steady_clock::now();

  // take care of the plan (i.e. resize our managed buffer and send it)
  const auto serialized = writer.serialize();
  AsyncWriterModule::resizeBuffer(planId_, nullptr, serialized.size());
  auto* planBuffer = AsyncWriterModule::managedBuffer<char*>(planId_);
  std::memcpy(planBuffer, serialized.c_str(), serialized.size());
  sendBuffer(planId_, serialized.size());

  // send the plan data
  for (const int id : idsToSend) {
    sendBuffer(id);
  }

  const auto handedOver = std::chrono::steady_clock::now();
  const auto seconds = [](auto from, auto to) {
    return std::chrono::duration<double>(to - from).count();
  };
  // where the main thread spent its time on this write, up to here
  logInfo() << "Output Writer" << settings_.name << ": triggering write at" << time << "after"
            << seconds(start, handedOver) << "s (waiting for the previous write"
            << seconds(start, waited) << "s, plan" << seconds(waited, planned) << "s, data"
            << seconds(planned, generated) << "s, handover" << seconds(generated, handedOver)
            << "s)";
  lastWrite_ = time;
  ++writeCount_;
  call(AsyncWriterExec{.resumed = resumed_, .ticket = nextTicket()});
}

int WriterModule::addBuffer(const void* pointer, std::size_t size) {
  // (every rank contributes its own data, also to a buffer ASYNC manages)
  return AsyncWriterModule::addBuffer(pointer, size);
}

void WriterModule::resizeBuffer(int id, const void* pointer, std::size_t size) {
  AsyncWriterModule::resizeBuffer(id, pointer, size);
}

void* WriterModule::managedBuffer(int id) { return AsyncWriterModule::managedBuffer<void*>(id); }

bool WriterModule::collective() const {
  // the executors of a node join the parts of its ranks under the same id
  return context_.asyncIO.config().mode() == async::Mode::MPI;
}

void WriterModule::agreeOnAny(std::vector<int>& flags) {
  seissol::Mpi::mpi.allreduceContainer(flags, MPI_LOR);
}

void WriterModule::simulationEnd() {
  logInfo() << "Output Writer" << settings_.name << ": finishing output";
  wait();
  // the files the writes kept open for the next one; closing is collective, and takes its turn
  // like a write
  call(AsyncWriterExec{.resumed = resumed_, .ticket = nextTicket(), .close = true});
  wait();
}

void WriterModule::shutdown() {
  logInfo() << "Output Writer" << settings_.name << ": shutdown";
  finalize();
  // in case the simulation did not end the output
  executor_.closeFiles();
}

} // namespace seissol::io::writer::module
