// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AsyncIO.h"

#include "Core/IO/Writer/File/FileProperties.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/Pin.h"

#include <async/Config.h>
#include <async/Dispatcher.h>
#include <mpi.h>
#include <string>
#include <utils/env.h>
#include <utils/logger.h>

namespace seissol::io {

AsyncIO::AsyncIO(utils::Env& env)
    : async::Dispatcher(async::Config(utils::Env{env.prefix() + "ASYNC_", "ASYNC_"})),
      prefix_(env.prefix() + "ASYNC_") {}

bool AsyncIO::initDispatcher(const parallel::Pinning& pinning) {
  // where an executor computes as well, the thread that coordinates the output of its node goes
  // where the computation leaves room, and away from the threads that write
  const bool roomLeft = !parallel::Pinning::freeCPUsMaskEmpty(pinning.getFreeCPUsMask());
  const auto collectorCpus = pinning.getCollectorCPUMask();
  if (roomLeft) {
    setAffinity(collectorCpus);
  }

  // AUTO writes asynchronously where every rank leaves CPUs free for the threads of the output, as
  // it does for a communication thread
  automatic_ = config().mode() == async::Mode::Auto;
  if (automatic_) {
    const int room = seissol::Mpi::mpi.allreduce(roomLeft ? 1 : 0, MPI_MIN);
    if (room == 0) {
      setMode(async::Mode::Sync);
    }
  }

  async::Dispatcher::init();

  const auto layout = async::Dispatcher::layout();
  // the mode as the log names it, with AUTO where that chose it
  const std::string named = automatic_ ? "ASYNC mode AUTO: " : "ASYNC mode ";
  switch (layout.mode) {
  case async::Mode::Sync:
    logInfo() << ("Asynchronous output: off (" + named + "SYNC).").c_str();
    if (automatic_) {
      logInfo() << "Not every rank leaves CPUs free for the threads of the asynchronous output.";
    }
    break;
  case async::Mode::Thread:
    logInfo() << ("Asynchronous output (" + named + "THREAD): a thread on every rank.").c_str();
    break;
  case async::Mode::Auto:
    // init() has settled it
    break;
  case async::Mode::MPI: {
    logInfo() << ("Asynchronous output (" + named + "NODE):").c_str() << layout.executors
              << "executor rank(s) on" << layout.nodes << "node(s)," << layout.executorsPerNode
              << "per group of" << layout.groupNodes << "node(s), each collecting the output of"
              << layout.minGroupRanks << "to" << layout.maxGroupRanks << "ranks;"
              << (layout.exclusive ? "they do not compute." : "they compute as well.");
    if (!layout.rankOrdered) {
      logError() << "The ranks of a node are not numbered one after another (as with a round-robin"
                 << "placement), so the executors of ASYNC mode NODE would not hold the output in"
                 << "the order of the ranks. Place the ranks block-wise, or use ASYNC mode THREAD.";
    }
    if (layout.exclusive) {
      logError() << "SeisSol sets up its output once the simulation runs, which only executors"
                 << "that compute as well can take on. Unset"
                 << (prefix_ + "EXECUTOR_EXCLUSIVE").c_str() << "or use ASYNC mode THREAD.";
    }
    const int noRoom = seissol::Mpi::mpi.allreduce((isExecutor() && !roomLeft) ? 1 : 0, MPI_MAX);
    if (noRoom != 0) {
      logWarning() << "No CPUs are left free on (some) executor ranks: the threads that coordinate"
                   << "and write the output share the cores of the computation there.";
    }
    break;
  }
  }

  for (const auto& [name, value] : writer::file::outputMpioHints()) {
    logInfo() << "Output: MPI-IO hint" << name << "=" << value;
  }

  seissol::Mpi::mpi.setComm(commWorld());

  return dispatch();
}

void AsyncIO::finalizeDispatcher() {
  // Call parent class
  async::Dispatcher::finalize();

  // Reset the MPI communicator
  seissol::Mpi::mpi.setComm(MPI_COMM_WORLD);
}

} // namespace seissol::io
