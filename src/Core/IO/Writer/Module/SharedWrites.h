// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_MODULE_SHAREDWRITES_H_
#define SEISSOL_SRC_CORE_IO_WRITER_MODULE_SHAREDWRITES_H_

#include "Core/IO/Writer/File/RunFiles.h"

#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <string>
#include <utility>

namespace seissol::io::writer::module {

/**
 * @brief What the writes of all outputs of a run share: the order they run in, and the files they
 * have written. The dispatcher of the run holds it (see AsyncIO).
 *
 * With one executor thread per output, on every rank or on the executor ranks of a node, the writes
 * of all outputs have to run in the order they are issued in, which is the same on every rank.
 * Every write is collective on the communicator of the executors, and only one runs at a time, as
 * HDF5 is not thread-safe; if they ran in the order the threads happen to arrive in, two ranks
 * could each wait in a different write for the other.
 */
class SharedWrites {
  public:
  /**
   * @brief The place of the next write among those of all outputs, from one on; on the thread that
   * processes the synchronization points (see Modules).
   */
  std::uint64_t issue() { return ++issued_; }

  /**
   * @brief Runs @p write, which gets the files the run has written, when no other one runs.
   *
   * With a place (@p ticket, see issue()), once the writes issued before it are done; without one
   * (zero), as soon as possible.
   */
  template <typename F>
  void run(std::uint64_t ticket, F&& write) {
    {
      std::unique_lock lock(mutex_);
      if (ticket != 0) {
        turn_.wait(lock, [&] { return next_ == ticket; });
      }
      std::invoke(std::forward<F>(write), files_);
      if (ticket != 0) {
        ++next_;
      }
    }
    turn_.notify_all();
  }

  /**
   * @brief Sets the time stamp in the names of the backups of the run (see file::RunFiles); before
   * the first write.
   */
  void setBackupStamp(const std::string& stamp) {
    const std::scoped_lock lock(mutex_);
    files_.backupStamp = stamp;
  }

  private:
  std::mutex mutex_;
  //! Signaled whenever a write is done, for the one whose turn is next.
  std::condition_variable turn_;
  //! The place of the write whose turn it is; guarded by the mutex.
  std::uint64_t next_{1};
  //! What the outputs of the run have written; guarded by the mutex.
  file::RunFiles files_;
  //! The place of the last write that was issued; only one thread at a time issues writes.
  std::uint64_t issued_{0};
};

} // namespace seissol::io::writer::module

#endif // SEISSOL_SRC_CORE_IO_WRITER_MODULE_SHAREDWRITES_H_
