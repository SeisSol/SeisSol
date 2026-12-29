// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_PARALLEL_HELPERTHREAD_H_
#define SEISSOL_SRC_CORE_PARALLEL_HELPERTHREAD_H_

#include "Core/Parallel/Pin.h"

#include <async/as/Pin.h>
#include <atomic>
#include <functional>
#include <thread>
namespace seissol::parallel {

/// Calls `function` over and over on a thread of its own, until it returns true or stop() is
/// called; that way, the halo exchange can go on by itself. The thread runs on the free CPUs (see
/// Pinning::getFreeCPUsMask()), which makes the constructor collective on the processes of the
/// node.
class HelperThread {
  public:
  HelperThread(std::function<bool()> function, const Pinning* pinning);
  /// Ends the thread after the current call of `function`, and waits for that.
  void stop();
  /// Starts the thread, unless there is one that stop() has not been called for yet (even if that
  /// has finished).
  void start();
  void restart();
  [[nodiscard]] bool finished() const;

  /// Waits for the thread, without asking it to stop: unless stop() came before, until `function`
  /// returns true.
  ~HelperThread();

  HelperThread(const HelperThread&) = delete;
  auto operator=(const HelperThread&) -> HelperThread& = delete;

  HelperThread(HelperThread&&) = delete;
  auto operator=(HelperThread&&) -> HelperThread& = delete;

  private:
  std::function<bool()> function_;
  std::atomic<bool> isFinished_;
  std::atomic<bool> shouldReset_;
  std::thread thread_;
  // the CPU of the communication thread, computed by the thread that creates the helper: the
  // computation is a collective on the processes of the node, which the helper thread must not call
  // (it starts anew in each epoch)
  async::as::CpuMask mask_;
};

} // namespace seissol::parallel
#endif // SEISSOL_SRC_CORE_PARALLEL_HELPERTHREAD_H_
