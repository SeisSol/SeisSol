// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_PARALLEL_PIN_H_
#define SEISSOL_SRC_CORE_PARALLEL_PIN_H_

#include "Core/Common/IntegerMaskParser.h"

#include <async/as/Pin.h>
#include <cstddef>
#include <deque>
#include <optional>
#include <string>
#include <utils/env.h>
#include <vector>

namespace seissol::parallel {

/**
 * What it takes to share out the CPUs of a node that no OpenMP worker uses (see
 * Pinning::shareFreeCpus).
 */
struct NodeCpus {
  //! per process of the node: the CPUs its OpenMP workers are pinned to
  std::vector<std::vector<int>> workers;
  //! per process of the node: the CPUs it may run on at all
  std::vector<std::vector<int>> allowed;
  //! per CPU: the part of the node it is in (its NUMA domain, if known)
  std::vector<int> domain;
  //! per CPU: the core it is a hardware thread of
  std::vector<int> core;
};

/// The CPUs of the OpenMP threads, and those that are free for other threads, such as those of the
/// halo exchange and the outputs. Only Linux has CPU masks; elsewhere, no thread gets pinned.
class Pinning {
  private:
  async::as::CpuMask openmpMask_{};
  async::as::CpuMask onlineMask_{};
  IntegerMaskParser::MaskType parsedFreeCPUsMask_;
  // per CPU: its core, named by the first hardware thread of it
  std::vector<int> cores_;
  bool communicationThread_{false};

  /**
   * @return Per process of the node: its share of the CPUs without an OpenMP worker; the one for
   * the communication thread comes first. (collective on the processes of the node)
   */
  [[nodiscard]] std::vector<std::vector<int>> freeCpusOfNode() const;
  /**
   * @return That of this process. (collective on the processes of the node)
   */
  [[nodiscard]] std::vector<int> ownFreeCpus() const;
  /**
   * @param freeCpus This process's share of the CPUs without an OpenMP worker
   *
   * @return What getFreeCPUsMask() gives. To be called by the main thread.
   */
  [[nodiscard]] std::vector<int> outputCpus(std::vector<int> freeCpus) const;

  public:
  Pinning();

  static std::deque<bool> parseOnlineCpuMask(std::string s, unsigned numberOfConfiguredCpus);
  async::as::CpuMask computeOnlineCpuMask();
  [[nodiscard]] static async::as::CpuMask getWorkerUnionMask();
  /**
   * Shares out the CPUs without an OpenMP worker among the processes of a node: the processes with
   * workers in a domain get equally many of the free CPUs there. Only if there are fewer CPUs than
   * processes, some of them get the same one.
   *
   * Threads that poll must not meet on a CPU: they would take turns there, each for some
   * milliseconds, until the scheduler of the operating system moves one of them, and with them all
   * processes that wait for their messages.
   *
   * @return per process: its CPUs, those on cores without any worker first
   */
  [[nodiscard]] static std::vector<std::vector<int>> shareFreeCpus(const NodeCpus& node);
  /**
   * @return The CPU for the communication thread, which polls all the time and hence gets it for
   * itself, unless the process has no other free CPU; none if no CPU is free. (collective on the
   * processes of the node)
   */
  [[nodiscard]] async::as::CpuMask getCommunicationCPUMask() const;
  /**
   * @return The CPUs for the threads of this process besides the OpenMP workers and the
   * communication thread, e.g. those that write the output; none if no CPU is free. If the only
   * free CPU is for the communication thread, they are those of getBackgroundCPUMask() if the
   * kernels run on a device, and else that CPU. To be called by the main thread. (collective on
   * the processes of the node)
   */
  [[nodiscard]] async::as::CpuMask getFreeCPUsMask() const;
  /**
   * The CPUs for the thread that collects the output of a node, on the process that writes it:
   * those of the other processes, which write nothing themselves.
   *
   * That thread looks for messages now and then. On the CPU of the thread that writes, it would
   * take the turn of that one, often within MPI, and then wait for the lock that the other one
   * holds until its own turn is over; so would the communication thread and the main thread of the
   * process, and all processes that wait for their messages.
   *
   * @param shares Per process of the node: its share of the CPUs without an OpenMP worker (see
   * shareFreeCpus())
   * @param process The process that writes
   * @param communicationThread Whether the first one of each share is for a communication thread
   *
   * @return the CPUs of the other processes but those of their communication threads
   */
  [[nodiscard]] static std::vector<int> collectorCpus(const std::vector<std::vector<int>>& shares,
                                                      std::size_t process,
                                                      bool communicationThread);
  /**
   * @return The CPUs for the thread of this process that collects the output of the node, should
   * it be the one that writes it: those of collectorCpus(); if there are none, those of the
   * OpenMP workers but the main thread if the kernels run on a device, and else those of
   * getFreeCPUsMask(). To be called by the main thread. (collective on the processes of the node)
   */
  [[nodiscard]] async::as::CpuMask getCollectorCPUMask() const;
  /**
   * The CPUs for a thread that has something to do now and then, for some milliseconds: neither the
   * main thread nor the communication thread can wait that long, least of all if the kernels run on
   * a device.
   *
   * @param workers The CPUs of the OpenMP workers of this process
   * @param freeCpus Its share of the CPUs without one (see shareFreeCpus())
   * @param communicationThread Whether the first one of those is for a communication thread
   * @param mainThread The CPUs the main thread may run on
   *
   * @return the other CPUs without an OpenMP worker; if there are none, those of the workers but
   * the main thread, which idle most of the time if the kernels run on a device
   */
  [[nodiscard]] static std::vector<int> backgroundCpus(const std::vector<int>& workers,
                                                       const std::vector<int>& freeCpus,
                                                       bool communicationThread,
                                                       const std::vector<int>& mainThread);
  /**
   * @return The CPUs for the threads of this process that have something to do now and then, e.g.
   * those that read the power meters of the node (see backgroundCpus()); none if there is no CPU
   * for them alone. To be called by the main thread. (collective on the processes of the node)
   */
  [[nodiscard]] async::as::CpuMask getBackgroundCPUMask() const;
  /**
   * The CPUs for a thread that works with an OpenMP team of its own while the kernels run on a
   * device.
   *
   * @param workers The CPUs of the OpenMP workers of this process
   * @param freeCpus Its share of the CPUs without one (see shareFreeCpus())
   * @param communicationThread Whether the first one of those is for a communication thread
   * @param mainThread The CPUs the main thread may run on
   *
   * @return the CPUs without an OpenMP worker, except the one of the communication thread; if they
   * are fewer than the workers, also the CPUs of the workers, which idle most of the time, except
   * those of the main thread
   */
  [[nodiscard]] static std::vector<int> teamCpus(const std::vector<int>& workers,
                                                 const std::vector<int>& freeCpus,
                                                 bool communicationThread,
                                                 const std::vector<int>& mainThread);
  /**
   * @return The CPUs for the thread of the outputs and its OpenMP team, while the kernels run on a
   * device (see teamCpus()); none if there are only those of the main thread. To be called by the
   * main thread. (collective on the processes of the node)
   */
  [[nodiscard]] async::as::CpuMask getTeamCPUMask() const;
  /**
   * @return Whether the operating system lets this process run on any CPU in @p mask; it need not,
   * e.g. where a job got only some of the CPUs of its node.
   */
  [[nodiscard]] static bool mayRunOn(const async::as::CpuMask& mask);
  static bool freeCPUsMaskEmpty(const async::as::CpuMask& mask);
  /**
   * @return The lowest CPU in @p mask, or none if the mask is empty.
   */
  [[nodiscard]] static std::optional<int> firstCpu(const async::as::CpuMask& mask);
  [[nodiscard]] async::as::CpuMask getOnlineMask() const;
  [[nodiscard]] static bool areAllCpusOnline();
  void pinToFreeCPUs() const;
  /**
   * Pins the calling thread to @p mask. Unlike pinToFreeCPUs(), it calls no collective, so that a
   * thread of its own can call it with a mask that the main thread has computed.
   */
  static void pinCurrentThread(const async::as::CpuMask& mask);
  static std::string maskToString(const async::as::CpuMask& mask);
  static std::string maskToStringShort(const async::as::CpuMask& mask);
  /// The CPUs of the OpenMP threads of all processes of the node. Collective on them.
  [[nodiscard]] static async::as::CpuMask getNodeMask();
  void checkEnvVariables(utils::Env& env);
};

} // namespace seissol::parallel

#endif // SEISSOL_SRC_CORE_PARALLEL_PIN_H_
