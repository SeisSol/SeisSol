// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_STAGEDMPIHALOTRANSPORT_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_STAGEDMPIHALOTRANSPORT_H_

#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/HaloTransport.h"
#include "Core/TimeStepping/Halo/Mpi/MpiRequestPool.h"

#include <Device/device.h>
#include <cstddef>
#include <cstdint>
#include <list>
#include <mpi.h>
#include <string>
#include <vector>

namespace seissol::solver {

/**
 * Sends and receives the halo regions with MPI through pinned host buffers: the copy regions are
 * copied from the device before sending, the ghost regions to the device after receiving. For MPI
 * libraries that cannot work on device memory. All transports of a process test their messages
 * together, in the given pool.
 */
class StagedMpiHaloTransport : public HaloTransport {
  public:
  StagedMpiHaloTransport(const RemoteClusterPair& regions,
                         bool persistent,
                         MpiRequestPool& requests);
  ~StagedMpiHaloTransport() override;

  StagedMpiHaloTransport(const StagedMpiHaloTransport&) = delete;
  StagedMpiHaloTransport(StagedMpiHaloTransport&&) = delete;
  StagedMpiHaloTransport& operator=(const StagedMpiHaloTransport&) = delete;
  StagedMpiHaloTransport& operator=(StagedMpiHaloTransport&&) = delete;

  void startSend() override;
  bool testSend() override;
  void startReceive() override;
  bool testReceive() override;
  void finalize() override;
  [[nodiscard]] std::string describe() const override;

  private:
  /// Sends a region whose data has arrived on the host.
  void send(std::size_t region);

  RemoteClusterPair regions_;
  bool persistent_;
  MpiRequestPool& requests_;
  // the latest request of each region, or its persistent one
  std::vector<MPI_Request> sendRequests_;
  std::vector<MPI_Request> recvRequests_;
  // the regions whose messages are in flight, and those whose messages have arrived and are on
  // their way to the device; and the latest look at the requests that this transport knows
  std::list<std::size_t> sendQueue_;
  std::list<std::size_t> receiveQueue_;
  std::list<std::size_t> arrivedQueue_;
  std::uint64_t sendLook_{0};
  std::uint64_t receiveLook_{0};
  std::vector<void*> hostCopyRegions_;
  std::vector<void*> hostGhostRegions_;
  std::vector<void*> copyStreams_;
  std::vector<void*> ghostStreams_;
  double sendBegin_{-1};
  double receiveBegin_{-1};
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_MPI_STAGEDMPIHALOTRANSPORT_H_
