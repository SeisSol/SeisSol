// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_PARALLEL_SYSTEMINFO_H_
#define SEISSOL_SRC_CORE_PARALLEL_SYSTEMINFO_H_

#include <string>
#include <vector>

namespace seissol {

/**
 * Provides infos about the system we run on.
 * Also prints them on the command line on setup.
 * TODO: maybe move most printing code from Simulation/SeisSol.h here.
 */
class SystemInfo {
  public:
  /**
   * Collects the data, and prints it. Collective.
   */
  void init();

  /**
   * @return the host names of all ranks in the communicator of the application, on rank 0; as many
   * empty strings on the others
   */
  [[nodiscard]] const auto& getHostNames() const { return hostNames_; }

  /// The PCI addresses of the devices of all ranks, on rank 0; as many empty strings on the others,
  /// and none at all in a build without a device.
  [[nodiscard]] const auto& getPCIAddresses() const { return pcis_; }

  private:
  /// print the host name
  void loadHostInfo();

  /// print info about the GPUs in use (if any) and how they are connected to the node
  void loadGPUInfo();

  std::vector<std::string> hostNames_;
  std::vector<std::string> pcis_;
};

} // namespace seissol
#endif // SEISSOL_SRC_CORE_PARALLEL_SYSTEMINFO_H_
