// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_PROXY_COMMON_H_
#define SEISSOL_SRC_PROXY_COMMON_H_

#include "Common/ConfigRegistry.h"
#include "Common/Executor.h"

#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace seissol::proxy {

enum class Kernel { All = 0, Local, Neighbor, Ader, LocalWOAder, NeighborDR, GodunovDR, AllDR };

enum class OutputFormat { Plain, Json };

struct ProxyConfig {
  unsigned cells{static_cast<unsigned>(1e5)};
  unsigned timesteps{10};
  std::vector<Kernel> kernels;
  bool verbose{true};
  Executor executor;
  //! The configuration the kernels run in.
  ConfigId config{defaultConfig()};
  //! For how many seconds the kernels run before the timed steps (besides one step in any case): a
  //! device raises its clocks only under load, within some hundred milliseconds.
  double warmup{0};
  //! A file with the cells, neighbors and face relations of a real mesh layer (ProxyLayer), in
  //! place of random ones; it also gives the number of cells. Empty: random neighbors.
  std::string layer;
};

struct ProxyOutput {
  double time{};
  double cycles{};
  /// Which hardware counter `cycles` came from; see Proxy/Cycles.h.
  std::string_view cycleSource{"none"};
  double libxsmmNumTotalGFlop{};
  double pspammNumTotalGFlop{};
  double libxsmmAndpspammNumTotalGFlop{};
  double actualNonZeroGFlop{};
  double actualHardwareGFlop{};
  double gib{};
  double kernelGib{};
  double nonZeroFlopPerCycle{};
  double hardwareFlopPerCycle{};
  double bytesPerCycle{};
  double kernelBytesPerCycle{};
  double nonZeroGFlops{};
  double hardwareGFlops{};
  double gibPerSecond{};
  double kernelGibPerSecond{};
  //! The part of the node whose energy the run is put against: node, devices or cpu, the first
  //! that the node measures; none if it measures none.
  std::string energyBasis{"none"};
  //! The energy of that part during the run, in joules, and its mean power, in watts.
  double joules{};
  double watts{};
  double nonZeroGFlopPerJoule{};
  double hardwareGFlopPerJoule{};
  //! The energy of every part of the node that it measures, in joules, by the name of the part.
  std::vector<std::pair<std::string, double>> partJoules;
};

struct Aux {
  static auto kernel2str(const std::vector<Kernel>& kernels) -> std::string;

  static auto str2kernel(const std::string& kernelStr) -> std::vector<Kernel>;

  static auto getAllowedKernels() -> std::vector<std::string>;

  static void writeOutput(std::ostream& stream,
                          const ProxyOutput& output,
                          const std::string& kernelStr,
                          OutputFormat format);

  static void displayOutput(const ProxyOutput& output, const std::string& kernelStr);
};

} // namespace seissol::proxy

#endif // SEISSOL_SRC_PROXY_COMMON_H_
