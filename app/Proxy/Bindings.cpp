// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/Executor.h"
#include "Simulation/Bench/Proxy.h"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py = pybind11;

PYBIND11_MODULE(seissol_proxy_bindings, module) {
  using namespace seissol::proxy;
  py::enum_<Kernel>(module, "Kernel")
      .value("all", Kernel::All)
      .value("all_dr", Kernel::AllDR)
      .value("local", Kernel::Local)
      .value("neigh", Kernel::Neighbor)
      .value("ader", Kernel::Ader)
      .value("localwoader", Kernel::LocalWOAder)
      .value("neigh_dr", Kernel::NeighborDR)
      .value("godunov_dr", Kernel::GodunovDR)
      .value("plast", Kernel::Plasticity)
      .value("plast_yield", Kernel::PlasticityYield)
      .value("fl", Kernel::FrictionLaw)
      .export_values();

  py::class_<FrictionLaw>(module, "FrictionLaw")
      .def(py::init<>())
      .def_readwrite("type", &FrictionLaw::type)
      .def_readwrite("thermal_pressurization", &FrictionLaw::thermalPressurization)
      .def_readwrite("dilatancy", &FrictionLaw::dilatancy)
      .def_readwrite("viscous_flow", &FrictionLaw::viscousFlow)
      .def_readwrite("opening", &FrictionLaw::opening)
      .def_readwrite("prakash_clifton", &FrictionLaw::prakashClifton);

  py::enum_<Mode>(module, "Mode")
      .value("kernel", Mode::Kernel)
      .value("cluster", Mode::Cluster)
      .value("engine", Mode::Engine)
      .export_values();

  py::enum_<CellPlasticity>(module, "CellPlasticity")
      .value("none", CellPlasticity::None)
      .value("elastic", CellPlasticity::Elastic)
      .value("yield", CellPlasticity::Yield)
      .export_values();

  py::enum_<seissol::Executor>(module, "Executor")
      .value("host", seissol::Executor::Host)
      .value("device", seissol::Executor::Device)
      .export_values();

  py::class_<ProxyConfig>(module, "ProxyConfig")
      .def(py::init<>())
      .def_readwrite("cells", &ProxyConfig::cells)
      .def_readwrite("timesteps", &ProxyConfig::timesteps)
      // (the kernels of a step, one after the other)
      .def_readwrite("kernel", &ProxyConfig::kernels)
      .def_readwrite("mode", &ProxyConfig::mode)
      .def_readwrite("plasticity", &ProxyConfig::plasticity)
      .def_readwrite("friction_law", &ProxyConfig::frictionLaw)
      .def_readwrite("verbose", &ProxyConfig::verbose)
      .def_readwrite("executor", &ProxyConfig::executor)
      .def_readwrite("layer", &ProxyConfig::layer);

  py::class_<ProxyOutput>(module, "ProxyOutput")
      .def(py::init<>())
      .def_readwrite("time", &ProxyOutput::time)
      .def_readwrite("cycles", &ProxyOutput::cycles)
      .def_readwrite("libxsmm_num_total_gflop", &ProxyOutput::libxsmmNumTotalGFlop)
      .def_readwrite("pspamm_num_total_gflop", &ProxyOutput::pspammNumTotalGFlop)
      .def_readwrite("libxsmm_and_pspamm_num_total_gflop",
                     &ProxyOutput::libxsmmAndpspammNumTotalGFlop)
      .def_readwrite("actual_non_zero_gflop", &ProxyOutput::actualNonZeroGFlop)
      .def_readwrite("actual_hardware_gflop", &ProxyOutput::actualHardwareGFlop)
      .def_readwrite("gib", &ProxyOutput::gib)
      .def_readwrite("non_zero_flop_per_cycle", &ProxyOutput::nonZeroFlopPerCycle)
      .def_readwrite("hardware_flop_per_cycle", &ProxyOutput::hardwareFlopPerCycle)
      .def_readwrite("bytes_per_cycle", &ProxyOutput::bytesPerCycle)
      .def_readwrite("non_zero_gflops", &ProxyOutput::nonZeroGFlops)
      .def_readwrite("hardware_gflops", &ProxyOutput::hardwareGFlops)
      .def_readwrite("gib_per_second", &ProxyOutput::gibPerSecond)
      .def_readwrite("energy_basis", &ProxyOutput::energyBasis)
      .def_readwrite("joules", &ProxyOutput::joules)
      .def_readwrite("watts", &ProxyOutput::watts)
      .def_readwrite("non_zero_gflop_per_joule", &ProxyOutput::nonZeroGFlopPerJoule)
      .def_readwrite("hardware_gflop_per_joule", &ProxyOutput::hardwareGFlopPerJoule);

  py::class_<Aux>(module, "Aux")
      .def(py::init<>())
      .def("str_to_kernel", &Aux::str2kernel)
      .def("kernel_to_string", &Aux::kernel2str)
      .def("get_allowed_kernels", &Aux::getAllowedKernels)
      .def("display_output", &Aux::displayOutput);

  module.def("run_proxy", &runProxy, "runs seissol proxy");
}
