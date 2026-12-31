// SPDX-FileCopyrightText: 2014 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#include "BuildInfo.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Environment.h"
#include "Core/Common/Filesystem.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/Json.h"
#include "Core/Common/RunId.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Monitoring/CrashHint.h"
#include "Core/Monitoring/FailureReport.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/SystemInfo.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredCellCosts.h"
#include "Simulation/EquilibriumRun.h"
#include "Simulation/InitProcedure/Init.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/Parameters/ParameterOverrides.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/Preflight.h"
#include "Simulation/SeisSol.h"

#include <array>
#include <async/Config.h>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <filesystem>
#include <fty/fty.hpp>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <utils/args.h>
#include <utils/crash.h>
#include <utils/env.h>
#include <utils/logger.h>
#include <utils/timeutils.h>
#include <vector>
#include <yaml-cpp/yaml.h>

#ifdef USE_ASAGI
#include "Core/IO/Easi/AsagiModule.h"
#include "Core/IO/Easi/EasiContext.h"
#endif

#ifdef ACL_DEVICE
#include "Alignment.h"
#include "Core/Common/Typedefs.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/Runtime/Stream.h"

#include <Device/device.h>
#endif

#if defined(__GNUC__) || defined(__linux__)
#include <cfenv>
// feenableexcept is a glibc extension and only declared by the C header
#include <fenv.h> // NOLINT(modernize-deprecated-headers)
#endif

// alarm() is POSIX; Windows has no signals that utils catches, so that endOnCrash() does not run
#ifndef _WIN32
#include <unistd.h>
#endif

namespace {
using namespace seissol;

/**
 * Ends the program after a crash, which utils reported already: marks the run summary as failed (or
 * the report of the check), and ends all ranks of the run. Runs in the signal handler.
 */
void endOnCrash(const utils::LogSignal& signal) {
  seissol::monitoring::writeCrashHint();
  seissol::monitoring::writeFailureReport(signal.json);
#ifndef _WIN32
  // MPI_Abort() is not async-signal-safe; should it hang, the alarm ends the process
  alarm(10);
#endif
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (initialized != 0 && finalized == 0) {
    MPI_Abort(seissol::Mpi::mpi.comm(), 128 + signal.number);
  }
}

/**
 * Marks the run summary (or the report of the check) as terminated after a request to stop, which
 * utils reported already. It does not end the other ranks: the request reaches them too, from the
 * scheduler or, when another rank ends the run through MPI, from that. Runs in the signal handler.
 */
void endOnTermination(const utils::LogSignal& signal) {
  seissol::monitoring::writeTerminationReport(signal.json);
}

/**
 * The parameters of the run `cycle` (counted from zero) of those that measure what the cells cost
 * before the actual run (discretization.vertexweightcycles): as the actual run, but without any
 * output, and with the files of the run summary under a prefix of their own.
 */
seissol::initializer::parameters::SeisSolParameters
    measuringRun(const seissol::initializer::parameters::SeisSolParameters& parameters,
                 unsigned cycle) {
  auto measuring = parameters;
  auto& output = measuring.output;
  output.outputName += "-cycle" + std::to_string(cycle + 1);
  output.outputs.clear();
  output.energy.reset();
  output.checkpoint.reset();
  return measuring;
}

/**
 * While it exists, the environment says what the runs that measure what the cells cost need,
 * whatever it said before: the time clusters take their steps one after another, without the
 * time-stepping plan and recorded super-timesteps. With concurrent clusters, the time of a loop on
 * the device also counts the time its kernels share the device with those of other clusters, and
 * recorded super-timesteps time nothing at all.
 */
class MeasuringSettings {
  public:
  MeasuringSettings() {
    for (const auto* name : SequentialNames) {
      set(name, "0");
    }
  }
  // (the environment changes only before and after the runs, while no other thread reads it)
  ~MeasuringSettings() {
    for (const auto& [name, value] : saved_) {
      if (value.has_value()) {
        setEnvironmentVariable(name.c_str(), value->c_str());
      } else {
        unsetEnvironmentVariable(name.c_str());
      }
    }
  }
  MeasuringSettings(const MeasuringSettings&) = delete;
  MeasuringSettings& operator=(const MeasuringSettings&) = delete;
  MeasuringSettings(MeasuringSettings&&) = delete;
  MeasuringSettings& operator=(MeasuringSettings&&) = delete;

  private:
  /// what makes the time clusters take their steps one after another
  static constexpr std::array<const char*, 3> SequentialNames{
      "SEISSOL_CONCURRENT_CLUSTERS", "SEISSOL_TIMESTEPPING_PLAN", "SEISSOL_SUPERSTEP_GRAPHS"};

  void set(const char* name, const char* value) {
    // NOLINTNEXTLINE(concurrency-mt-unsafe)
    const char* before = std::getenv(name);
    saved_.emplace_back(name,
                        before != nullptr ? std::make_optional<std::string>(before) : std::nullopt);
    setEnvironmentVariable(name, value);
  }

  std::vector<std::pair<std::string, std::optional<std::string>>> saved_;
};

/**
 * The ID of this run: the one SEISSOL_RUN_ID gives, so that whoever started the run can find its
 * files again, or a new one. Collective; rank 0 decides it for everyone.
 */
std::string determineRunId(utils::Env& env) {
  std::string runId;
  if (seissol::Mpi::mpi.rank() == 0) {
    const auto given = env.getOptional<std::string>("RUN_ID");
    if (given.has_value()) {
      const auto parsed = seissol::parseRunId(given.value());
      if (!parsed.has_value()) {
        logError() << "SEISSOL_RUN_ID is set to" << given.value()
                   << ", which is not a UUID (e.g. 123e4567-e89b-42d3-a456-426614174000).";
      }
      runId = parsed.value_or(std::string{});
    } else {
      runId = seissol::newRunId();
    }
  }
  seissol::Mpi::mpi.broadcastContainer(runId, 0);
  return runId;
}

/**
 * Takes the --set options out of the command line, in the order they were given.
 *
 * utils::Args keeps only the last value of an option given several times, and an override is
 * meant to be repeated; what remains is left for utils::Args.
 */
std::vector<std::string> extractOverrides(int& argc, char** argv) {
  constexpr std::string_view Option = "--set";
  std::vector<std::string> overrides;
  int kept = 1;
  for (int i = 1; i < argc; ++i) {
    const std::string_view argument(argv[i]);
    if (argument == Option) {
      if (i + 1 == argc) {
        logError() << "--set needs a value: --set section.field=value";
      }
      overrides.emplace_back(argv[i + 1]);
      ++i;
    } else if (argument.substr(0, Option.size() + 1) == std::string(Option) + "=") {
      overrides.emplace_back(argument.substr(Option.size() + 1));
    } else {
      argv[kept] = argv[i];
      ++kept;
    }
  }
  argc = kept;
  argv[argc] = nullptr;
  return overrides;
}

/**
 * How the run was started, for its summary.
 */
json::Value invocation(const char* executable,
                       const std::string& parameterFile,
                       const std::vector<initializer::parameters::ParameterOverride>& overrides,
                       const std::optional<std::string>& checkpoint) {
  json::Value value;
  std::error_code error;
  // the executable as it is on disk, which argv[0] need not name
  const auto self = std::filesystem::read_symlink("/proc/self/exe", error);
  value["executable"] = error ? std::string(executable) : self.string();
  const auto absolute = std::filesystem::absolute(parameterFile, error);
  value["parameterFile"] = error ? parameterFile : absolute.string();
  const auto workingDirectory = std::filesystem::current_path(error);
  value["workingDirectory"] = error ? std::string() : workingDirectory.string();
  auto& given = value["overrides"] = json::Value::object();
  for (const auto& entry : overrides) {
    given[entry.name()] = entry.value;
  }
  value["checkpoint"] = checkpoint.has_value() ? json::Value(checkpoint.value()) : json::Value();
  return value;
}

//! @brief The command line of SeisSol, for parsing it and for its help.
utils::Args commandLine() {
  utils::Args args("SeisSol is a scientific software for the numerical simulation of seismic wave "
                   "phenomena and earthquake dynamics. This version of SeisSol was built for the "
                   "following configurations:\n" +
                   describeBuiltConfigs());
  args.addAdditionalOption("parameterfile", "The parameter file", false);
  args.addOption(
      "checkpoint", 'c', "The checkpoint file to restart from", utils::Args::Required, false);
  args.addOption("equilibrium",
                 0,
                 "Looks for the initial stress that carries the weight of the rock, instead of "
                 "running the simulation, and writes it to a file for the run (see the section "
                 "equilibrium of the parameter file)",
                 utils::Args::No,
                 false);
  // taken out of the command line before parsing it (see extractOverrides); here for the help
  args.addOption("set",
                 0,
                 "Overrides a parameter of the parameter file, as section.field=value; may be "
                 "given several times",
                 utils::Args::Required,
                 false);
  // likewise taken out before (see extractCheckOptions)
  args.addOption("check",
                 0,
                 "Checks the run instead of running it: the parameters, the files they name, the "
                 "output directory, and the whole mesh with the receivers and sources in it, on "
                 "one process; --check=<file> writes a report",
                 utils::Args::Optional,
                 false);
  args.addOption("check-depth",
                 0,
                 "How far --check goes: files (no more than the head of the mesh), mesh (the "
                 "default), or model (also the material model, for every cell)",
                 utils::Args::Required,
                 false);
  return args;
}

/**
 * Checks the run that the command line describes, without starting it: on one process, without
 * MPI and devices.
 */
int checkMain(int argc, char* argv[], const seissol::initializer::CheckOptions& options) {
  logInfo() << "Checking a run of SeisSol" << BuildInfo::VersionString.c_str()
            << "without running it.";
  const auto overrides = extractOverrides(argc, argv);
  auto args = commandLine();
  const auto parsed = args.parse(argc, argv);
  if (parsed != utils::Args::Success) {
    return parsed == utils::Args::Help ? 0 : 1;
  }
  if (args.isSet("equilibrium")) {
    logError() << "--check is about the run, whose initial stress it compares with the weight of"
               << "the rock; not about the pre-run (--equilibrium).";
  }
  const auto* parameterFile = args.getAdditionalArgument("parameterfile", "parameters.par");
  const auto checkpoint =
      args.isSet("checkpoint")
          ? std::make_optional<std::string>(args.getArgument<const char*>("checkpoint"))
          : std::nullopt;
  return seissol::initializer::preflight(parameterFile, overrides, checkpoint, options);
}

std::shared_ptr<YAML::Node> readYamlParams(const std::string& parameterFile) {
  // Read parameter file input from file
  fty::Loader<fty::AsLowercase> loader{};
  std::shared_ptr<YAML::Node> inputParams = nullptr;
  try {
    inputParams = std::make_shared<YAML::Node>(loader.load(parameterFile));
  } catch (const std::exception& error) {
    logError() << "Error while reading the parameter file:" << std::string(error.what());
  }
  return inputParams;
}
} // namespace

int main(int argc, char* argv[]) {
  // before MPI is initialized, which sets handlers of its own for the signals that have none
  utils::catchSignals(&endOnCrash);
  utils::catchTerminationSignals(&endOnTermination);
  utils::catchUncaughtExceptions();
  try {
    // a check runs on its own, before anything of a run starts
    const auto checkOptions = seissol::initializer::extractCheckOptions(argc, argv);
    if (checkOptions.has_value()) {
      return checkMain(argc, argv, checkOptions.value());
    }

#ifdef ACL_DEVICE
    // HSA queues for the stream runtimes
    const auto hsaQueues = seissol::hsaQueueCount();
    // whether SeisSol leaves HIP one hardware queue per priority, for the HSA queues
    bool hipQueuesLimited = false;
    if (hsaQueues > 0 && seissol::Backend == seissol::DeviceBackend::Hip) {
      // the streams of HIP then only record graphs and hold allocations: one hardware queue each
      // leaves the others of the device to the HSA queues
      // NOLINTNEXTLINE(concurrency-mt-unsafe)
      hipQueuesLimited = std::getenv("GPU_MAX_HW_QUEUES") == nullptr;
      // NOLINTNEXTLINE(concurrency-mt-unsafe,misc-include-cleaner)
      setenv("GPU_MAX_HW_QUEUES", "1", 0);
      // the queue of the other stream runtimes and that of the device timeline are idle most of
      // the time: they may share a pipe of the command processor with a queue of the clusters
      // (the others get pipes of their own as long as there are, see the Device library)
      const auto light = "0," + std::to_string(seissol::parallel::runtime::TimelineHsaQueue);
      // (unless set already, also under its deprecated name)
      // NOLINTNEXTLINE(concurrency-mt-unsafe)
      if (std::getenv("DEVICE_OWN_QUEUE_LIGHT") == nullptr) {
        // NOLINTNEXTLINE(concurrency-mt-unsafe,misc-include-cleaner)
        setenv("DEVICE_HSA_QUEUE_LIGHT", light.c_str(), 0);
      }
    }
    const device::DeviceInstance& device = device::DeviceInstance::instance();
    // Bind to the first visible device, before MPI_Init.
    // Some MPI implementations set up a context between GPUs and OS processes inside MPI_Init, and
    // allocate buffers in the NUMA domain nearest to the core the process runs on. Binding a
    // process differently, e.g. closer to a GPU, therefore has to happen beforehand, via
    // environment variables or hwloc.
    // On a multi-GPU node, the binding is up to the user; a wrapper script can set
    // CUDA_VISIBLE_DEVICES/HIP_VISIBLE_DEVICES from OMPI_COMM_WORLD_LOCAL_RANK.
    device.api().setDevice(0);
    device.api().initialize();
    if (hsaQueues > 0 && device.api().enableHardwareQueues()) {
      using seissol::parallel::runtime::HsaQueueLayout;
      const auto priorities = seissol::hsaQueueEnv().get<std::string>("QUEUE_PRIORITIES", "");
      const bool halo = seissol::hsaQueueEnv().get<std::string>("QUEUE_LAYOUT", "layers") == "halo";
      seissol::parallel::runtime::useHsaQueues(
          {.count = hsaQueues,
           .faceCount = seissol::hsaFaceQueueCount(),
           .branchCount = seissol::hsaBranchQueueCount(),
           .layout = halo ? HsaQueueLayout::Halo : HsaQueueLayout::Layers,
           .priorities = {.copy = priorities.find("copy") != std::string::npos,
                          .faces = priorities.find("faces") != std::string::npos}});
    }
#endif // ACL_DEVICE

    utils::Env env("SEISSOL_");

#ifdef USE_ASAGI
    // The settings of ASAGI of the process, for all of its runs. Its MPI mode is derived from the
    // environment at construction time, i.e. before MPI is set up.
    seissol::asagi::AsagiModule asagiModule(env);
#endif

    seissol::Mpi::mpi.init(argc, argv);
    const int rank = seissol::Mpi::mpi.rank();

    utils::Logger::setRank(rank);

    // a fatal error marks the run summary as failed, which rank 0 has once it is started, and ends
    // all ranks of the run, on the communicator SeisSol runs on
    utils::Logger::setAbortHandler([](const utils::LogRecord& record) {
      seissol::monitoring::writeFailureReport(seissol::monitoring::failureOf(record));
      MPI_Abort(seissol::Mpi::mpi.comm(), 134);
    });

#ifdef ACL_DEVICE
    if (const auto& queues = seissol::parallel::runtime::hsaQueues(); queues.count > 0) {
      logInfo() << "The clusters run their work on" << queues.count
                << "HSA queues, the other stream runtimes on one more"
                << "(SEISSOL_HSA_QUEUES).";
      if (queues.branchCount > 0) {
        logInfo() << "The branches of the work run on" << queues.branchCount
                  << "more (SEISSOL_HSA_QUEUE_BRANCHES).";
      }
      if (queues.faceCount > 0) {
        logInfo() << "The face work runs on" << queues.faceCount
                  << "more (SEISSOL_HSA_QUEUES_FACES).";
      }
      if (seissol::useSuperStepGraphs(env)) {
        logWarning() << "A recorded super-timestep runs on the one HSA queue it gets launched on,"
                     << "which was slower in tests than without recordings"
                     << "(DEVICE_HSA_QUEUE_GRAPH_ORIGIN=1 puts its work back on the queues of its"
                     << "streams, experimental).";
      }
    } else if (hsaQueues > 0) {
      logWarning() << "HSA queues (SEISSOL_HSA_QUEUES) are not available: they need HIP, and an AMD"
                   << "GPU where programs have run with them (see the warnings of the Device"
                   << "library).";
      if (hipQueuesLimited) {
        logWarning() << "The streams of HIP share one hardware queue per priority now"
                     << "(GPU_MAX_HW_QUEUES=1, set for the HSA queues), which makes them slower:"
                     << "run without SEISSOL_HSA_QUEUES, or set GPU_MAX_HW_QUEUES.";
      }
    }
#endif

    const auto runId = determineRunId(env);
    // every message from now on carries the ID of the run, in the JSON lines of the log
    utils::Logger::setField("run", runId);

    LIKWID_MARKER_INIT;
#pragma omp parallel
    {
      LIKWID_MARKER_THREADINIT;
      LIKWID_MARKER_REGISTER("SeisSol");
      LIKWID_MARKER_REGISTER("computeDynamicRuptureFrictionLaw");
      LIKWID_MARKER_REGISTER("computeDynamicRupturePostHook");
      LIKWID_MARKER_REGISTER("computeDynamicRupturePreHook");
      LIKWID_MARKER_REGISTER("computeDynamicRuptureFinalizeImposedState");
      LIKWID_MARKER_REGISTER("computeDynamicRuptureSpaceTimeInterpolation");
      LIKWID_MARKER_REGISTER("computeDynamicRuptureTimeStepLoop");
    }

#pragma omp parallel
    {
      LIKWID_MARKER_START("SeisSol");
    }

    EPIK_TRACER("SeisSol");
    SCOREP_USER_REGION("SeisSol", SCOREP_USER_REGION_TYPE_FUNCTION);

    // Print welcome message
    logInfo() << "Welcome to SeisSol";
    logInfo() << "Copyright (c) 2012 -" << BuildInfo::CommitYear.c_str() << " SeisSol Group";
    logInfo() << "Version:" << BuildInfo::VersionString.c_str();
    logInfo() << "Built on:" << __DATE__ << __TIME__;
    logInfo() << "Last commit:" << BuildInfo::CommitHash.c_str() << "at"
              << BuildInfo::CommitTimestamp.c_str();
    logInfo() << "Compiled with HOST_ARCH =" << BuildInfo::SeisSolHostArch.c_str();
#ifdef ACL_DEVICE
    logInfo() << "Compiled with DEVICE_BACKEND =" << BuildInfo::SeisSolDeviceBackend.c_str();
    logInfo() << "Compiled with DEVICE_ARCH =" << BuildInfo::SeisSolDeviceArch.c_str();
#endif
    logInfo() << "Run ID:" << runId.c_str();

    seissol::SystemInfo systemInfo;
    systemInfo.init();

    if (env.get<bool>("FLOATING_POINT_EXCEPTION", false)) {
      // Check if on a GNU system (Linux) or other platform
#if defined(__GNUC__) && defined(__linux__)
      // a CPU that cannot trap on floating-point exceptions refuses to (RISC-V, many ARM CPUs)
      if (feenableexcept(FE_ALL_EXCEPT & ~FE_INEXACT) == -1) {
        logWarning() << "Floating-point exception handling was requested, but the CPU does not "
                        "trap on floating-point exceptions.";
      } else {
        logInfo() << "Enabling floating point exception handlers.";
      }
#else
      logInfo() << "Floating-point exception handling was requested, but is not supported on this "
                   "platform.";
#endif
    }

    const auto overrideTexts = extractOverrides(argc, argv);
    std::vector<seissol::initializer::parameters::ParameterOverride> overrides;
    for (const auto& text : overrideTexts) {
      const auto parsed = seissol::initializer::parameters::parseOverride(text);
      if (!parsed.has_value()) {
        logError() << "The override" << text << "is not of the form section.field=value.";
      }
      overrides.push_back(parsed.value_or(seissol::initializer::parameters::ParameterOverride{}));
    }

    auto args = commandLine();
    switch (args.parse(argc, argv)) {
    case utils::Args::Help: {
      seissol::Mpi::mpi.finalize();
      return 0;
    }
    case utils::Args::Error: {
      seissol::Mpi::mpi.finalize();
      return 1;
    }
    case utils::Args::Success: {
      break;
    }
    }
    const auto* parameterFile = args.getAdditionalArgument("parameterfile", "parameters.par");
    logInfo() << "Using the parameter file" << parameterFile;
    // read parameter file input
    const auto yamlParams = readYamlParams(parameterFile);
    for (const auto& entry : overrides) {
      logInfo() << "Overriding" << entry.name().c_str() << "with" << entry.value;
    }
    seissol::initializer::parameters::applyOverrides(*yamlParams, overrides);
    seissol::initializer::parameters::ParameterReader parameterReader(
        *yamlParams, parameterFile, false);
    const auto givenParameters = [&] {
      try {
        return seissol::initializer::parameters::readSeisSolParameters(&parameterReader);
      } catch (const std::exception& error) {
        logError() << "Uncaught error while parsing the parameter file:"
                   << std::string(error.what());
      }
      return initializer::parameters::SeisSolParameters();
    }();
    parameterReader.warnUnknown();
    for (const auto& entry :
         seissol::initializer::parameters::unknownOverrides(parameterReader, overrides)) {
      logError() << "The override" << entry.name()
                 << "names a parameter that SeisSol does not read; check its spelling.";
    }

    const bool balancing = args.isSet("equilibrium");
    if (balancing) {
      logInfo() << "This is the pre-run that looks for the initial stress in equilibrium.";
      if (args.isSet("checkpoint")) {
        logError() << "The pre-run for the equilibrium cannot start from a checkpoint.";
      }
    }
    const auto parameters = balancing ? seissol::equilibriumRun(givenParameters) : givenParameters;

    // Short runs first, each measuring what the cells cost for the partition of the next one; then
    // the actual run, partitioned by the costs the last of them measured.
    const auto cycles = parameters.timeStepping.vertexWeight.cycles;
    std::optional<seissol::initializer::MeasuredCellCosts> measuredCosts;
    for (unsigned cycle = 0; cycle <= cycles; ++cycle) {
      const bool measuring = cycle < cycles;
      if (measuring) {
        logInfo() << "Partition cycle" << cycle + 1 << "of" << cycles
                  << ": a short run that measures what the cells cost, with the time clusters one"
                  << "after another.";
      } else if (cycles > 0) {
        logInfo() << "The actual run, partitioned by the costs the run before measured.";
      }
      const auto runParameters = measuring ? measuringRun(parameters, cycle) : parameters;
      // (see MeasuringSettings; the variables get read anew for the measuring run)
      std::optional<MeasuringSettings> measuringSettings;
      if (measuring) {
        measuringSettings.emplace();
      }
      const utils::Env measuringEnv("SEISSOL_");

      // Initialize SeisSol
      seissol::SeisSol seissolInstance(runParameters, measuring ? measuringEnv : env, systemInfo);
#ifdef USE_ASAGI
      asagiModule.setPinning(seissolInstance.pinning());
      asagiModule.registerHooks(seissolInstance.modules());
      seissolInstance.setEasi(seissol::data::EasiContext{.asagi = &asagiModule});
#endif
      seissolInstance.setRunId(runId);
      seissolInstance.runSummary()["invocation"] = invocation(
          argv[0],
          parameterFile,
          overrides,
          args.isSet("checkpoint")
              ? std::make_optional<std::string>(args.getArgument<const char*>("checkpoint"))
              : std::nullopt);
      seissolInstance.runSummary()["invocation"]["equilibrium"] = balancing;
      if (measuredCosts.has_value()) {
        seissolInstance.setMeasuredCosts(&measuredCosts.value());
      }
      if (measuring) {
        seissolInstance.setMeasuringSteps(parameters.timeStepping.vertexWeight.cycleSteps);
      } else if (args.isSet("checkpoint")) {
        // (the runs that measure start from the beginning)
        const auto* checkpointFile = args.getArgument<const char*>("checkpoint");
        seissolInstance.loadCheckpoint(checkpointFile);
      }

      // run SeisSol
      const bool runSeisSol = seissolInstance.init();
      if (cycles > 0 && seissolInstance.asyncIO().layout().mode == async::Mode::MPI) {
        // its executors would have to take part in every run
        logError() << "The runs that measure the costs of the cells (discretization."
                      "vertexweightcycles) need the asynchronous output on threads, or none; not "
                      "ASYNC_MODE=MPI.";
      }

      const auto stamp =
          utils::TimeUtils::timeAsString(seissol::BackupTimeStampFormat, time(nullptr));
      seissolInstance.setBackupTimeStamp(stamp);

      // Run SeisSol
      if (runSeisSol) {
        seissol::initializer::initprocedure::seissolMain(seissolInstance);
      }

      if (!measuring) {
#pragma omp parallel
        {
          LIKWID_MARKER_STOP("SeisSol");
        }

        LIKWID_MARKER_CLOSE;
      }
      if (measuring) {
        // what this run measured partitions the next one (this one is done with the costs it was
        // partitioned by, which they replace)
        auto costs = std::move(seissolInstance.cellCosts());
        seissolInstance.setMeasuredCosts(nullptr);
        measuredCosts = std::move(costs);
      }
      // Finalize SeisSol; MPI only after the actual run
      seissolInstance.finalize(!measuring);
    }

#ifdef ACL_DEVICE
    device.api().finalize();
#endif
    return 0;
  } catch (const std::exception& error) {
    logError() << "An uncaught error occurred while running SeisSol:" << std::string(error.what());
  }
  return 1;
}
