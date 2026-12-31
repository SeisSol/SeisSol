// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitSideConditions.h"

#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/ConfigValue.h"
#include "Common/Executor.h"
#include "Common/Real.h"
#include "Equations/Datastructures.h"
#include "Expr/Backend.h"
#include "Expr/Program.h"
#include "Expr/RtcGpuDriver.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/BasicTypedefs.h"
#include "Initializer/InitialFieldProjection.h"
#include "Initializer/MemoryManager.h"
#include "Initializer/Parameters/InitializationParameters.h"
#include "Initializer/Parameters/ModelParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Common.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Layer.h"
#include "Model/ScriptParameters.h"
#include "Model/StateNames.h"
#include "Parallel/MPI.h"
#include "Physics/GhostState.h"
#include "Physics/InitialField.h"
#include "Physics/Scenario/Registry.h"
#include "Physics/ScriptDomain.h"
#include "Physics/ScriptField.h"
#include "Physics/ScriptScope.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/ReaderBuilder.h"
#include "SeisSol.h"
#include "Solver/MultipleSimulations.h"
#include "SourceTerm/Manager.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::initprocedure {

namespace {

/// The initial conditions of the cells of the configuration `config`, set up with the material
/// `materialData` of one of them.
std::vector<std::unique_ptr<physics::InitialField>> buildInitialConditionList(
    seissol::SeisSol& seissolInstance, ConfigId config, const CellMaterialData& materialData) {
  const auto& parameters = seissolInstance.parameters();
  const auto type = parameters.initialization.type;

  const auto availability = physics::scenario::availability(type, config);
  if (!availability.available) {
    logError() << "The initial condition" << physics::scenario::name(type).data()
               << "cannot be used with material"
               << materialTypeName(configValue(config).materialType).data() << "--"
               << availability.reason.data() << ".";
  }

  return physics::scenario::build(
      type,
      physics::scenario::Input{.parameters = parameters,
                               .materialData = materialData,
                               .gravitation = seissolInstance.gravitationSetup(),
                               .config = config});
}

/// Stops the run where the scenario of the initial condition sets its waves up from the material of
/// one cell (physics::scenario::fromMaterial()) and the material of the configurations `group`,
/// which share that cell, is not the same in every cell of the run: the waves would be those of
/// whichever cell a rank holds first, and differ between partitions. Collective. Up to rounding,
/// since configurations may average the material of a cell differently.
void checkUniformMaterial(seissol::SeisSol& seissolInstance, const std::vector<ConfigId>& group) {
  constexpr double Tolerance = 1e-10;
  auto& memoryManager = seissolInstance.memoryManager();
  auto& storage = memoryManager.ltsStorage();
  const auto& backmap = memoryManager.backmap();
  const auto cellCount = seissolInstance.meshReader().getElements().size();
  std::vector<std::string> names;
  dispatchConfig(group.front(), [&](auto cfg) {
    using Cfg = decltype(cfg);
    for (const auto& name : model::scriptParameterNames<model::MaterialOf<Cfg>>()) {
      names.emplace_back(name);
    }
  });

  // the smallest and the largest value of every parameter, over the cells of all ranks
  std::vector<double> smallest(names.size(), std::numeric_limits<double>::infinity());
  std::vector<double> largest(names.size(), -std::numeric_limits<double>::infinity());
  std::vector<double> values(names.size());
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    const auto position = backmap.get(cell);
    const auto config = storage.lookup<LTS::SecondaryInformation>(position).configId;
    if (std::find(group.begin(), group.end(), config) == group.end()) {
      continue;
    }
    storage.lookup<LTS::Material>(position).local->scriptParameters(values.data());
    for (std::size_t k = 0; k < names.size(); ++k) {
      if (!std::isnan(values[k])) {
        smallest[k] = std::min(smallest[k], values[k]);
        largest[k] = std::max(largest[k], values[k]);
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,
                smallest.data(),
                static_cast<int>(smallest.size()),
                MPI_DOUBLE,
                MPI_MIN,
                seissol::Mpi::mpi.comm());
  MPI_Allreduce(MPI_IN_PLACE,
                largest.data(),
                static_cast<int>(largest.size()),
                MPI_DOUBLE,
                MPI_MAX,
                seissol::Mpi::mpi.comm());

  for (std::size_t k = 0; k < names.size(); ++k) {
    const double scale = std::max(std::fabs(smallest[k]), std::fabs(largest[k]));
    if (smallest[k] <= largest[k] && largest[k] - smallest[k] > Tolerance * scale) {
      std::ostringstream range;
      range << names[k] << " ranges from " << smallest[k] << " to " << largest[k];
      logError() << "The initial condition"
                 << physics::scenario::name(seissolInstance.parameters().initialization.type).data()
                 << "sets its waves up from the material of one cell, but the material"
                 << materialTypeName(configValue(group.front()).materialType).data()
                 << "is not the same in every cell:" << range.str().c_str()
                 << "-- the waves would be those of whichever cell a rank holds first, and "
                    "differ between partitions. Give a uniform material, or the initial "
                    "condition as a script (cICType = 'script').";
    }
  }
}

void initInitialCondition(seissol::SeisSol& seissolInstance) {
  const auto& initConditionParams = seissolInstance.parameters().initialization;
  auto& memoryManager = seissolInstance.memoryManager();

  if (initConditionParams.type == seissol::initializer::parameters::InitializationType::Script) {
    logInfo() << "Loading the initial condition from the script" << initConditionParams.filename;
    seissol::initializer::projectScriptInitialField(initConditionParams.filename,
                                                    seissolInstance.meshReader(),
                                                    memoryManager.ltsStorage(),
                                                    initConditionParams.hasTime);

    // The same script, as the field an analytic boundary condition asks for at its points and
    // times, one per fused simulation; in each configuration, what it can compute there, and the
    // checks that need a test there.
    const auto configs = seissolInstance.parameters().model.configs();
    const auto scope = physics::fieldScope(configs);
    if (const auto program = reader::scripting::buildProgram(initConditionParams.filename)) {
      scope.checkKept(*program, initConditionParams.filename);
    }
    for (const auto config : configs) {
      dispatchConfig(config, [&](auto cfg) {
        using Cfg = decltype(cfg);
        // the field computes in binary64, the boundary in the precision of the configuration
        const std::vector<expr::ComputeType> types{expr::ComputeType::F64,
                                                   expr::stepComputeType<Real<Cfg>>()};
        std::vector<std::unique_ptr<physics::InitialField>> fields;
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          const auto filter = [&](const expr::Program& script) {
            const auto& fileName = initConditionParams.filename;
            const bool log = sim == 0;
            return seissolInstance.scriptDomain().withoutProven(
                scope.restrictProgram(script, config, fileName, log), fileName, types, config, log);
          };
          fields.push_back(std::make_unique<physics::ScriptField>(
              initConditionParams.filename,
              model::stateNames<model::MaterialOf<Cfg>>(),
              model::scriptParameterNames<model::MaterialOf<Cfg>>(),
              sim,
              initConditionParams.hasTime,
              filter));
        }
        memoryManager.setInitialConditions(config, std::move(fields));
      });
    }
  } else {
    logInfo() << "Using initial condition"
              << physics::scenario::name(initConditionParams.type).data() << ".";

    // The configurations of one material set up the scenario alike, with the material of the
    // first cell of the first of them in the run that has cells on this rank: setting up a
    // scenario may pick among degenerate eigenvectors of the material, which then roundoff
    // decides, and configurations can average the material of a cell differently (e.g. with the
    // quadrature of another order).
    auto& storage = memoryManager.ltsStorage();
    const auto& backmap = memoryManager.backmap();
    const auto cellCount = seissolInstance.meshReader().getElements().size();
    std::vector<std::optional<std::size_t>> firstCell(builtConfigCount());
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
      const auto config = storage.lookup<LTS::SecondaryInformation>(backmap.get(cell)).configId;
      if (!firstCell[config].has_value()) {
        firstCell[config] = cell;
      }
    }
    const auto sameMaterial = [](ConfigId first, ConfigId second) {
      return configValue(first).materialType == configValue(second).materialType &&
             configValue(first).relaxationMechanisms == configValue(second).relaxationMechanisms;
    };
    const auto configs = seissolInstance.parameters().model.configs();
    if (physics::scenario::fromMaterial(initConditionParams.type)) {
      // per material, the configurations that share the cell the scenario is set up from, in the
      // same order on every rank
      std::vector<bool> checked(configs.size(), false);
      for (std::size_t c = 0; c < configs.size(); ++c) {
        if (checked[c]) {
          continue;
        }
        std::vector<ConfigId> group;
        for (std::size_t d = c; d < configs.size(); ++d) {
          if (sameMaterial(configs[c], configs[d])) {
            group.push_back(configs[d]);
            checked[d] = true;
          }
        }
        checkUniformMaterial(seissolInstance, group);
      }
    }
    for (const auto config : configs) {
      for (const auto reference : configs) {
        if (sameMaterial(reference, config) && firstCell[reference].has_value()) {
          memoryManager.setInitialConditions(
              config,
              buildInitialConditionList(
                  seissolInstance,
                  config,
                  storage.lookup<LTS::Material>(backmap.get(firstCell[reference].value()))));
          break;
        }
      }
    }

    if (initConditionParams.type != seissol::initializer::parameters::InitializationType::Zero &&
        !initConditionParams.avoidIC) {
      seissol::initializer::projectInitialField(
          memoryManager.initialConditions(), seissolInstance.meshReader(), storage);
    }
  }
}

/// The ghost state of the analytical boundary integrated over a step at once, for every
/// configuration with such a face whose initial condition is a script that compiles -- unless easi
/// compares its values with those of the program, which it does point by point, on the host.
void initAnalyticalBoundary(seissol::SeisSol& seissolInstance) {
  auto& memoryManager = seissolInstance.memoryManager();

  std::vector<bool> present(builtConfigCount(), false);
  // whether a cluster with such a face runs on the host, which the integral then needs a kernel
  // for
  std::vector<bool> onHost(builtConfigCount(), false);
  for (auto& layer : memoryManager.ltsStorage().leaves(Ghost)) {
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (const auto faceType : cellInformation[cell].faceTypes) {
        if (faceType == FaceType::Analytical) {
          present[layer.getIdentifier().config] = true;
          if (seissolInstance.executionPlace(layer.size()) == Executor::Host) {
            onHost[layer.getIdentifier().config] = true;
          }
        }
      }
    }
  }

  // the grids the scripts of the initial condition sample, on all ranks, whether one has a face of
  // the boundary or not: loading them is collective (expr::internGrids()), and the kernels of the
  // boundary are made on the ranks with faces only
  for (const auto config : seissolInstance.parameters().model.configs()) {
    for (const auto& field : memoryManager.initialConditions(config)) {
      const auto* script = dynamic_cast<const physics::ScriptField*>(field.get());
      if (script != nullptr && script->compiled() && script->program() != nullptr) {
        static_cast<void>(
            expr::internGrids(*script->program(), reader::datafield::sharedGridStore()));
      }
    }
  }

  for (const auto config : seissolInstance.parameters().model.configs()) {
    if (!present[config]) {
      continue;
    }
    const auto& fields = memoryManager.initialConditions(config);
    const bool compared = std::any_of(fields.begin(), fields.end(), [](const auto& field) {
      const auto* script = dynamic_cast<const physics::ScriptField*>(field.get());
      return script != nullptr && script->comparedWithEasi();
    });
    if (compared && !isDeviceOn()) {
      continue;
    }
    if (compared) {
      logWarning() << "SEISSOL_EASI=check does not compare the analytical boundary of a device "
                      "build with easi: its program runs on the device.";
    }
    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      // the components of the state at a face, which leaves out the memory variables that the
      // solver keeps apart
      auto components = model::stateNames<model::MaterialOf<Cfg>>();
      components.resize(std::min<std::size_t>(
          components.size(), tensor::INodal<Cfg>::Shape[multisim::BasisDim<Cfg> + 1]));
      // per step, in the precision of the configuration
      auto state = physics::AnalyticalGhostState::fromFields(
          fields,
          components,
          model::scriptParameterNames<model::MaterialOf<Cfg>>(),
          Cfg::NumSimulations,
          Cfg::ConvergenceOrder,
          expr::stepComputeType<Real<Cfg>>(),
          onHost[config]);
      if constexpr (isDeviceOn()) {
        // a device build evaluates the boundary on the device, and nowhere else
        if (state == nullptr) {
          logError() << "The analytical boundary of a device build evaluates the initial "
                        "condition on the device, as a script that compiles: an sderiv module, a "
                        "Lua model, an easi file the easi walker translates, or a scenario of "
                        "SeisSol. What easi evaluates (see above) is none.";
        }
        if (!expr::deviceRuntimeAvailable()) {
          logError() << "The analytical boundary of a device build needs the runtime compiler of "
                        "the device, which this build does not have.";
        }
      }
      memoryManager.setAnalyticalGhostState(config, std::move(state));
    });
  }
}

void initSource(seissol::SeisSol& seissolInstance) {
  const auto& srcparams = seissolInstance.parameters().source;
  auto& memoryManager = seissolInstance.memoryManager();
  seissol::sourceterm::Manager::loadSources(srcparams.type,
                                            srcparams.fileName.c_str(),
                                            seissolInstance.meshReader(),
                                            memoryManager.ltsStorage(),
                                            memoryManager.backmap(),
                                            seissolInstance.timeManager());
}

} // namespace

void initSideConditions(seissol::SeisSol& seissolInstance) {
  logInfo() << "Setting initial conditions.";
  initInitialCondition(seissolInstance);
  initAnalyticalBoundary(seissolInstance);
  logInfo() << "Reading source.";
  initSource(seissolInstance);
}

} // namespace seissol::initializer::initprocedure
