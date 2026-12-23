// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "InitSideConditions.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/InitialConditions/Physics/Scenario/Registry.h"
#include "Features/InitialConditions/Setup/InitialFieldProjection.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "Simulation/MemoryManager.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/PlaneWaveOperator.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::initprocedure {

namespace {

/// What the scenarios of the initial conditions take of the settings of the time mirror.
physics::scenario::MirrorSettings
    mirrorSettings(const seissol::initializer::parameters::ITMParameters& itm) {
  return physics::scenario::MirrorSettings{.enabled = itm.itmEnabled,
                                           .startingTime = itm.itmStartingTime,
                                           .duration = itm.itmDuration,
                                           .velocityScalingFactor = itm.itmVelocityScalingFactor};
}

/// The initial conditions of the cells of the configuration `config`, set up with the material
/// `materialData` of one of them; for the simulation `simulation` alone, if given.
std::vector<std::unique_ptr<physics::InitialField>>
    buildInitialConditionList(const seissol::SeisSol& seissolInstance,
                              ConfigId config,
                              const CellMaterialData& materialData,
                              std::optional<std::size_t> simulation = {}) {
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
      physics::scenario::Input{.initialization = parameters.initialization,
                               .timeMirror = mirrorSettings(parameters.timeMirror),
                               .simulationCount = parameters.runConfigs.simulationCount,
                               .materialData = materialData,
                               .gravitationalAcceleration =
                                   parameters.wavePropagation.gravitationalAcceleration,
                               .config = config,
                               .planeWaveOperator = solver::planeWaveOperator,
                               .simulation = simulation});
}

/// Whether the scenario takes its medium from the material of a cell, as opposed to stating its own
/// or not needing one. (Only a build with a material that varies inside a cell asks.)
[[maybe_unused]] bool builtFromCellMaterial(parameters::InitializationType type) {
  switch (type) {
  case parameters::InitializationType::Planarwave:
  case parameters::InitializationType::SuperimposedPlanarwave:
  case parameters::InitializationType::Travelling:
  case parameters::InitializationType::AcousticTravellingWithITM:
    return true;
  default:
    return false;
  }
}

/// The scenarios built from the material of a cell are solutions of a homogeneous medium, and they
/// take that medium from one cell. Where the material varies inside a cell, that assumption is
/// worth checking: the samples of the cell at `position` have to agree with each other, or the
/// field is a solution of a medium that is not the one being simulated. This says nothing about the
/// other cells, which the choice of a single cell has always assumed.
template <typename Cfg>
void checkHomogeneousSamples(const LTS::Storage& storage,
                             const StoragePosition& position,
                             parameters::InitializationType type) {
  if constexpr (NodalMaterial<Cfg>) {
    if (builtFromCellMaterial(type)) {
      using MaterialT = model::MaterialOf<Cfg>;
      const auto& samples = storage.lookup<LTS::NodalMaterialData>(Cfg(), position);
      for (const auto& [name, member] : MaterialT::ParameterMap) {
        const double reference = samples[0].*member;
        const double scale = std::max(1.0, std::abs(reference));
        for (std::size_t node = 1; node < LTS::MaterialNodes<Cfg>; ++node) {
          if (std::abs(samples[node].*member - reference) > 1.0e-12 * scale) {
            logError() << "The initial condition" << physics::scenario::name(type).data()
                       << "is a solution of a homogeneous medium, but the material"
                       << "varies inside the cell it was built from (" << name.c_str()
                       << "). Use a material without sub-cell variation for this initial"
                       << "condition.";
          }
        }
      }
    }
  }
}

/// The initial conditions of the cells of the configuration `config`, set up with the material of
/// the mesh cell `cell`. Where the copies of the cells differ in their material, a simulation is
/// set up with the one of the copy of `cell` that holds it, and so on its own; otherwise, the
/// simulations are set up together, with the material of the first copy.
std::vector<std::unique_ptr<physics::InitialField>>
    buildInitialConditions(seissol::SeisSol& seissolInstance, ConfigId config, std::size_t cell) {
  auto& memoryManager = seissolInstance.memoryManager();
  auto& storage = memoryManager.ltsStorage();
  const auto& backmap = memoryManager.backmap();
  const auto& settings = memoryManager.simulationSettings();
  const auto& materialFiles = seissolInstance.parameters().model.materialFileNames;

  dispatchConfig(config, [&](auto cfg) {
    checkHomogeneousSamples<decltype(cfg)>(
        storage, backmap.get(cell, 0), seissolInstance.parameters().initialization.type);
  });

  bool copiesDiffer = false;
  for (std::size_t copy = 1; copy < settings.copyCount(); ++copy) {
    copiesDiffer = copiesDiffer || materialFiles[copy * settings.fusedCount] != materialFiles[0];
  }
  if (!copiesDiffer) {
    return buildInitialConditionList(
        seissolInstance, config, storage.lookup<LTS::Material>(backmap.get(cell, 0)));
  }

  std::vector<std::unique_ptr<physics::InitialField>> fields;
  fields.reserve(settings.simulationCount);
  for (std::size_t simulation = 0; simulation < settings.simulationCount; ++simulation) {
    const auto copy = simulation / settings.fusedCount;
    auto field = buildInitialConditionList(seissolInstance,
                                           config,
                                           storage.lookup<LTS::Material>(backmap.get(cell, copy)),
                                           simulation);
    fields.push_back(std::move(field.at(0)));
  }
  return fields;
}

void initInitialCondition(seissol::SeisSol& seissolInstance) {
  const auto& initConditionParams = seissolInstance.parameters().initialization;
  auto& memoryManager = seissolInstance.memoryManager();

  if (initConditionParams.type == seissol::initializer::parameters::InitializationType::Easi) {
    const parameters::SimulationFiles iniFields(initConditionParams.filenames);
    for (const auto& file : iniFields.files) {
      logInfo() << "Loading the initial condition from the easi file" << file;
    }
    seissol::initializer::projectEasiInitialField(iniFields,
                                                  seissolInstance.meshReader(),
                                                  memoryManager.ltsStorage(),
                                                  initConditionParams.hasTime,
                                                  seissolInstance.easi());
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
      const auto config = storage.lookup<LTS::SecondaryInformation>(backmap.get(cell, 0)).configId;
      if (!firstCell[config].has_value()) {
        firstCell[config] = cell;
      }
    }
    const auto sameMaterial = [](ConfigId first, ConfigId second) {
      return configValue(first).materialType == configValue(second).materialType &&
             configValue(first).relaxationMechanisms == configValue(second).relaxationMechanisms;
    };
    // a companion after its configuration, so that it sets up the scenario as that one does
    const auto configs = seissolInstance.parameters().runConfigs.configsWithCompanions();
    for (const auto config : configs) {
      for (const auto reference : configs) {
        if (sameMaterial(reference, config) && firstCell[reference].has_value()) {
          memoryManager.setInitialConditions(
              config,
              buildInitialConditions(seissolInstance, config, firstCell[reference].value()));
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

} // namespace

void initSideConditions(seissol::SeisSol& seissolInstance) {
  logInfo() << "Setting initial conditions.";
  initInitialCondition(seissolInstance);
  // what the features add once the cells have their materials, e.g. the point sources
  for (auto& feature : seissolInstance.features()) {
    feature->initSideConditions(seissolInstance.timeManager(),
                                seissolInstance.memoryManager().ltsStorage());
  }
}

} // namespace seissol::initializer::initprocedure
