// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityFeature.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Executor.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Plasticity/Physics/Backbone.h"
#include "Features/Plasticity/Physics/Hysteresis.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "Features/Plasticity/Solver/PlasticityRecorder.h"
#include "Features/Plasticity/Solver/PlasticityStage.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <mpi.h>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::kernels {

namespace {

/**
 * Sets the parameters of the plasticity of the cells of the configuration `Cfg` in `cells`: queries
 * the easi files `files` at the nodes of the plasticity of the cells of the mesh `ctv` that the
 * configuration holds (or at their barycenters, unless `parameters.pointwise`), each file once,
 * with `loader`; the material as `materialSource` says. Adds those of them with hysteresis to
 * `withHysteresis`, by the color of their layer.
 */
template <typename Cfg>
void initPlasticityOfConfig(LTS::Storage& cells,
                            const initializer::CellToVertexArray& ctv,
                            const initializer::parameters::SimulationFiles& files,
                            const initializer::MaterialSource& materialSource,
                            const data::ModelLoader& loader,
                            const initializer::parameters::PlasticityParameters& parameters,
                            std::vector<PlasticityFeature::CellsWithHysteresis>& withHysteresis) {
  using MaterialT = model::MaterialOf<Cfg>;
  const bool pointwise = parameters.pointwise;
  constexpr auto PointCount = model::PlasticityData<Cfg>::PointCount;

  // the cells of the mesh which the configuration holds (on this rank, without its ghost cells),
  // in increasing order, and the position of each among them
  std::vector<std::size_t> meshIds;
  for (auto& layer : cells.leaves(Ghost)) {
    if (layer.getIdentifier().config == configIdOf<Cfg>()) {
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        meshIds.push_back(secondaryInformation[cell].meshId);
      }
    }
  }
  std::ranges::sort(meshIds);
  const auto duplicates = std::ranges::unique(meshIds);
  meshIds.erase(duplicates.begin(), duplicates.end());
  // a rank without such cells asks for no point, but it opens the models as the others do: ASAGI
  // opens a file on all ranks together where it shares the data among them
  if (!Mpi::mpi.allreduce(!meshIds.empty(), MPI_LOR)) {
    return;
  }
  std::vector<std::size_t> positions(ctv.size);
  for (std::size_t i = 0; i < meshIds.size(); ++i) {
    positions[meshIds[i]] = i;
  }
  const auto cellsOfConfig = initializer::CellToVertexArray::subset(ctv, meshIds);

  const auto generator = std::make_shared<initializer::NodalPointGenerator>(
      cellsOfConfig, initializer::plasticityPoints<Cfg>(), pointwise);
  std::vector<std::vector<model::Plasticity>> parametersAtNodes(files.files.size());
  for (std::size_t i = 0; i < parametersAtNodes.size(); ++i) {
    initializer::MaterialParameterDB<model::Plasticity> parameterDB;
    parameterDB.setMaterialVector(&parametersAtNodes[i]);
    parameterDB.evaluate(*loader(files.files[i], {"x", "y", "z"}), *generator);
    if (!std::ranges::all_of(parametersAtNodes[i], [](const model::Plasticity& parameters) {
          return parameters.tensionCutoff >= 0;
        })) {
      logError() << "The tension cutoff (tensionCutoff) in" << files.files[i]
                 << "has to be positive or zero everywhere: it is the largest mean stress in"
                 << "tension that a solid with plasticity bears.";
    }
    if (!std::ranges::all_of(parametersAtNodes[i], [](const model::Plasticity& parameters) {
          return parameters.referenceStrain > 0;
        })) {
      logError() << "The reference strain (referenceStrain) in" << files.files[i]
                 << "has to be positive everywhere: at this shear strain, the shear modulus of a"
                 << "soil with hysteresis is half of that at small strains. Where there is no such"
                 << "soil, it is infinite (.inf).";
    }
  }

  // The material the plastic strain is formed with, where it varies inside a cell: asked for at the
  // points the plastic strain lives on, unless those are the samples already.
  const bool atSamples = initializer::samePoints(initializer::plasticityPoints<Cfg>(),
                                                 initializer::materialPoints<Cfg>());
  const initializer::parameters::SimulationFiles materialFiles(materialSource.files);
  std::vector<std::vector<MaterialT>> materialsAtNodes;
  if (materialSource.sampled && !atSamples) {
    const auto materialGenerator = std::make_shared<initializer::NodalPointGenerator>(
        cellsOfConfig, initializer::plasticityMaterialPoints<Cfg>());
    materialsAtNodes.resize(materialFiles.files.size());
    for (std::size_t i = 0; i < materialsAtNodes.size(); ++i) {
      initializer::MaterialParameterDB<MaterialT> parameterDB;
      parameterDB.setMaterialVector(&materialsAtNodes[i]);
      parameterDB.evaluate(*loader(materialFiles.files[i], {"x", "y", "z"}), *materialGenerator);
#pragma omp parallel for schedule(static)
      for (std::size_t j = 0; j < materialsAtNodes[i].size(); ++j) {
        materialsAtNodes[i][j].initialize(materialSource.wavePropagation);
      }
    }
  }

  /// The parameters of the plasticity and the materials of a cell: for each of its simulations
  /// those at the nodes (or the ones at the barycenter), and those at the nodes.
  struct CellModel {
    std::array<const model::Plasticity*, Cfg::NumSimulations> plasticity{};
    std::array<const MaterialT*, PointCount> materials{};
  };

  const std::size_t pointsPerCell = pointwise ? PointCount : 1;
  for (auto& layer : cells.leaves(Ghost)) {
    if (layer.getIdentifier().config != configIdOf<Cfg>()) {
      continue;
    }
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const auto* materials = layer.var<LTS::Material>();
    const auto* nodalMaterials =
        materialSource.sampled ? layer.var<LTS::NodalMaterialData>(Cfg()) : nullptr;
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg());

    const auto modelOf = [&](std::size_t cell) {
      const auto& information = secondaryInformation[cell];
      CellModel model;
      // the copy of the cell holds the simulations from copyId * NumSimulations on
      const auto firstSimulation = information.copyId * Cfg::NumSimulations;
      for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
        const auto simulation = (firstSimulation + i) % files.fileOfSimulation.size();
        model.plasticity[i] = &parametersAtNodes[files.fileOfSimulation[simulation]]
                                                [positions[information.meshId] * pointsPerCell];
      }

      // the material at the nodes
      if (!materialSource.sampled) {
        model.materials.fill(static_cast<const MaterialT*>(materials[cell].local));
      } else {
        const auto file =
            materialFiles.fileOfSimulation[firstSimulation % materialFiles.fileOfSimulation.size()];
        // (the samples of the cell are the same points in the same order, so as many of them)
        const auto* sampled =
            atSamples ? nodalMaterials[cell].data()
                      : &materialsAtNodes[file][positions[information.meshId] * PointCount];
        for (std::size_t node = 0; node < PointCount; ++node) {
          model.materials[node] = &sampled[node];
        }
      }
      return model;
    };
    // the reference stresses G gamma_r of a cell with the model `model`, one after the other;
    // infinite where there is no hysteresis, and in a fluid
    const auto forEachReferenceStress = [&](const CellModel& model, const auto& function) {
      for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
        for (std::size_t node = 0; node < PointCount; ++node) {
          const double strain = model.plasticity[s][pointwise ? node : 0].referenceStrain;
          const double modulus = model.materials[node]->getMuBar();
          function(node + s * PointCount,
                   modulus > 0 ? modulus * strain : std::numeric_limits<double>::infinity());
        }
      }
    };

    std::vector<std::uint8_t> hasHysteresis(layer.size());
#pragma omp parallel for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto model = modelOf(cell);
      initializer::initAssign(
          plasticity[cell],
          model::PlasticityData<Cfg>(
              model.plasticity, model.materials, pointwise, parameters.attenuationStrain));
      if (cellInformation[cell].plasticityEnabled) {
        forEachReferenceStress(model, [&](std::size_t /*point*/, double stress) {
          if (stress < std::numeric_limits<double>::infinity()) {
            hasHysteresis[cell] = 1;
          }
        });
      }
    }

    auto& ofLayer = withHysteresis[layer.id()];
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (hasHysteresis[cell] != 0) {
        ofLayer.cells.push_back(static_cast<std::uint32_t>(cell));
      }
    }
    constexpr std::size_t StressesPerCell = PointCount * Cfg::NumSimulations;
    ofLayer.referenceStress.resize(ofLayer.cells.size() * StressesPerCell);
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < ofLayer.cells.size(); ++i) {
      forEachReferenceStress(modelOf(ofLayer.cells[i]), [&](std::size_t point, double stress) {
        ofLayer.referenceStress[i * StressesPerCell + point] = stress;
      });
    }
  }
}

} // namespace

PlasticityFeature::PlasticityFeature(RunContext& run,
                                     initializer::parameters::PlasticityParameters parameters,
                                     std::vector<std::string> files,
                                     initializer::MaterialSource materialSource,
                                     GlobalDataStore& globalData,
                                     LTS::Storage& cells,
                                     const geometry::MeshReader& mesh)
    : run_(run), parameters_(std::move(parameters)), files_(std::move(files)),
      materialSource_(std::move(materialSource)), globalData_(globalData),
      moment_(cells, mesh, parameters_.enabled) {}

void PlasticityFeature::addStorage(LTS::Storage& cells) {
  LTSPlasticity::addTo(cells, parameters_.enabled);
}

void PlasticityFeature::layoutCells(LTS::Storage& cells) {
  if (!parameters_.enabled) {
    return;
  }
  LTSHysteresis::addTo(hysteresis_, cells);
  const auto& disabledGroups = parameters_.disabledGroups;
  for (auto& layer : cells.leaves(Ghost)) {
    const std::size_t size = layer.size();
    auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const bool supported = dispatchConfig(layer.getIdentifier().config, [](auto config) {
      return model::MaterialOf<decltype(config)>::SupportsPlasticity;
    });

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < size; ++i) {
      cellInformation[i].plasticityEnabled =
          supported && !disabledGroups.contains(secondaryInformation[i].group);
    }
  }
}

void PlasticityFeature::initModel(const geometry::MeshReader& mesh,
                                  LTS::Storage& cells,
                                  const LTS::Backmap& backmap) {
  if (!parameters_.enabled) {
    return;
  }
  // the cells of the mesh, of which every configuration queries those it holds: another material
  // need not define the parameters in the mesh groups of the other configurations, and one without
  // the stresses of a solid has none
  const auto ctv = initializer::CellToVertexArray::fromMeshReader(mesh);
  const initializer::parameters::SimulationFiles files(files_);
  const auto loader = run_.modelLoader();
  std::vector<CellsWithHysteresis> withHysteresis(cells.getColorMap().size());
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      initPlasticityOfConfig<Cfg>(
          cells, ctv, files, materialSource_, loader, parameters_, withHysteresis);
    }
  });
  copyCount_ = backmap.copyCount();
  initHysteresis(cells, withHysteresis);
}

void PlasticityFeature::initHysteresis(LTS::Storage& cells,
                                       const std::vector<CellsWithHysteresis>& cellsOfLayer) {
  std::vector<std::vector<std::uint32_t>> numbers;
  numbers.reserve(cellsOfLayer.size());
  std::size_t count = 0;
  for (std::size_t layer = 0; layer < cellsOfLayer.size(); ++layer) {
    const auto& ofLayer = numbers.emplace_back(cellsOfLayer[layer].cells);
    if (!ofLayer.empty()) {
      // (a cell that several ranks read has duplicates)
      const auto* information = cells.layer(layer).var<LTS::SecondaryInformation>();
      count += std::ranges::count_if(
          ofLayer, [&](std::uint32_t cell) { return information[cell].duplicate == 0; });
    }
  }
  hysteresisCount_ = Mpi::mpi.allreduce(count, MPI_SUM);
  if (hysteresisCount_ > 0) {
    // (the storage states its size then)
    hysteresis_.setName("hysteresis");
  }
  LTSHysteresis::layoutCells(hysteresis_, cells, numbers);
  if (hysteresisCount_ == 0) {
    return;
  }

  // every configuration has as many elements, whichever of them hold such cells
  std::size_t elementCount = 0;
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
      elementCount = model::hysteresisElements<Cfg>();
    }
  });
  const auto backbone =
      model::plasticity::Backbone::sample(elementCount, parameters_.backboneExponent);
  logInfo() << "Soils with hysteresis:" << hysteresisCount_ << "cells. Their" << elementCount
            << "elements follow the backbone curve with the exponent"
            << parameters_.backboneExponent << "to within" << 100 * backbone.deviation << "%.";

  for (auto& layer : hysteresis_.leaves(Ghost)) {
    if (layer.size() == 0) {
      continue;
    }
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
        if (!Plasticity<Cfg>::supportsHysteresis(isDeviceOn() ? Executor::Device
                                                              : Executor::Host)) {
          logError()
              << "This build has no kernel for soils with hysteresis (referenceStrain) on the"
              << "GPU. Only TensorForge generates it (DEVICE_CODEGEN=tensorforge).";
        }
        const auto* cell = layer.template var<LTSHysteresis::Cell>();
        auto* elements = layer.template var<LTSHysteresis::Elements>(Cfg());
        auto* stresses = layer.template var<LTSHysteresis::Stresses>(Cfg());
        auto* plasticity = cells.layer(layer.id()).template var<LTSPlasticity::Plasticity>(Cfg());
        const auto& referenceStress = cellsOfLayer[layer.id()].referenceStress;
        const auto stressesPerCell = referenceStress.size() / layer.size();
#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < layer.size(); ++i) {
          model::initHysteresis<Cfg>(backbone,
                                     &referenceStress[i * stressesPerCell],
                                     elements[i],
                                     stresses[i],
                                     plasticity[cell[i]]);
        }
      }
    });
  }
}

void PlasticityFeature::addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!parameters_.enabled) {
    return;
  }
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      timeManager.addCellStage(
          layer.id(),
          std::make_unique<PlasticityStage<Cfg>>(run_.flopCounter(),
                                                 parameters_.tv,
                                                 globalData_.get<Cfg>(),
                                                 layer,
                                                 hysteresis_.layer(layer.id())));
    });
  }
}

void PlasticityFeature::sizeScratchpads(LTS::Storage& cells) {
  if (parameters_.enabled) {
    sizePlasticityScratchpads(cells);
  }
}

void PlasticityFeature::recordBatches(LTS::Storage& cells) {
  if (parameters_.enabled) {
    recordPlasticity(cells);
  }
}

void PlasticityFeature::synchronizeTo(initializer::AllocationPlace place, void* stream) {
  if (parameters_.enabled) {
    hysteresis_.synchronizeTo(place, stream);
  }
}

void PlasticityFeature::registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                                           LTS::Storage& cells) {
  LTSPlasticity::registerCheckpointVariables(checkpoint, cells);
  if (hysteresisCount_ > 0) {
    LTSHysteresis::registerCheckpointVariables(checkpoint, hysteresis_, cells, copyCount_);
  }
}

} // namespace seissol::kernels
