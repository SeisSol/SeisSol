// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoxSimulation.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/MeshPartitioning.h"
#include "Core/TimeStepping/Clustering/VertexWeights/WeightsModels.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Core/TimeStepping/TimeManager.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Setup/CellLocalMatrices.h"
#include "WavePropagation/Setup/DeviceBatches.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Setup/Variants.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <mpi.h>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <variant>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::solver {

namespace {

/// The parameters of the wave propagation of the box: the defaults, with an attenuation for a band
/// around the frequency of a wavelength of a cube at a unit wave speed.
initializer::parameters::WavePropagationParameters wavePropagationParameters() {
  initializer::parameters::WavePropagationParameters wavePropagation;
  wavePropagation.freqCentral = 1.0;
  wavePropagation.freqRatio = 100.0;
  return wavePropagation;
}

/**
 * The material of the type `MaterialT` of unit density with the wave speed `waveSpeed`: a Poisson
 * solid (or a fluid), with quality factors of 100 (P) and 50 (S) where it attenuates. A porous
 * solid is a sandstone whose grains have unit density, and whose fastest wave has that speed.
 */
template <typename MaterialT>
MaterialT materialOf(double waveSpeed,
                     const initializer::parameters::WavePropagationParameters& wavePropagation) {
  model::ElasticMaterial elastic;
  elastic.rho = 1.0;
  elastic.mu = waveSpeed * waveSpeed / 3.0;
  elastic.lambda = elastic.mu;
  model::AcousticMaterial acoustic;
  acoustic.rho = 1.0;
  acoustic.lambda = waveSpeed * waveSpeed;

  MaterialT material;
  if constexpr (std::is_same_v<MaterialT, model::ElasticMaterial>) {
    material = elastic;
  } else if constexpr (std::is_same_v<MaterialT, model::AcousticMaterial>) {
    material = acoustic;
  } else if constexpr (std::is_constructible_v<MaterialT, const model::ElasticMaterial&>) {
    material = MaterialT(elastic);
  } else if constexpr (std::is_constructible_v<MaterialT, const model::AcousticMaterial&>) {
    material = MaterialT(acoustic);
  } else if constexpr (std::is_same_v<MaterialT, model::PoroElasticMaterial>) {
    material.rho = 1.0;
    material.rhoFluid = 0.4;
    material.porosity = 0.2;
    material.tortuosity = 3.0;
    // the friction between the fluid and the skeleton slows a flow down within a time of one,
    // rhoFluid * tortuosity * permeability / (porosity * viscosity)
    material.permeability = 1.0;
    material.viscosity = 6.0;
    // the moduli relative to the one of the grains, then scaled to the wave speed
    material.bulkSolid = 1.0;
    material.bulkFluid = 0.06;
    material.lambda = 0.3;
    material.mu = 0.3;
    const double speedRatio = waveSpeed / material.getPWaveSpeed();
    for (double* modulus :
         {&material.bulkSolid, &material.bulkFluid, &material.lambda, &material.mu}) {
      *modulus *= speedRatio * speedRatio;
    }
  } else {
    logError() << "A box simulation has no material for" << MaterialT::Text.c_str() << ".";
  }
  for (const auto& [name, quality] : {std::pair{"Qp", 100.0}, std::pair{"Qs", 50.0}}) {
    if (const auto member = MaterialT::ParameterMap.find(name);
        member != MaterialT::ParameterMap.end()) {
      material.*member->second = quality;
    }
  }
  material.initialize(wavePropagation);
  return material;
}

/// The wave speed of the cells of the mesh group `group`, which is the row of their cube along y
/// (counted from 1).
double waveSpeedOf(const BoxSimulationSpec& spec, int group) {
  return spec.waveSpeeds.at(static_cast<std::size_t>(group - 1) % spec.waveSpeeds.size());
}

/// Sets the materials of the cells of the configuration `Cfg` in `storage`, those of the ghost
/// cells included, and points every cell to the materials of the neighbors of its faces.
template <typename Cfg>
void setMaterials(LTS::Storage& storage,
                  const BoxSimulationSpec& spec,
                  const initializer::parameters::WavePropagationParameters& wavePropagation) {
  using MaterialT = model::MaterialOf<Cfg>;
  std::vector<MaterialT> materials;
  materials.reserve(spec.waveSpeeds.size());
  for (const auto waveSpeed : spec.waveSpeeds) {
    materials.push_back(materialOf<MaterialT>(waveSpeed, wavePropagation));
  }

  for (auto& layer : storage.leaves()) {
    auto* materialData = layer.var<LTS::MaterialData>(Cfg());
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto group = static_cast<std::size_t>(secondaryInformation[cell].group - 1);
      initializer::initAssign(materialData[cell], materials.at(group % materials.size()));
    }
  }
  for (auto& layer : storage.leaves(Ghost)) {
    auto* material = layer.var<LTS::Material>();
    auto* materialData = layer.var<LTS::MaterialData>(Cfg());
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      material[cell].local = &materialData[cell];
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        material[cell].neighbor[face] =
            isInternalFaceType(cellInformation[cell].faceTypes[face])
                ? &storage.lookup<LTS::MaterialData>(Cfg(),
                                                     secondaryInformation[cell].faceNeighbors[face])
                : material[cell].local;
      }
    }
  }
}

/// The material of the cells of the configuration `Cfg` at their points, where the run samples it
/// inside the cells and the faces carry their flux at their points (NodalMaterial): the box has one
/// material per cell, so it is the same at every point.
template <typename Cfg>
initializer::FaceSamples samplesOf(LTS::Storage& storage) {
  initializer::FaceSamples faceSamples;
  const auto layerCount = storage.getColorMap().size();
  faceSamples.cellOf.resize(layerCount);
  faceSamples.fileOf.resize(layerCount);
  if constexpr (NodalMaterial<Cfg>) {
    for (auto& layer : storage.leaves()) {
      const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
      auto* nodalMaterial = layer.var<LTS::NodalMaterialData>(Cfg());
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        for (auto& sample : nodalMaterial[cell]) {
          initializer::initAssign(sample, materialData[cell]);
        }
      }
    }
    auto& flux = faceSamples.of<Cfg>().flux.emplace_back();
    for (auto& layer : storage.leaves()) {
      const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
      auto& cellOf = faceSamples.cellOf.at(layer.id());
      cellOf.resize(layer.size());
      faceSamples.fileOf.at(layer.id()).assign(layer.size(), 0);
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        cellOf[cell] = flux.size() / (Cell::NumFaces * FluxFaceNodes<Cfg>);
        flux.insert(flux.end(), Cell::NumFaces * FluxFaceNodes<Cfg>, materialData[cell]);
      }
    }
  }
  return faceSamples;
}

/// The unknowns of a cell of the configuration `Cfg` in the constant state `state`, in the basis of
/// the build: the coefficient of every function times the one of the function one.
template <typename Cfg>
std::vector<Real<Cfg>> constantState(const std::vector<double>& state) {
  std::vector<Real<Cfg>> dofs(tensor::Q<Cfg>::size(), 0);
  auto view = init::Q<Cfg>::view::create(dofs.data());
  const auto quantities =
      std::min<std::size_t>(state.size(), model::MaterialOf<Cfg>::NumQuantities);
  constexpr std::size_t Functions = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    for (std::size_t function = 0; function < Functions; ++function) {
      const double coefficient = basis_function::constantCoefficient(function);
      if (coefficient == 0.0) {
        continue;
      }
      for (std::size_t quantity = 0; quantity < quantities; ++quantity) {
        multisim::multisimWrap<Cfg>(view, sim, function, quantity) =
            static_cast<Real<Cfg>>(coefficient * state[quantity]);
      }
    }
  }
  return dofs;
}

} // namespace

BoxSimulation::BoxSimulation(RunContext& run, ConfigId config, const BoxSimulationSpec& spec)
    : run_(run), config_(config), faceMap_(defaultFaceMap()) {
  using namespace seissol::initializer;
  const auto wavePropagation = wavePropagationParameters();

  // the mesh, its rows of cubes along y the mesh groups 1, 2, ...
  const geometry::BoxMeshSpec meshSpec{
      .cubes = spec.cubes,
      .origin = {0, 0, 0},
      .extent = {static_cast<double>(spec.cubes[0]),
                 static_cast<double>(spec.cubes[1]),
                 static_cast<double>(spec.cubes[2])},
      .periodic = {true, true, true},
      .boundaryTags = {},
      .group = [](const CoordinateT& center) { return 1 + static_cast<int>(center[1]); }};
  auto reader = geometry::readBoxMesh(meshSpec, faceMap_);

  // the time clusters of the time steps of the cells, by which the mesh is partitioned; without a
  // partitioning library, the cells stay where the box puts them
  const parameters::RunConfigs runConfigs{
      .config = config, .groupConfigs = {}, .simulationCount = 1};
  const parameters::LtsParameters lts({spec.rate},
                                      1.0,
                                      0.01,
                                      true,
                                      std::numeric_limits<int>::max() - 1,
                                      false,
                                      1.0,
                                      parameters::AutoMergeCostBaseline::BestWiggleFactor,
                                      parameters::LtsWeightsTypes::ExponentialWeights);
  const ClusteringConfig clusteringConfig{.rate = {spec.rate},
                                          .vertexWeightElement = 100,
                                          .vertexWeightDynamicRupture = 100,
                                          .vertexWeightFreeSurfaceWithGravity = 100,
                                          .faceMap = &faceMap_,
                                          .configCostFactors = {},
                                          .ruptureFaceCostFactors = {},
                                          .weightAdjustedCostShares = {},
                                          .ltsUnsupportedMaterial = {}};
  const auto order = dispatchConfig(
      config, [](auto cfg) { return static_cast<std::size_t>(decltype(cfg)::ConvergenceOrder); });
  Clustering clustering(clusteringConfig, runConfigs, lts, [&](const CellToVertexArray& cells) {
    GlobalTimestep timesteps;
    timesteps.cellTimeStepWidths.resize(cells.size);
    double localMin = std::numeric_limits<double>::max();
    double localMax = 0;
    for (std::size_t cell = 0; cell < cells.size; ++cell) {
      const auto timestep = computeCellTimestep(cells.elementCoordinates(cell),
                                                waveSpeedOf(spec, cells.elementGroups(cell)),
                                                spec.cfl,
                                                std::numeric_limits<double>::infinity(),
                                                order);
      timesteps.cellTimeStepWidths[cell] = timestep;
      localMin = std::min(localMin, timestep);
      localMax = std::max(localMax, timestep);
    }
    timesteps.globalMinTimeStep = Mpi::mpi.allreduce(localMin, MPI_MIN);
    timesteps.globalMaxTimeStep = Mpi::mpi.allreduce(localMax, MPI_MAX);
    return timesteps;
  });
  ExponentialWeights weightModel;
  clusterAndPartition(*reader, clustering, weightModel, "None", 1.0);
  reader->exchangeGhostlayerMetadata();
  closeVariants(*reader, runConfigs);
  reader->linearizeGhostlayer();
  reader->disableDR();
  reader->verifyMeshOrientation();
  const auto& clusterLayout = clusterLayout_.emplace(ClusterLayout::fromMesh(
      clustering.result().ratios, *reader, clustering.result().wiggleFactor, false));
  mesh_ = std::move(reader);

  // the cells in their layers, with the halo
  const auto colorMap = cellColorMap(clusterLayout.globalClusterCount, runConfigs.configs());
  const auto colors = colorCells(*mesh_, colorMap, runConfigs);
  auto settings = dispatchConfig(
      config, [](auto cfg) { return SimulationSettings(false, 1, decltype(cfg)::NumSimulations); });
  // the material at the points of the cells, where the build forms the operator there
  settings.materialNodal =
      dispatchConfig(config, [](auto cfg) { return NodalMaterial<decltype(cfg)>; });
  // and the flux buffers, where the cells lift their fluxes without their material
  settings.weightAdjusted = kernels::alwaysWeightAdjusted(config);
  LTS::addTo(storage_);
  LTS::addWavePropagation(storage_, settings);
  storage_.setName("box");
  storage_.setLayerCount(colorMap);
  storage_.fixate();
  const auto meshLayout = setupCells(*mesh_,
                                     layoutCells(colors.cells, colors.ghostCells, colorMap, *mesh_),
                                     settings.copyCount(),
                                     storage_,
                                     backmap_);
  halo_ = bucketsAndCommunication(storage_, meshLayout);

  // the materials and the matrices of the cells, and the global data, also on a device
  initializer::FaceSamples faceSamples;
  dispatchConfig(config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    setMaterials<Cfg>(storage_, spec, wavePropagation);
    faceSamples = samplesOf<Cfg>(storage_);
    GlobalDataInitializerOnHost::init<Cfg>(
        globalData_.onHost<Cfg>(), allocator_, memory::Memkind::Standard);
    if constexpr (isDeviceOn()) {
      GlobalDataInitializerOnDevice::init<Cfg>(
          globalData_.onDevice<Cfg>(), allocator_, memory::Memkind::DeviceGlobalMemory);
    }
  });
  if constexpr (isDeviceOn()) {
    // the scratchpads of the cells on the device; clusters that run concurrently there need ones
    // of their own
    sizeWavePropagationScratchpads(storage_);
    storage_.allocateScratchPads(useScratchpadPerLayer(run_.env()) ||
                                         useConcurrentClusters(run_.env())
                                     ? ScratchpadSharing::PerLayer
                                     : ScratchpadSharing::Shared);
  }
  // (the box has no faces of boundary conditions with data of their own)
  initializeCellLocalMatrices(
      *mesh_, storage_, nullptr, clusterLayout, wavePropagation, faceSamples);
  if constexpr (isDeviceOn()) {
    // the batches of the cells on the device, and their data there
    // (the box has no faces of boundary conditions with data of their own)
    recordWavePropagation(storage_, wavePropagation.gravitationalAcceleration, nullptr, nullptr);
    synchronizeTo(AllocationPlace::Device);
  }

  // the clusters of the cells, on the device of a GPU build (the halo goes through the buffers
  // there), and on the host otherwise
  initialConditions_.resize(std::variant_size_v<ConfigVariant>);
  cellClusters_ = std::make_unique<WaveClusterFactory>(
      run_,
      globalData_,
      runConfigs.configs(),
      initialConditions_,
      wavePropagation.gravitationalAcceleration,
      // (the box has no faces of boundary conditions with data of their own, and no surface)
      nullptr,
      nullptr,
      [](std::size_t /*cells*/) { return isDeviceOn() ? Executor::Device : Executor::Host; });
  timeManager_ =
      std::make_unique<TimeManager>(run_, [this](AllocationPlace place) { synchronizeTo(place); });
  timeManager_->addClusters(clusterLayout, halo_, storage_, *cellClusters_, {});
}

BoxSimulation::~BoxSimulation() {
  if (timeManager_ != nullptr) {
    timeManager_->freeDynamicResources();
  }
}

void BoxSimulation::synchronizeTo(initializer::AllocationPlace place) {
  if constexpr (isDeviceOn()) {
    void* stream = nullptr;
#ifdef ACL_DEVICE
    const auto& device = device::DeviceInstance::instance();
    stream = device.api().getDefaultStream();
#endif
    storage_.synchronizeTo(place, stream);
#ifdef ACL_DEVICE
    device.api().syncDefaultStreamWithHost();
#endif
  }
}

void BoxSimulation::setConstantState(const std::vector<double>& state) {
  dispatchConfig(config_, [&](auto cfg) {
    using Cfg = decltype(cfg);
    const auto dofs = constantState<Cfg>(state);
    for (auto& layer : storage_.leaves(Ghost)) {
      auto* cellDofs = layer.var<LTS::Dofs>(Cfg());
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        std::copy(dofs.begin(), dofs.end(), cellDofs[cell]);
      }
    }
  });
  synchronizeTo(initializer::AllocationPlace::Device);
}

void BoxSimulation::advanceTo(double time) {
  if (!started_) {
    timeManager_->setInitialTimes(0);
    started_ = true;
  }
  timeManager_->advanceInTime(time);
}

double BoxSimulation::maxDeviationFrom(const std::vector<double>& state) {
  // the unknowns as the device has them, on a device
  synchronizeTo(initializer::AllocationPlace::Host);
  double deviation = 0;
  dispatchConfig(config_, [&](auto cfg) {
    using Cfg = decltype(cfg);
    const auto dofs = constantState<Cfg>(state);
    for (auto& layer : storage_.leaves(Ghost)) {
      const auto* cellDofs = layer.var<LTS::Dofs>(Cfg());
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        if (secondaryInformation[cell].duplicate != 0) {
          continue;
        }
        for (std::size_t i = 0; i < dofs.size(); ++i) {
          deviation =
              std::max(deviation, std::abs(static_cast<double>(cellDofs[cell][i] - dofs[i])));
        }
      }
    }
  });
  return deviation;
}

} // namespace seissol::solver
